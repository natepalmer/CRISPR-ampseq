#!/usr/bin/env python3

"""
CRISPR off-target editing quantification pipeline.
Author: Nathan Palmer

Note: Code includes a small number of ClaudeAI-assisted suggestions, bug fixes, and optimizations.
See inline comments for details.

The core analysis code, scientific approach, and results reporting
were done independently.
"""

import os
import subprocess
import argparse
import glob
from collections import Counter
from functools import reduce

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from Bio import SeqIO
from Bio import Align


CLASSIFICATION_UNEDITED = 'Unedited'
CLASSIFICATION_NHEJ = 'NHEJ edited'
CLASSIFICATION_OTHER = 'Other'

DEFAULT_ALIGNMENT_PARAMS = {
    'mode': 'global',
    'match_score': 1,
    'mismatch_score': -0.8,
    'open_gap_score': -5,
    'extend_gap_score': -0.2,
    'query_end_gap_score': 0
}


def run_fastp(input_fastq: str, output_fastq: str):
    """ Wrapper for fastp. Used to filter low quality reads from input_fastq. """
    # Disable adapter trimming - not needed for amplicon sequencing
    fastp_args = ['fastp', '-A', '-i', input_fastq, '-o', output_fastq]
    subprocess.run(fastp_args, check=True)


def load_reference_and_spacer(reference_fn: str):
    """
    Reads a reference sequence and spacer sequence into an alignment.
    Reference sequence must be named with >Reference
    Spacer sequence must be named with >Spacer
    Assumes the gRNA aligns to the reference strand (no rc handling)

    Args:
        reference_fn (str): path to reference fasta
    Returns:
        reference_alignment (PairwiseAlignment): alignment of the spacer sequence to the reference
    """
    global DEFAULT_ALIGNMENT_PARAMS

    aligner = Align.PairwiseAligner()
    for param, value in DEFAULT_ALIGNMENT_PARAMS.items():
        setattr(aligner, param, value)

    reference_sequence = None
    spacer_sequence = None
    for record in SeqIO.parse(reference_fn, 'fasta'):
        if record.name == 'Reference':
            reference_sequence = record.seq
        elif record.name == 'Spacer':
            spacer_sequence = record.seq
    if reference_sequence is None or spacer_sequence is None:
        raise ValueError("FASTA file must contain both 'Reference' and 'Spacer' sequences")

    best_alignments = aligner.align(reference_sequence, spacer_sequence)

    return select_alignment(best_alignments, 0)


def find_cut_site(reference_alignment):
    """
    Find the index of the SpCas9 cut site in a reference-guide alignment (between the 3rd and 4th bp upstream of PAM).
    Assumes gapless alignment between PAM and cutsite (required for activity).
    """
    reference_segments, guide_segments = reference_alignment.aligned
    overlap_end = (reference_segments[-1][1], guide_segments[-1][1])
    assert overlap_end[1] == len(reference_alignment.query)  # 3' end of the gRNA
    return overlap_end[0] - 3


def align_reads(fastq: str, reference: str, cut_site: int, alignment_params=None):
    """
    Align fastq records to a reference sequence using biopython's Pairwise Aligner (Needleman-Wunsch).

    Args:
        fastq: FASTQ records
        reference: Reference sequence string
        cut_site: Location of cut site in reference
        alignment_params: Dict of PairwiseAligner parameters to override defaults
    Yields:
        a PairwiseAlignment object
    """
    aligner = Align.PairwiseAligner()
    defaults = DEFAULT_ALIGNMENT_PARAMS.copy()

    # Override defaults with user-specified alignment parameters
    if alignment_params is not None:
        defaults.update(alignment_params)

    for param, value in defaults.items():
        setattr(aligner, param, value)

    for seq_record in SeqIO.parse(fastq, 'fastq'):
        alignment_generator = aligner.align(reference, seq_record.seq)
        yield select_alignment(alignment_generator, cut_site)


def min_edit_distance_to_cut_site(alignment, cut_site: int):
    """ Get the minimum distance between the cut site and the nearest indel or mismatch in an alignment """
    target = alignment[0]
    query = alignment[1]
    min_dist = max(cut_site, len(target)-cut_site)
    for i, (t, q) in enumerate(zip(target, query)):
        if t != q:
            dist = abs(i - cut_site)
            min_dist = min(dist, min_dist)
    return min_dist


def select_alignment(pairwise_alignments, cut_site: int):
    """
    Select the alignment from multiple equally-scoring alignments containing edits (indel or mismatch)
    nearest to the cut site.
    """
    if len(pairwise_alignments) == 1:
        return pairwise_alignments[0]

    best_alignment_idx = 0
    best_min_dist = len(pairwise_alignments[0][0])
    for i, alignment in enumerate(pairwise_alignments):
        min_dist = min_edit_distance_to_cut_site(alignment, cut_site)
        if min_dist < best_min_dist:
            best_alignment_idx = i
            best_min_dist = min_dist
    return pairwise_alignments[best_alignment_idx]


def extract_window_around_cut_site(alignment, cut_site: int, window_size: int):
    """
    From the input alignment, extract a specified window around the cut_site.

    Args:
        alignment (PairwiseAlignment):
        cut_site (int):
        window_size (int):
    Returns:
        reference (str):
        query (str):
    """
    ref_aligned = alignment[0]
    query_aligned = alignment[1]

    ref_pos = 0
    window_start = None
    window_end = None
    for i, ref_char in enumerate(ref_aligned):
        if ref_char != '-':
            if ref_pos == cut_site - window_size and window_start is None:
                window_start = i
            if ref_pos == cut_site + window_size:
                window_end = i
                break
            ref_pos += 1
    if window_end is None:
        window_end = len(ref_aligned)
    if window_start is None:
        raise ValueError(f"Window start position not found: cut_site={cut_site}, window_size={window_size}")

    return ref_aligned[window_start:window_end], query_aligned[window_start:window_end]


def classify_alignment(alignment, cut_site: int, buffer=2):
    """ Classify an alignment.

    No mismatch, no indels -> 'Unedited'
    Alignments with indels +/- :buffer bp from the cut site -> 'NHEJ edited'
    Alignments with mismatches and no indels -> 'Other'
    Alignments with indels farther than :buffer bp from the cut site -> 'Other'
    """
    if alignment[0] == alignment[1]:
        return CLASSIFICATION_UNEDITED
    elif '-' in alignment[0][cut_site-buffer:cut_site+buffer] + alignment[1][cut_site-buffer:cut_site+buffer]:
        return CLASSIFICATION_NHEJ
    else:
        return CLASSIFICATION_OTHER


def process_alignments(alignment_generator, cut_site: int, window_size: int, output_dir=''):
    """ Process alignments to count raw, count windowed, and classify edits. """
    raw_alignment_counter = Counter()
    windowed_alignment_counter = Counter()

    for alignment in alignment_generator:
        raw_signature = (alignment[0], alignment[1])
        raw_alignment_counter[raw_signature] += 1

        windowed_alignment = extract_window_around_cut_site(alignment, cut_site, window_size)
        windowed_alignment_counter[windowed_alignment] += 1

    raw_alignment_df = alignment_counter_to_dataframe(raw_alignment_counter, cut_site)
    raw_alignment_df.to_excel(os.path.join(output_dir, 'all_alignments.xlsx'), float_format="%.4f")

    windowed_alignment_df = alignment_counter_to_dataframe(windowed_alignment_counter, window_size)
    windowed_alignment_df.to_excel(os.path.join(output_dir, 'windowed_alignments.xlsx'), float_format="%.4f")

    editing_rate_table = windowed_alignment_df.groupby('Classification')[['Count', 'Frequency']].sum().reset_index()
    editing_rate_table.sort_values('Count', ascending=False, inplace=True)
    editing_rate_table.to_csv(os.path.join(output_dir, 'classifications.csv'))

    return windowed_alignment_df


def alignment_counter_to_dataframe(alignment_counter: Counter, cut_site: int):
    """ Create a pandas dataframe from an alignment counter with edit classifications """
    rows = list()
    total = sum(alignment_counter.values())
    for (target, query), count in alignment_counter.most_common():
        rows.append({
            'Alignment': format_alignment(target, query),
            'Classification': classify_alignment((target, query), cut_site),
            'Count': count,
            'Frequency': count / total
        })
    count_table = pd.DataFrame(rows)
    return count_table


def format_alignment(target: str, query: str):
    """ Format alignment between target and query for visualization.
    E.g.
    TGATCGCA--TGATAGG
      |||.||  |||||
    --ATCACAAATGATA--
    """
    aln_str = ''
    for t, q in zip(target, query):
        if t == q:
            aln_str += '|'
        elif (t == '-') or (q == '-'):
            aln_str += ' '
        else:
            aln_str += '.'
    return "\n".join([target, aln_str, query])


def indel_distributions(count_df, window_size: int, plot_fn: str):
    """ Calculate and plot indel size and position distributions
    Note: size distribution assumes one indel per read
    """
    total_reads = count_df[[col for col in count_df.columns if 'count' in col]].sum().sum()
    position_distribution = np.array([np.arange(-window_size, window_size+1, 1), np.zeros(window_size*2+1)])
    size_distribution = np.array([np.arange(0, window_size, 1), np.zeros(window_size)])
    count_col_indices = [i for i, col in enumerate(count_df.columns) if 'count' in col]

    # AI-assisted optimization: Changed from iterrows() to itertuples() for performance
    # Prompt: "how can I rework this loop to not use iterrows()?"
    # Altered lines 264-266
    for row in count_df.itertuples():
        alignment = row.Alignment
        alignment_count = sum(row[i+1] for i in count_col_indices if pd.notna(row[i+1]))
        alignment_strings = alignment.split('\n')
        ref = alignment_strings[0]
        read = alignment_strings[2]
        indel_len = None
        for i in range(len(ref)):
            if '-' in ref+read and not np.isnan(alignment_count):
                if ref[i] == '-' or read[i] == '-':
                    position_distribution[1, i] += alignment_count
                    if indel_len is None:
                        indel_len = 1
                    else:
                        indel_len += 1
        if indel_len is not None:
            size_distribution[1, indel_len] += alignment_count

    # AI-assisted plotting
    # Prompt: "Give me some code to make two line plots of two (2,N) numpy arrays using subplots"
    # Used AI code with modifications to make the plots
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Plot first dataset
    ax1.plot(position_distribution[0], position_distribution[1]/total_reads)
    ax1.set_xlabel('Position relative to cut site')
    ax1.set_ylabel('Frequency')
    ax1.set_title('Indel position distribution')

    # Plot second dataset
    ax2.plot(size_distribution[0], size_distribution[1]/total_reads)
    ax2.set_xlabel('Indel size')
    ax2.set_ylabel('Frequency')
    ax2.set_title('Indel size distribution')

    plt.tight_layout()
    plt.savefig(plot_fn)
    plt.show()


def process_samples(sample_paths: list, reference_fn: str, window_size=20, results_dir='results'):
    """ Process samples
    Args:
        sample_paths (list): [treated_1.fq, treated_2.fastq, ... ]
        reference_fn (str): path to reference fasta file
        window_size (int): size of quantification window
        results_dir (str): path to directory to output results
    """
    reference_alignment = load_reference_and_spacer(reference_fn)
    cut_site = find_cut_site(reference_alignment)

    result_list = []
    for fastq in sample_paths:
        sample_name = os.path.splitext(os.path.basename(fastq))[0]

        sample_result_dir = os.path.join(results_dir, sample_name)
        if not os.path.exists(sample_result_dir):
            os.mkdir(sample_result_dir)

        alignments = align_reads(fastq, reference_alignment.target, cut_site)
        aln_df = process_alignments(alignments, cut_site, window_size,
                                    output_dir=os.path.join(results_dir, sample_name))

        aln_df.rename(columns={'Count': f'{sample_name}_count', 'Frequency': f'{sample_name}_freq'}, inplace=True)
        result_list.append(aln_df)

    # AI-assisted code: Use reduce to merge pandas dataframes
    # Prompt: "What is the best way to pd.merge more than two dataframes?"
    # Suggested use of reduce function + lambda pd.merge
    experiment_df = reduce(
        lambda left, right: pd.merge(left, right, on=['Alignment', 'Classification'], how='outer'),
        result_list
    )

    category_df = experiment_df.groupby('Classification').sum(numeric_only=True)

    freq_table = category_df[[col for col in category_df.columns if '_freq' in col]]
    freq_table.columns = freq_table.columns.str.replace('_freq', '')
    if CLASSIFICATION_NHEJ in freq_table.index:
        editing_rates = pd.DataFrame({'NHEJ indel rate': freq_table.loc[CLASSIFICATION_NHEJ]})
    else:
        # No NHEJ edits found - create zeros
        editing_rates = pd.DataFrame({'NHEJ indel rate': 0.0}, index=freq_table.columns)

    experiment_df.to_excel(os.path.join(results_dir, 'alignments_all_samples.xlsx'))
    category_df.to_csv(os.path.join(results_dir, 'classifications_all_samples.csv'))
    editing_rates.to_csv(os.path.join(results_dir, 'indel_rates_all_samples.csv'))

    for group in ('treated', 'control'):
        columns_to_select = ['Alignment']
        columns_to_select.extend([col for col in experiment_df if ('count' in col) and (group in col)])
        group_count_df = experiment_df[columns_to_select]
        indel_distributions(group_count_df, window_size, os.path.join(results_dir, f'{group}_indel_distributions.png'))

    return experiment_df


if __name__ == '__main__':

    # AI-assisted code: Added CLI interface with argparse
    # Prompt: "Add argparse cli that processes all fastq files in a directory"
    parser = argparse.ArgumentParser(description='CRISPR off-target editing quantification')
    parser.add_argument('--input-dir', required=True, help='Directory containing FASTQ files')
    parser.add_argument('--reference', required=True, help='Reference FASTA file')
    parser.add_argument('--pattern', default='*.fq', help='FASTQ file pattern (default: *.fq)')
    parser.add_argument('--window-size', type=int, default=20, help='Quantification window size')
    parser.add_argument('--results-dir', default='results', help='Output directory')

    args = parser.parse_args()

    # Find all matching FASTQ files
    pattern = os.path.join(args.input_dir, args.pattern)
    sample_paths = sorted(glob.glob(pattern))

    if not sample_paths:
        print(f"No FASTQ files found matching pattern: {pattern}")
        sys.exit(1)

    print(f"Processing {len(sample_paths)} samples...")
    process_samples(sample_paths, args.reference, args.window_size, args.results_dir)
    print(f"Results written to {args.results_dir}/")

