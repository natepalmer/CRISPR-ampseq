#!/usr/bin/env python3

"""
FASTQ Quality String Trimmer

Created by ClaudeAI with prompt:
'''
Write a program in python which:

    * takes a fastq file as input
    * compares the length of the read sequence to the length of Q string
    * if the lengths are equal, do nothing
    * if the Q string is longer than the read sequence, trim the Q string from the 3' end until the lengths are equal
    * if the read sequence is longer than the Q string, raise an exception
    * output a fastq file containing all the reads from the original input fastq with the Q-strings trimmed according to the rules above
'''

This script processes FASTQ files and trims quality strings to match sequence lengths.

Rules:
- If sequence and quality lengths are equal: no change
- If quality string is longer: trim from 3' end (right side) to match sequence length
- If sequence is longer than quality: raise an exception
"""

import argparse
import sys
from typing import Iterator, Tuple


class FASTQRecord:
    """Represents a single FASTQ record."""

    def __init__(self, header: str, sequence: str, plus: str, quality: str):
        self.header = header.rstrip('\n')
        self.sequence = sequence.rstrip('\n')
        self.plus = plus.rstrip('\n')
        self.quality = quality.rstrip('\n')

    def __str__(self):
        return f"{self.header}\n{self.sequence}\n{self.plus}\n{self.quality}\n"


def parse_fastq(file_path: str) -> Iterator[FASTQRecord]:
    """
    Parse a FASTQ file and yield FASTQRecord objects.

    Args:
        file_path: Path to the FASTQ file

    Yields:
        FASTQRecord objects
    """
    with open(file_path, 'r') as f:
        while True:
            header = f.readline()
            if not header:
                break

            sequence = f.readline()
            plus = f.readline()
            quality = f.readline()

            if not (header and sequence and plus and quality):
                raise ValueError("Incomplete FASTQ record encountered")

            if not header.startswith('@'):
                raise ValueError(f"Invalid FASTQ header: {header.strip()}")

            if not plus.startswith('+'):
                raise ValueError(f"Invalid FASTQ plus line: {plus.strip()}")

            yield FASTQRecord(header, sequence, plus, quality)


def trim_quality_string(record: FASTQRecord) -> FASTQRecord:
    """
    Trim quality string according to the specified rules.

    Args:
        record: A FASTQRecord object

    Returns:
        A FASTQRecord with trimmed quality string if necessary

    Raises:
        ValueError: If the sequence is longer than the quality string
    """
    seq_len = len(record.sequence)
    qual_len = len(record.quality)

    if seq_len == qual_len:
        # Lengths are equal, no change needed
        return record
    elif qual_len > seq_len:
        # Quality string is longer, trim from 3' end (right side)
        trimmed_quality = record.quality[:seq_len]
        return FASTQRecord(record.header, record.sequence, record.plus, trimmed_quality)
    else:
        # Sequence is longer than quality string, raise exception
        raise ValueError(
            f"Sequence length ({seq_len}) is greater than quality string length ({qual_len}) "
            f"for record: {record.header}"
        )


def process_fastq(input_file: str, output_file: str) -> Tuple[int, int]:
    """
    Process a FASTQ file and write trimmed output.

    Args:
        input_file: Path to input FASTQ file
        output_file: Path to output FASTQ file

    Returns:
        Tuple of (total_records, trimmed_records)
    """
    total_records = 0
    trimmed_records = 0

    with open(output_file, 'w') as out_f:
        for record in parse_fastq(input_file):
            total_records += 1
            original_qual_len = len(record.quality)

            trimmed_record = trim_quality_string(record)

            if len(trimmed_record.quality) < original_qual_len:
                trimmed_records += 1

            out_f.write(str(trimmed_record))

    return total_records, trimmed_records


def main():
    """Main entry point for the script."""
    parser = argparse.ArgumentParser(
        description="Trim FASTQ quality strings to match sequence lengths"
    )
    parser.add_argument(
        'input',
        help='Input FASTQ file path'
    )
    parser.add_argument(
        'output',
        help='Output FASTQ file path'
    )
    parser.add_argument(
        '-v', '--verbose',
        action='store_true',
        help='Print verbose output'
    )

    args = parser.parse_args()

    try:
        if args.verbose:
            print(f"Processing {args.input}...")

        total, trimmed = process_fastq(args.input, args.output)

        if args.verbose:
            print(f"Complete! Processed {total} records.")
            print(f"Trimmed {trimmed} quality strings.")
            print(f"Output written to {args.output}")

    except FileNotFoundError as e:
        print(f"Error: Input file not found: {args.input}", file=sys.stderr)
        sys.exit(1)
    except ValueError as e:
        print(f"Error: {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e:
        print(f"Unexpected error: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main()