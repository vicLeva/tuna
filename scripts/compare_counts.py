#!/usr/bin/env python3
"""Compare two k-mer count tables as multisets of (k-mer, count) pairs.

Both inputs are text tables with one "<kmer><whitespace><count>" record per
line, in any order: tuna's TSV output and `kmc_tools transform ... dump`
output both qualify. The script reports the number of distinct k-mers and the
sum of counts of each table and lists the first differences. It exits with
status 0 when the tables are identical and 1 otherwise.

Example:
    python3 compare_counts.py --left out_hash.tsv --right out_sort.tsv
"""

import argparse
import sys


def parse_arguments():
    """Parse the command line."""
    parser = argparse.ArgumentParser(
        description="Compare two k-mer count tables as (k-mer, count) multisets.")
    parser.add_argument("--left", required=True, help="First count table.")
    parser.add_argument("--right", required=True, help="Second count table.")
    parser.add_argument("--max-report", type=int, default=10,
                        help="Maximum number of differing k-mers to print (default: 10).")
    parser.add_argument("--quiet", action="store_true",
                        help="Print only the verdict line.")
    return parser.parse_args()


def load_table(path):
    """Read a count table into a dict k-mer -> count. Fails on duplicate k-mers."""
    table = {}
    with open(path, "r", encoding="ascii") as handle:
        for line_number, line in enumerate(handle, start=1):
            fields = line.split()
            if not fields:
                continue
            if len(fields) != 2:
                raise ValueError(f"{path}:{line_number}: expected 2 fields, got {len(fields)}")
            kmer, count = fields[0].upper(), int(fields[1])
            if kmer in table:
                raise ValueError(f"{path}:{line_number}: k-mer {kmer} appears twice")
            table[kmer] = count
    return table


def summarize(table):
    """Return (number of distinct k-mers, sum of counts)."""
    return len(table), sum(table.values())


def find_differences(left, right):
    """Return the sorted list of (k-mer, left count, right count) that differ."""
    differences = []
    for kmer in left.keys() | right.keys():
        left_count = left.get(kmer)
        right_count = right.get(kmer)
        if left_count != right_count:
            differences.append((kmer, left_count, right_count))
    differences.sort()
    return differences


def report(left_path, right_path, left, right, differences, max_report, quiet):
    """Print the comparison and return the process exit status."""
    if not quiet:
        for name, table in ((left_path, left), (right_path, right)):
            distinct, total = summarize(table)
            print(f"{name}: distinct={distinct} total={total}")
        for kmer, left_count, right_count in differences[:max_report]:
            print(f"  {kmer}: left={left_count} right={right_count}")
    if differences:
        print(f"DIFFERENT: {len(differences)} k-mer(s) differ")
        return 1
    print("IDENTICAL")
    return 0


def main():
    """Entry point."""
    arguments = parse_arguments()
    left = load_table(path=arguments.left)
    right = load_table(path=arguments.right)
    differences = find_differences(left=left, right=right)
    status = report(left_path=arguments.left, right_path=arguments.right,
                    left=left, right=right, differences=differences,
                    max_report=arguments.max_report, quiet=arguments.quiet)
    sys.exit(status)


if __name__ == "__main__":
    main()
