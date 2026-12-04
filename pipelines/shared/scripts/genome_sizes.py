#!/usr/bin/env python
"""Write the size of every genome listed in a genome_locations/genome_to_id table.

    genome_sizes.py -genomes internal/genome_locations.tsv -out internal/genome_sizes.tsv

The input has ``genome_id <tab> fasta_path`` per line (no header); the output has
``#genome_id <tab> genome_size`` and is what read_based_profile.py divides
sequenced bases by to get depth. Writing it into ``internal/`` also makes a
released dataset self-describing: a profile can be recomputed from the read
mapping without going back to the source genomes.
"""
from __future__ import annotations

import argparse
import gzip
import os
import sys


def open_fasta(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def fasta_length(path):
    total = 0
    with open_fasta(path) as handle:
        for line in handle:
            if not line or line[0] == ">":
                continue
            total += len(line.strip())
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-genomes", required=True, help="genome_locations.tsv / genome_to_id.tsv")
    parser.add_argument("-out", required=True, help="output TSV: genome_id, genome_size")
    parser.add_argument("-projectDir", default="", help="root for relative FASTA paths")
    args = parser.parse_args()

    rows = []
    with open(args.genomes, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            genome_id, fasta_path = fields[0], fields[1]
            if args.projectDir and not os.path.isabs(fasta_path):
                fasta_path = os.path.join(args.projectDir, fasta_path)
            if not os.path.exists(fasta_path):
                sys.exit("genome_sizes.py: FASTA not found for {}: {}".format(genome_id, fasta_path))
            rows.append((genome_id, fasta_length(fasta_path)))

    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "wt", encoding="utf-8") as out:
        out.write("#genome_id\tgenome_size\n")
        for genome_id, size in sorted(rows):
            out.write("{}\t{}\n".format(genome_id, size))


if __name__ == "__main__":
    main()
