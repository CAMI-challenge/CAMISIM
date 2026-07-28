#!/usr/bin/env python
"""Count simulated reads and sequenced bases per genome.

Two modes:

* in-pipeline, one genome at a time -- the read simulator processes know their
  ``genome_id``, so no name parsing or read-to-genome join is needed and the
  files are already in the task work directory::

      count_reads_per_genome.py -genome_id ASV7.0 -out counts.tsv reads1.fq reads2.fq

* after the fact, over a directory of per-genome read files whose names carry the
  genome id (``<sample>/reads/fastq/<simulator>/``)::

      count_reads_per_genome.py -read_dir . -prefix sample0_ \\
          -suffix _nanosim3_aligned_reads.fastq.gz -out counts.tsv

Bases are summed from the reads themselves, never as ``count x nominal length``:
NanoSim read lengths span orders of magnitude and their distribution differs per
genome, so a nominal length would bias per-genome depth.

Output TSV: ``#genome_id <tab> reads <tab> bases``.
"""
from __future__ import annotations

import argparse
import gzip
import os
import shutil
import subprocess
import sys
from contextlib import contextmanager


@contextmanager
def open_reads(path):
    """Binary line stream, offloading decompression to pigz/gzip when available."""
    if not path.endswith(".gz"):
        with open(path, "rb") as handle:
            yield handle
        return
    tool = shutil.which("pigz") or shutil.which("gzip")
    if tool is None:
        with gzip.open(path, "rb") as handle:
            yield handle
        return
    process = subprocess.Popen([tool, "-dc", path], stdout=subprocess.PIPE, bufsize=1024 * 1024)
    try:
        yield process.stdout
    finally:
        if process.stdout is not None:
            process.stdout.close()
        code = process.wait()
        if code not in (0, None, 2):  # 2 is gzip's warning-only status
            raise RuntimeError("{} failed with exit code {} on {}".format(tool, code, path))


def sequence_length(line):
    length = len(line)
    if length and line[-1:] == b"\n":
        length -= 1
        if length and line[length - 1:length] == b"\r":
            length -= 1
    return length


def count_file(path):
    """(reads, bases) of a 4-line-per-record FASTQ or a FASTA."""
    reads = bases = 0
    is_fasta = None
    with open_reads(path) as stream:
        readline = stream.readline
        first = readline()
        if not first:
            return 0, 0
        is_fasta = first.startswith(b">")
        if is_fasta:
            reads = 1
            while True:
                line = readline()
                if not line:
                    break
                if line.startswith(b">"):
                    reads += 1
                else:
                    bases += sequence_length(line)
            return reads, bases
        # FASTQ: the header has already been consumed
        while True:
            sequence = readline()
            plus = readline()
            readline()  # quality
            if not sequence or not plus:
                break
            if not plus.startswith(b"+"):
                raise ValueError("{} is not a 4-line FASTQ (record {} lacks '+')".format(path, reads + 1))
            reads += 1
            bases += sequence_length(sequence)
            header = readline()
            if not header:
                break
    return reads, bases


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("reads", nargs="*", help="read files belonging to -genome_id")
    parser.add_argument("-genome_id", help="genome the given read files belong to")
    parser.add_argument("-read_dir", help="directory of per-genome read files")
    parser.add_argument("-prefix", default="", help="file-name prefix before the genome id")
    parser.add_argument("-suffix", action="append", default=[],
                        help="file-name suffix after the genome id; repeatable")
    parser.add_argument("-simulator", default=None,
                        help="instead of -suffix: CAMISIM names every per-genome read file "
                             "sample<N>_<genome_id>_<simulator>..., so the genome id is what "
                             "sits between -prefix and the last '_<simulator>'. Handles both "
                             "'_art1.fq'/'_art2.fq' and '_nanosim3_aligned_reads.fastq'.")
    parser.add_argument("-out", required=True)
    args = parser.parse_args()

    counts = {}
    if args.read_dir:
        if not args.suffix and not args.simulator:
            parser.error("-read_dir requires -simulator or at least one -suffix")
        marker = "_{}".format(args.simulator) if args.simulator else None
        for name in sorted(os.listdir(args.read_dir)):
            if not name.startswith(args.prefix):
                continue
            remainder = name[len(args.prefix):]
            if marker:
                if marker not in remainder:
                    continue
                # rsplit: a genome id may itself contain the marker
                genome_id = remainder.rsplit(marker, 1)[0]
            else:
                suffix = next((s for s in args.suffix if name.endswith(s)), None)
                if suffix is None:
                    continue
                genome_id = name[len(args.prefix):len(name) - len(suffix)]
            if not genome_id:
                continue
            reads, bases = count_file(os.path.join(args.read_dir, name))
            previous = counts.get(genome_id, (0, 0))
            counts[genome_id] = (previous[0] + reads, previous[1] + bases)
    else:
        if not args.genome_id or not args.reads:
            parser.error("give either -read_dir, or -genome_id together with read files")
        total_reads = total_bases = 0
        for path in args.reads:
            reads, bases = count_file(path)
            total_reads += reads
            total_bases += bases
        counts[args.genome_id] = (total_reads, total_bases)

    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "wt", encoding="utf-8") as out:
        out.write("#genome_id\treads\tbases\n")
        for genome_id in sorted(counts):
            reads, bases = counts[genome_id]
            out.write("{}\t{}\t{}\n".format(genome_id, reads, bases))

    sys.stderr.write("count_reads_per_genome.py: {} genome(s), {} reads, {} bases -> {}\n".format(
        len(counts), sum(c[0] for c in counts.values()), sum(c[1] for c in counts.values()), args.out))


if __name__ == "__main__":
    main()
