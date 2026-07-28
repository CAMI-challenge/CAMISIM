#!/usr/bin/env python
"""Write a taxonomic profile from the reads that were actually simulated.

``build_ncbi_taxonomy.py`` writes ``taxonomic_profile_<N>.txt`` from the community
design, i.e. what was *requested*. This writes the same format from what the
simulator actually produced, which differs whenever realised coverage does:
long reads on small genomes, simulators over- or under-shooting their target,
genomes that end up with no reads at all.

Only the abundances differ -- the profile itself is written by
``build_ncbi_taxonomy.stream_taxonomic_profile``, so the rank tracks, the
``<taxid>.<index>`` strain naming, ``_CAMI_genomeID`` / ``_CAMI_OTU`` / ``HOST``
and the row ordering are identical by construction.

Abundance model::

    depth_g      = bases_g / genome_size_g
    percentage_g = 100 * depth_g / sum_g(depth_g)

Depth is proportional to genome copy number, which is the unit a CAMISIM
taxonomic profile reports. (The tables under ``distributions/`` are *not* in that
unit -- CAMISIM stores them as copies x genome_size -- which is why this divides
by genome size rather than reusing them.)

Genomes are fed to the writer in metadata order, including those with no reads,
so the ``<taxid>.<index>`` strain ids match ``taxonomic_profile_<N>.txt`` exactly;
``-include_zero_abundance`` then decides whether the unobserved ones are printed.

    read_based_profile.py -counts counts_*.tsv -genome_sizes internal/genome_sizes.tsv \\
        -metadata internal/metadata.tsv -dmp_dir taxdump/ -sample_id 0 \\
        -out taxonomic_profile_nanosim3.txt -detail_out genome_profile_nanosim3.tsv
"""
from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))), "metagenomic", "scripts"))

import build_ncbi_taxonomy as taxonomy  # noqa: E402


def read_metadata_order(path):
    """(ordered genome ids, genome_id -> NCBI_ID) from a CAMISIM metadata.tsv."""
    order = []
    taxids = {}
    with open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").rstrip("\r").split("\t")
        column = {name: index for index, name in enumerate(header)}
        for required in ("genome_ID", "NCBI_ID"):
            if required not in column:
                sys.exit("read_based_profile.py: {} lacks a {} column".format(path, required))
        for line in handle:
            fields = line.rstrip("\n").rstrip("\r").split("\t")
            if len(fields) <= max(column["genome_ID"], column["NCBI_ID"]):
                continue
            genome_id = fields[column["genome_ID"]]
            order.append(genome_id)
            taxids[genome_id] = fields[column["NCBI_ID"]]
    return order, taxids


def read_two_column(path, value_type=int):
    values = {}
    with open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) >= 2:
                values[fields[0]] = value_type(fields[1])
    return values


def read_counts(paths):
    """genome_id -> (reads, bases), summed over files.

    Accepts ``genome_id, reads, bases`` (count_reads_per_genome.py) and
    ``genome_id, tax_id, reads, bases``.
    """
    counts = {}
    for path in paths:
        with open(path, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                line = line.rstrip("\n").rstrip("\r")
                if not line or line.startswith("#"):
                    continue
                fields = line.split("\t")
                if len(fields) == 3:
                    genome_id, reads, bases = fields[0], fields[1], fields[2]
                elif len(fields) >= 4:
                    genome_id, reads, bases = fields[0], fields[2], fields[3]
                else:
                    continue
                previous = counts.get(genome_id, (0, 0))
                counts[genome_id] = (previous[0] + int(reads), previous[1] + int(bases))
    return counts


def strain_ids_from_profile(path):
    """genome_id -> strain taxid, read back from the profile that was just written."""
    strain_ids = {}
    with open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("@") or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 6 and fields[1] == "strain" and fields[5]:
                strain_ids[fields[5]] = fields[0]
    return strain_ids


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-counts", nargs="+", required=True,
                        help="TSV(s) from count_reads_per_genome.py")
    parser.add_argument("-genome_sizes", required=True, help="TSV from genome_sizes.py")
    parser.add_argument("-metadata", required=True, help="CAMISIM internal/metadata.tsv")
    parser.add_argument("-dmp_dir", help="directory holding names.dmp, merged.dmp, nodes.dmp")
    parser.add_argument("-names", help="names.dmp (alternative to -dmp_dir)")
    parser.add_argument("-merged", help="merged.dmp")
    parser.add_argument("-nodes", help="nodes.dmp")
    parser.add_argument("-sample_id", required=True, help="value for @SampleID")
    parser.add_argument("-out", required=True, help="taxonomic profile to write")
    parser.add_argument("-detail_out", help="optional per-genome TSV")
    parser.add_argument("-contamination_asvs", default="",
                        help="comma-separated ASV ids to keep out of the profile")
    parser.add_argument("-include_zero_abundance", action="store_true",
                        help="also emit genomes without reads as 0.0000 rows, like the "
                             "community-design profile does")
    args = parser.parse_args()

    if args.dmp_dir:
        names = args.names or os.path.join(args.dmp_dir, "names.dmp")
        merged = args.merged or os.path.join(args.dmp_dir, "merged.dmp")
        nodes = args.nodes or os.path.join(args.dmp_dir, "nodes.dmp")
    elif args.names and args.merged and args.nodes:
        names, merged, nodes = args.names, args.merged, args.nodes
    else:
        parser.error("give -dmp_dir, or all of -names -merged -nodes")

    contamination = [asv for asv in args.contamination_asvs.split(",") if asv]

    order, metadata_taxids = read_metadata_order(args.metadata)
    sizes = read_two_column(args.genome_sizes)
    counts = read_counts(args.counts)

    unknown = sorted(set(counts) - set(order))
    if unknown:
        sys.stderr.write(
            "read_based_profile.py: {} genome(s) have reads but are absent from {}, ignored: "
            "{}\n".format(len(unknown), args.metadata, ", ".join(unknown[:5])))

    # Metadata order, so the <taxid>.<index> strain counter runs exactly as it does
    # for the community-design profile. Contamination is dropped before normalising,
    # which renormalises the rest, matching write_taxonomic_profile().
    depth = {}
    total_depth = 0.0
    for genome_id in order:
        if taxonomy.is_contamination_genome(genome_id, contamination):
            continue
        reads, bases = counts.get(genome_id, (0, 0))
        if bases and genome_id not in sizes:
            sys.exit("read_based_profile.py: no genome size for {}".format(genome_id))
        size = sizes.get(genome_id, 0)
        value = (bases / size) if size > 0 else 0.0
        depth[genome_id] = value
        total_depth += value

    if total_depth <= 0:
        sys.exit("read_based_profile.py: no reads on any genome for sample {}".format(args.sample_id))

    percent = {genome_id: value / total_depth for genome_id, value in depth.items()}

    taxonomy.load_taxonomy(names, merged, nodes)

    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    with open(args.out, "wt", encoding="utf-8") as stream:
        taxonomy.stream_taxonomic_profile(
            stream, percent, args.sample_id, args.metadata,
            include_zero_abundance=args.include_zero_abundance)

    observed = sum(1 for value in percent.values() if value > 0)
    sys.stderr.write("read_based_profile.py: sample {} -- {} genome(s) with reads of {} -> {}\n".format(
        args.sample_id, observed, len(percent), args.out))

    if args.detail_out:
        strain_ids = strain_ids_from_profile(args.out)
        detail_dir = os.path.dirname(os.path.abspath(args.detail_out))
        if detail_dir:
            os.makedirs(detail_dir, exist_ok=True)
        with open(args.detail_out, "wt", encoding="utf-8") as out:
            out.write("#genome_id\tstrain_taxid\tncbi_taxid\treads\tbases\tgenome_size\tdepth\tpercentage\n")
            for genome_id in order:
                if genome_id not in depth:
                    continue
                reads, bases = counts.get(genome_id, (0, 0))
                out.write("{}\t{}\t{}\t{}\t{}\t{}\t{:.6g}\t{:.6f}\n".format(
                    genome_id, strain_ids.get(genome_id, ""), metadata_taxids.get(genome_id, ""),
                    reads, bases, sizes.get(genome_id, ""), depth[genome_id],
                    percent[genome_id] * 100.0))


if __name__ == "__main__":
    main()
