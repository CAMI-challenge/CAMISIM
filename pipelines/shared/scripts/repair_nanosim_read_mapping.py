#!/usr/bin/env python
"""Repair a nanosim3 read mapping produced before the collision-free naming fix.

Datasets simulated with the old code have reads mis-attributed in
``reads_mapping_nanosim3.tsv.gz``: NanoSim truncates reference names at the first
``.`` (``ASV35.5__plasmid0__…`` and ``ASV35.9__plasmid0__…`` both become
``ASV35``), and CAMISIM's inverse map held one entry per truncated name across
*all* genomes, so every read of such a group was credited to whichever genome the
map happened to keep. The reads themselves are fine -- only the ``genome_id``,
``tax_id`` and ``read_id`` columns are wrong -- and CAMISIM's per-genome FASTQ
files under ``<sample>/reads/fastq/<simulator>/`` say unambiguously which genome
each read came from. This rebuilds those three columns without re-simulating.

    repair_nanosim_read_mapping.py \\
        -genomes internal/genome_locations.tsv -metadata internal/metadata.tsv \\
        -mapping sample_0/reads/nanosim3/reads_mapping_nanosim3.tsv.gz \\
        -read_dir sample_0/reads/fastq/nanosim3 -prefix sample0_ \\
        -suffix _nanosim3_aligned_reads.fastq.gz \\
        -anonymous_reads sample_0/reads/nanosim3/anonymous_reads_nanosim3.fq.gz \\
        -out repaired/reads_mapping_nanosim3.tsv -report repaired/repair_report_0.tsv

Every input is opened read-only; nothing is ever written in place. The reads and
the gold standard assembly are untouched -- the reads are byte-identical to what
the mapping already describes, and the GSA never used the truncated names.

Resolution has two tiers:

* a colliding group with exactly one genome that received reads in this sample
  needs no read-level work: every ambiguous row belongs to that genome
* otherwise the reads are matched by sequence against the per-genome FASTQs of
  the group's members, which is exact as long as no two members share an
  identical read sequence (checked, and reported if violated)

``read_id`` is rebuilt as ``<sequence>-<index>``, where ``<sequence>`` is the last
record of the true genome carrying that truncated name -- the one NanoSim itself
used, because its ``seq_dict`` assignment keeps the last of a colliding group.

What this does *not* undo: NanoSim drew all of a colliding genome's reads from
that single last record instead of spreading them over its sequences. Fixing that
requires re-simulating on the collision-free naming.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import shutil
import subprocess
import sys
from contextlib import contextmanager

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from nanosim_names import nanosim_legacy_key  # noqa: E402


def log(message):
    sys.stderr.write(message + "\n")
    sys.stderr.flush()


@contextmanager
def open_text(path):
    """Read-only text stream, offloading decompression to pigz/gzip when available."""
    if not path.endswith(".gz"):
        with open(path, "rt", encoding="utf-8", errors="replace") as handle:
            yield handle
        return
    tool = shutil.which("pigz") or shutil.which("gzip")
    if tool is None:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
            yield handle
        return
    process = subprocess.Popen([tool, "-dc", path], stdout=subprocess.PIPE, bufsize=1024 * 1024)
    stream = None
    try:
        import io
        stream = io.TextIOWrapper(process.stdout, encoding="utf-8", errors="replace")
        yield stream
    finally:
        if stream is not None:
            stream.close()
        code = process.wait()
        if code not in (0, None, 2):
            raise RuntimeError("{} failed with exit code {} on {}".format(tool, code, path))


def sequence_digest(sequence):
    return hashlib.blake2b(sequence.encode("ascii", "replace"), digest_size=16).digest()


def read_genome_locations(path, project_dir=""):
    locations = {}
    with open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.rstrip("\n").rstrip("\r")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            fasta = fields[1]
            if project_dir and not os.path.isabs(fasta):
                fasta = os.path.join(project_dir, fasta)
            locations[fields[0]] = fasta
    return locations


def read_metadata_taxids(path):
    taxids = {}
    with open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = handle.readline().rstrip("\n").rstrip("\r").split("\t")
        column = {name: index for index, name in enumerate(header)}
        if "genome_ID" not in column or "NCBI_ID" not in column:
            sys.exit("repair: {} needs genome_ID and NCBI_ID columns".format(path))
        for line in handle:
            fields = line.rstrip("\n").rstrip("\r").split("\t")
            if len(fields) > max(column["genome_ID"], column["NCBI_ID"]):
                taxids[fields[column["genome_ID"]]] = fields[column["NCBI_ID"]]
    return taxids


def index_sequences(locations):
    """Return (key_to_genomes, genome_key_to_sequence).

    ``genome_key_to_sequence[(genome, key)]`` is the *last* sequence of that genome
    carrying the truncated name -- the record NanoSim's seq_dict kept.
    """
    key_to_genomes = {}
    genome_key_to_sequence = {}
    for genome_id, fasta in sorted(locations.items()):
        if not os.path.exists(fasta):
            continue
        with open(fasta, "rt", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if not line.startswith(">"):
                    continue
                sequence_id = line[1:].split()[0].strip()
                key = nanosim_legacy_key(sequence_id)
                key_to_genomes.setdefault(key, set()).add(genome_id)
                genome_key_to_sequence[(genome_id, key)] = sequence_id
    return key_to_genomes, genome_key_to_sequence


def per_genome_read_files(read_dir, prefix, suffixes):
    files = {}
    for name in sorted(os.listdir(read_dir)):
        if not name.startswith(prefix):
            continue
        suffix = next((s for s in suffixes if name.endswith(s)), None)
        if suffix is None:
            continue
        genome_id = name[len(prefix):len(name) - len(suffix)]
        if genome_id:
            files.setdefault(genome_id, []).append(os.path.join(read_dir, name))
    return files


def count_and_digest(paths, collect_digests):
    """(read count, {digest: count}) over 4-line FASTQ files."""
    count = 0
    digests = {}
    for path in paths:
        with open_text(path) as handle:
            while True:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline()
                plus = handle.readline()
                handle.readline()
                if not sequence or not plus:
                    break
                count += 1
                if collect_digests:
                    digest = sequence_digest(sequence.strip())
                    digests[digest] = digests.get(digest, 0) + 1
    return count, digests


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-genomes", required=True, help="internal/genome_locations.tsv")
    parser.add_argument("-metadata", required=True, help="internal/metadata.tsv")
    parser.add_argument("-mapping", required=True, help="reads_mapping_<sim>.tsv(.gz) to repair")
    parser.add_argument("-read_dir", required=True, help="per-genome FASTQ directory of this sample")
    parser.add_argument("-prefix", default="", help="file-name prefix before the genome id")
    parser.add_argument("-suffix", action="append", default=[],
                        help="file-name suffix after the genome id; repeatable")
    parser.add_argument("-anonymous_reads", default=None,
                        help="anonymous FASTQ of this sample; only needed when a colliding "
                             "group has more than one genome with reads")
    parser.add_argument("-out", required=True, help="repaired mapping (never written in place)")
    parser.add_argument("-report", default=None, help="optional per-genome TSV of what changed")
    parser.add_argument("-projectDir", default="", help="root for relative FASTA paths")
    parser.add_argument("-force", action="store_true", help="overwrite an existing -out")
    args = parser.parse_args()

    if not args.suffix:
        parser.error("-suffix is required (e.g. -suffix _nanosim3_aligned_reads.fastq.gz)")
    if os.path.abspath(args.out) == os.path.abspath(args.mapping):
        sys.exit("repair: refusing to write over the input mapping; give a different -out")
    if os.path.exists(args.out) and not args.force:
        sys.exit("repair: {} exists; pass -force to overwrite".format(args.out))

    locations = read_genome_locations(args.genomes, args.projectDir)
    taxids = read_metadata_taxids(args.metadata)
    key_to_genomes, genome_key_to_sequence = index_sequences(locations)
    colliding = {key: sorted(genomes) for key, genomes in key_to_genomes.items() if len(genomes) > 1}
    log("repair: {} genome(s), {} colliding nanosim name(s)".format(len(locations), len(colliding)))

    read_files = per_genome_read_files(args.read_dir, args.prefix, args.suffix)
    genome_read_counts = {}
    for genome_id, paths in read_files.items():
        count, _ = count_and_digest(paths, collect_digests=False)
        genome_read_counts[genome_id] = count

    # Which colliding groups actually need read-level work in this sample?
    active_by_key = {}
    for key, genomes in colliding.items():
        active = [g for g in genomes if genome_read_counts.get(g, 0) > 0]
        if active:
            active_by_key[key] = active
    needs_sequences = {key: active for key, active in active_by_key.items() if len(active) > 1}
    log("repair: {} colliding name(s) present in this sample, {} need read-level matching".format(
        len(active_by_key), len(needs_sequences)))

    # ---- pass 1 over the mapping: which anonymous reads are ambiguous? -------
    ambiguous_ids = set()
    rows_by_key = {}
    with open_text(args.mapping) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").rstrip("\r").split("\t")
            if len(fields) < 4:
                continue
            key = nanosim_legacy_key(fields[3].rsplit("-", 1)[0])
            if key in active_by_key:
                rows_by_key[key] = rows_by_key.get(key, 0) + 1
                if key in needs_sequences:
                    ambiguous_ids.add(fields[0])
    log("repair: {} mapping row(s) carry a colliding name, {} need sequence matching".format(
        sum(rows_by_key.values()), len(ambiguous_ids)))

    # ---- resolve the ones that need sequences -------------------------------
    digest_to_genome = {}
    if needs_sequences:
        if not args.anonymous_reads:
            sys.exit("repair: {} colliding name(s) have several genomes with reads, so "
                     "-anonymous_reads is required".format(len(needs_sequences)))
        ambiguous_digest_owner = {}
        clashes = []
        for key, active in sorted(needs_sequences.items()):
            for genome_id in active:
                _, digests = count_and_digest(read_files[genome_id], collect_digests=True)
                for digest in digests:
                    owner = ambiguous_digest_owner.get(digest)
                    if owner is not None and owner != genome_id:
                        clashes.append((owner, genome_id))
                    else:
                        ambiguous_digest_owner[digest] = genome_id
        if clashes:
            sys.exit("repair: {} read sequence(s) occur in more than one genome of a colliding "
                     "group (e.g. {} / {}), so they cannot be told apart".format(
                         len(clashes), clashes[0][0], clashes[0][1]))
        digest_to_genome = ambiguous_digest_owner
        log("repair: indexed {} distinct read sequence(s) from {} genome(s)".format(
            len(digest_to_genome), sum(len(a) for a in needs_sequences.values())))

    resolved = {}
    if ambiguous_ids:
        found = 0
        with open_text(args.anonymous_reads) as handle:
            while True:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline()
                handle.readline()
                handle.readline()
                if not sequence:
                    break
                anonymous_id = header[1:].split()[0] if len(header) > 1 else ""
                if anonymous_id in ambiguous_ids:
                    genome_id = digest_to_genome.get(sequence_digest(sequence.strip()))
                    if genome_id is not None:
                        resolved[anonymous_id] = genome_id
                        found += 1
        log("repair: resolved {}/{} ambiguous read(s) by sequence".format(found, len(ambiguous_ids)))
        missing = len(ambiguous_ids) - found
        if missing:
            sys.exit("repair: {} ambiguous read(s) were not found in the per-genome FASTQs; "
                     "the mapping and {} may not belong together".format(missing, args.read_dir))

    # ---- pass 2 over the mapping: write the repaired file --------------------
    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    changed = 0
    total = 0
    per_genome_before = {}
    per_genome_after = {}
    with open_text(args.mapping) as handle, open(args.out, "wt", encoding="utf-8") as out:
        for line in handle:
            if line.startswith("#"):
                out.write(line if line.endswith("\n") else line + "\n")
                continue
            stripped = line.rstrip("\n").rstrip("\r")
            if not stripped:
                continue
            fields = stripped.split("\t")
            if len(fields) < 4:
                out.write(stripped + "\n")
                continue
            total += 1
            anonymous_id, genome_id, tax_id, read_id = fields[0], fields[1], fields[2], fields[3]
            per_genome_before[genome_id] = per_genome_before.get(genome_id, 0) + 1

            sequence_id, _, index = read_id.rpartition("-")
            key = nanosim_legacy_key(sequence_id) if sequence_id else None

            true_genome = None
            if key in needs_sequences:
                true_genome = resolved.get(anonymous_id)
            elif key in active_by_key:
                true_genome = active_by_key[key][0]

            if true_genome is not None and true_genome != genome_id:
                new_sequence = genome_key_to_sequence.get((true_genome, key), sequence_id)
                fields[1] = true_genome
                fields[2] = taxids.get(true_genome, tax_id)
                fields[3] = "{}-{}".format(new_sequence, index)
                changed += 1
            elif true_genome is not None:
                # right genome already, but the sequence may name a sibling record
                new_sequence = genome_key_to_sequence.get((true_genome, key), sequence_id)
                if new_sequence != sequence_id:
                    fields[3] = "{}-{}".format(new_sequence, index)
                    changed += 1

            per_genome_after[fields[1]] = per_genome_after.get(fields[1], 0) + 1
            out.write("\t".join(fields) + "\n")

    log("repair: {} of {} row(s) rewritten -> {}".format(changed, total, args.out))

    # ---- verify against the per-genome read counts --------------------------
    absent = []
    real = []
    for genome_id, count in sorted(genome_read_counts.items()):
        after = per_genome_after.get(genome_id, 0)
        if after == count:
            continue
        if after == 0 and per_genome_before.get(genome_id, 0) == 0:
            # simulated but deliberately kept out of the ground truth (contamination)
            absent.append((genome_id, count, after))
        else:
            real.append((genome_id, count, after))
    if absent:
        log("repair: {} genome(s) have reads but no mapping rows (contamination is expected "
            "here): {}".format(len(absent), ", ".join(g for g, _, _ in absent[:5])))
    if real:
        log("repair: WARNING -- {} genome(s) still disagree with their FASTQ read count:".format(len(real)))
        for genome_id, expected, got in real[:10]:
            log("    {}: fastq {} vs mapping {}".format(genome_id, expected, got))
    else:
        log("repair: verified -- every genome's row count matches its per-genome FASTQ")

    if args.report:
        report_dir = os.path.dirname(os.path.abspath(args.report))
        if report_dir:
            os.makedirs(report_dir, exist_ok=True)
        with open(args.report, "wt", encoding="utf-8") as report:
            report.write("#genome_id\trows_before\trows_after\tfastq_reads\tdelta\n")
            for genome_id in sorted(set(per_genome_before) | set(per_genome_after) | set(genome_read_counts)):
                before = per_genome_before.get(genome_id, 0)
                after = per_genome_after.get(genome_id, 0)
                report.write("{}\t{}\t{}\t{}\t{}\n".format(
                    genome_id, before, after, genome_read_counts.get(genome_id, 0), after - before))

    return 1 if real else 0


if __name__ == "__main__":
    sys.exit(main())
