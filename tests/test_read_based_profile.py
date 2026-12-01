#!/usr/bin/env python
"""Tests for the read-derived taxonomic profile and the nanosim mapping repair.

    python tests/test_read_based_profile.py

Standard library only (build_ncbi_taxonomy needs nothing else). Everything runs
on a synthetic four-genome community with its own miniature NCBI taxdump, so the
tests are fast and independent of any dataset.
"""
from __future__ import annotations

import gzip
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SHARED = os.path.join(ROOT, "pipelines", "shared", "scripts")
META_SCRIPTS = os.path.join(ROOT, "pipelines", "metagenomic", "scripts")
sys.path.insert(0, SHARED)
sys.path.insert(0, META_SCRIPTS)

FAILURES = []


def check(condition, message):
    if not condition:
        FAILURES.append(message)
        print("  FAIL: " + message)
    return condition


def test(fn):
    print(fn.__name__)
    before = len(FAILURES)
    try:
        fn()
    except Exception as error:  # noqa: BLE001
        FAILURES.append("{}: raised {!r}".format(fn.__name__, error))
        print("  FAIL: raised {!r}".format(error))
        return
    if len(FAILURES) == before:
        print("  ok")


def run(script, *args):
    result = subprocess.run([sys.executable, os.path.join(SHARED, script)] + [str(a) for a in args],
                            capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError("{} failed: {}".format(script, result.stderr.strip()[-800:]))
    return result


# -- a miniature community -------------------------------------------------
#
# ASV1  species 1590, no strain node   -> synthetic strain 1590.1
# ASV2  species 1590, no strain node   -> synthetic strain 1590.2
# ASV3  strain  1590999                -> real strain taxid
# pASVa / pASVb  plasmids, sequence ids collide under nanosim's truncation

NODES = [
    ("1", "1", "no rank"),
    # 10239 is only here so build_ncbi_taxonomy sees an "acellular root" rank and
    # uses the modern three-track scheme instead of falling back to LEGACY_RANKS.
    ("10239", "1", "acellular root"),
    ("131567", "1", "cellular root"),
    ("2", "131567", "domain"),
    ("1783272", "2", "kingdom"),
    ("1239", "1783272", "phylum"),
    ("91061", "1239", "class"),
    ("186826", "91061", "order"),
    ("33958", "186826", "family"),
    ("2767842", "33958", "genus"),
    ("1590", "2767842", "species"),
    ("1590999", "1590", "strain"),
    ("45202", "1", "species"),
]
NAMES = {
    "1": "root", "10239": "Viruses", "131567": "cellular organisms", "2": "Bacteria", "1783272": "Bacillati",
    "1239": "Bacillota", "91061": "Bacilli", "186826": "Lactobacillales",
    "33958": "Lactobacillaceae", "2767842": "Lactiplantibacillus",
    "1590": "Lactiplantibacillus plantarum", "1590999": "Lactiplantibacillus plantarum XYZ",
    "45202": "unidentified plasmid",
}
GENOMES = {
    "ASV1": ("1590", ["NZ_AAAA01000001.1", "NZ_AAAA01000002.1"], "known_strain"),
    "ASV2": ("1590", ["NZ_BBBB01000001.1"], "known_strain"),
    "ASV3": ("1590999", ["NZ_CCCC01000001.1"], "known_strain"),
    "pASVa": ("45202", ["HOST7.1__plasmid0__NZ_DDDD01.1__rot0",
                        "HOST7.1__plasmid0__NZ_DDDD01.1__rot1"], "plasmid"),
    "pASVb": ("45202", ["HOST7.9__plasmid0__NZ_EEEE01.1__rot0",
                        "HOST7.9__plasmid0__NZ_EEEE01.1__rot1"], "plasmid"),
}
# Distinct per-genome sequence content, so reads can be told apart by sequence.
BASE = {"ASV1": "ACGT", "ASV2": "AACC", "ASV3": "AAGG", "pASVa": "TTGA", "pASVb": "TTCA"}


def build_community(workdir):
    taxdump = os.path.join(workdir, "taxdump")
    os.makedirs(taxdump, exist_ok=True)
    with open(os.path.join(taxdump, "nodes.dmp"), "w") as out:
        for taxid, parent, rank in NODES:
            out.write("{}\t|\t{}\t|\t{}\t|\n".format(taxid, parent, rank))
    with open(os.path.join(taxdump, "names.dmp"), "w") as out:
        for taxid, name in NAMES.items():
            out.write("{}\t|\t{}\t|\t\t|\tscientific name\t|\n".format(taxid, name))
    open(os.path.join(taxdump, "merged.dmp"), "w").close()

    locations = os.path.join(workdir, "genome_locations.tsv")
    metadata = os.path.join(workdir, "metadata.tsv")
    with open(locations, "w") as loc, open(metadata, "w") as meta:
        meta.write("genome_ID\tOTU\tNCBI_ID\tnovelty_category\n")
        for genome_id, (taxid, sequence_ids, novelty) in GENOMES.items():
            fasta = os.path.join(workdir, genome_id + ".fa")
            with open(fasta, "w") as handle:
                for index, sequence_id in enumerate(sequence_ids):
                    handle.write(">{}\n{}\n".format(sequence_id, BASE[genome_id] * (250 + index * 10)))
            loc.write("{}\t{}\n".format(genome_id, fasta))
            meta.write("{}\t{}\t{}\t{}\n".format(genome_id, taxid, taxid, novelty))
    return taxdump, locations, metadata


def write_fastq(path, records, compress=False):
    text = "".join("@{}\n{}\n+\n{}\n".format(name, seq, "I" * len(seq)) for name, seq in records)
    if compress:
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        with open(path, "w") as handle:
            handle.write(text)


# -- counting --------------------------------------------------------------


def test_count_reads_per_genome_counts_real_lengths():
    workdir = tempfile.mkdtemp()
    try:
        reads = os.path.join(workdir, "r.fq")
        write_fastq(reads, [("a", "ACGT"), ("b", "ACGTACGT"), ("c", "A" * 100)])
        out = os.path.join(workdir, "counts.tsv")
        run("count_reads_per_genome.py", "-genome_id", "ASV1", "-out", out, reads)
        rows = [l.split("\t") for l in open(out).read().splitlines() if not l.startswith("#")]
        check(rows == [["ASV1", "3", "112"]], "wrong counts: {}".format(rows))

        # gzip and multiple files (paired end) accumulate
        gz = os.path.join(workdir, "r2.fq.gz")
        write_fastq(gz, [("d", "GG")], compress=True)
        run("count_reads_per_genome.py", "-genome_id", "ASV1", "-out", out, reads, gz)
        rows = [l.split("\t") for l in open(out).read().splitlines() if not l.startswith("#")]
        check(rows == [["ASV1", "4", "114"]], "gz/multi-file counts wrong: {}".format(rows))

        # directory mode derives the genome id from the file name
        read_dir = os.path.join(workdir, "per_genome")
        os.makedirs(read_dir)
        write_fastq(os.path.join(read_dir, "sample0_ASV1_nanosim3_aligned_reads.fastq"),
                    [("a", "ACGT")])
        write_fastq(os.path.join(read_dir, "sample0_pASVa_nanosim3_aligned_reads.fastq"),
                    [("b", "AC"), ("c", "GT")])
        run("count_reads_per_genome.py", "-read_dir", read_dir, "-prefix", "sample0_",
            "-suffix", "_nanosim3_aligned_reads.fastq", "-out", out)
        got = dict((l.split("\t")[0], l.split("\t")[1:]) for l in open(out).read().splitlines()
                   if not l.startswith("#"))
        check(got == {"ASV1": ["1", "4"], "pASVa": ["2", "4"]}, "directory mode wrong: {}".format(got))

        # -simulator derives the genome id without a per-simulator suffix table, and
        # copes with a genome id that itself contains the marker
        for name, records in (("sample0_ASV1_art1.fq", [("a", "AC")]),
                              ("sample0_ASV1_art2.fq", [("b", "GT")]),
                              ("sample0_X_art_9_art1.fq", [("c", "AAA")]),
                              ("sample0_X_art_9_art2.fq", [("d", "T")])):
            write_fastq(os.path.join(read_dir, name), records)
        run("count_reads_per_genome.py", "-read_dir", read_dir, "-prefix", "sample0_",
            "-simulator", "art", "-out", out)
        got = dict((l.split("\t")[0], l.split("\t")[1:]) for l in open(out).read().splitlines()
                   if not l.startswith("#"))
        check(got == {"ASV1": ["2", "4"], "X_art_9": ["2", "4"]},
              "-simulator mode wrong: {}".format(got))

        run("count_reads_per_genome.py", "-read_dir", read_dir, "-prefix", "sample0_",
            "-simulator", "nanosim3", "-out", out)
        got = dict((l.split("\t")[0], l.split("\t")[1:]) for l in open(out).read().splitlines()
                   if not l.startswith("#"))
        check(got == {"ASV1": ["1", "4"], "pASVa": ["2", "4"]},
              "-simulator should also match _<sim>_aligned_reads names: {}".format(got))
    finally:
        shutil.rmtree(workdir)


def test_genome_sizes():
    workdir = tempfile.mkdtemp()
    try:
        _, locations, _ = build_community(workdir)
        out = os.path.join(workdir, "genome_sizes.tsv")
        run("genome_sizes.py", "-genomes", locations, "-out", out)
        sizes = dict(l.split("\t") for l in open(out).read().splitlines() if not l.startswith("#"))
        check(sizes["ASV1"] == str(250 * 4 + 260 * 4), "ASV1 size wrong: {}".format(sizes["ASV1"]))
        check(len(sizes) == len(GENOMES), "expected one row per genome")
    finally:
        shutil.rmtree(workdir)


# -- the profile -----------------------------------------------------------


def profile_rows(path):
    rows = {}
    for line in open(path):
        if line.startswith("@") or line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) >= 6:
            rows.setdefault(fields[1], []).append(fields)
    return rows


def make_profile(workdir, counts_per_genome, extra=()):
    taxdump, locations, metadata = build_community(workdir)
    sizes = os.path.join(workdir, "genome_sizes.tsv")
    run("genome_sizes.py", "-genomes", locations, "-out", sizes)
    counts = os.path.join(workdir, "counts.tsv")
    with open(counts, "w") as out:
        out.write("#genome_id\treads\tbases\n")
        for genome_id, (reads, bases) in counts_per_genome.items():
            out.write("{}\t{}\t{}\n".format(genome_id, reads, bases))
    profile = os.path.join(workdir, "profile.txt")
    detail = os.path.join(workdir, "detail.tsv")
    run("read_based_profile.py", "-counts", counts, "-genome_sizes", sizes, "-metadata", metadata,
        "-dmp_dir", taxdump, "-sample_id", "0", "-out", profile, "-detail_out", detail, *extra)
    return profile, detail, sizes, metadata, taxdump


def test_profile_abundance_is_depth_normalised():
    workdir = tempfile.mkdtemp()
    try:
        # Equal bases on unequal genomes: abundance must follow bases/size, not bases.
        profile, detail, sizes_path, _, _ = make_profile(
            workdir, {"ASV1": (10, 20400), "ASV2": (10, 20400)})
        sizes = {l.split("\t")[0]: int(l.split("\t")[1])
                 for l in open(sizes_path).read().splitlines() if not l.startswith("#")}
        depth = {"ASV1": 20400 / sizes["ASV1"], "ASV2": 20400 / sizes["ASV2"]}
        total = depth["ASV1"] + depth["ASV2"]
        strains = {r[5]: float(r[4]) for r in profile_rows(profile).get("strain", []) if r[5]}
        for genome_id in ("ASV1", "ASV2"):
            expected = 100 * depth[genome_id] / total
            check(abs(strains[genome_id] - expected) < 0.01,
                  "{} should be {:.4f}, got {}".format(genome_id, expected, strains.get(genome_id)))
        check(sizes["ASV1"] != sizes["ASV2"], "the two genomes must differ in size for this test")
        total = sum(float(r[4]) for r in profile_rows(profile).get("strain", []))
        check(abs(total - 100.0) < 0.01, "strain rank should sum to 100, got {}".format(total))
    finally:
        shutil.rmtree(workdir)


def test_profile_keeps_genomes_without_a_strain_node():
    workdir = tempfile.mkdtemp()
    try:
        profile, _, _, _, _ = make_profile(
            workdir, {"ASV1": (10, 2040), "ASV2": (10, 1000), "ASV3": (10, 1000)})
        strains = {r[5]: r[0] for r in profile_rows(profile).get("strain", []) if r[5]}
        check(strains.get("ASV1") == "1590.1", "ASV1 should get 1590.1, got {}".format(strains.get("ASV1")))
        check(strains.get("ASV2") == "1590.2", "ASV2 should get 1590.2, got {}".format(strains.get("ASV2")))
        real = [r for r in profile_rows(profile).get("strain", []) if r[0] == "1590999"]
        check(real, "the genome with a real strain taxid should get a strain row")
        check(real and real[0][5] == "ASV3" and real[0][6] == "1590999",
              "a real strain taxid row names its genome and OTU, got {}".format(real[0][5:7] if real else None))
    finally:
        shutil.rmtree(workdir)


def test_strain_ids_match_the_community_design_profile():
    """The <taxid>.<index> counter must run over every genome, not just the observed ones."""
    workdir = tempfile.mkdtemp()
    try:
        # only ASV2 has reads; it is the *second* 1590 genome, so it must stay 1590.2
        profile, _, _, _, _ = make_profile(workdir, {"ASV2": (10, 1000)})
        strains = {r[5]: r[0] for r in profile_rows(profile).get("strain", []) if r[5]}
        check(strains == {"ASV2": "1590.2"},
              "expected only ASV2 as 1590.2, got {}".format(strains))
    finally:
        shutil.rmtree(workdir)


def test_include_zero_abundance_and_contamination():
    workdir = tempfile.mkdtemp()
    try:
        profile, _, _, _, _ = make_profile(workdir, {"ASV2": (10, 1000)}, extra=("-include_zero_abundance",))
        strains = {r[5]: r[0] for r in profile_rows(profile).get("strain", []) if r[5]}
        check(strains.get("ASV1") == "1590.1" and strains.get("ASV2") == "1590.2",
              "-include_zero_abundance should emit unobserved genomes too, got {}".format(strains))

        workdir2 = tempfile.mkdtemp()
        try:
            profile2, _, _, _, _ = make_profile(
                workdir2, {"ASV1": (10, 2040), "ASV2": (10, 1000)},
                extra=("-contamination_asvs", "ASV1"))
            strains2 = {r[5]: float(r[4]) for r in profile_rows(profile2).get("strain", []) if r[5]}
            check("ASV1" not in strains2, "a contamination ASV must not appear")
            check(abs(strains2.get("ASV2", 0) - 100.0) < 0.01,
                  "the rest must renormalise to 100 after dropping contamination")
        finally:
            shutil.rmtree(workdir2)
    finally:
        shutil.rmtree(workdir)


def test_plasmids_land_on_the_other_entries_track():
    workdir = tempfile.mkdtemp()
    try:
        profile, _, _, _, _ = make_profile(workdir, {"ASV1": (10, 2040), "pASVa": (10, 1000)})
        rows = profile_rows(profile)
        check("other entries" in rows, "the plasmid track root is missing")
        plasmid = [r for r in rows.get("strain", []) if r[5] == "pASVa"]
        check(plasmid, "the plasmid should have a strain row")
        check(plasmid and plasmid[0][0].startswith("45202."),
              "plasmid strain taxid should be 45202.<n>, got {}".format(plasmid and plasmid[0][0]))
    finally:
        shutil.rmtree(workdir)


# -- the repair ------------------------------------------------------------


def build_sample(workdir, reads_per_genome, winner):
    """Per-genome FASTQs plus a mapping that credits the whole colliding group to `winner`."""
    taxdump, locations, metadata = build_community(workdir)
    read_dir = os.path.join(workdir, "per_genome")
    os.makedirs(read_dir, exist_ok=True)

    truth = {}
    anonymous = []
    counter = 0
    mapping_rows = []
    for genome_id, count in reads_per_genome.items():
        records = []
        for i in range(count):
            # distinct per genome and per read, as real long reads are
            sequence = BASE[genome_id] * (30 + i)
            records.append(("{}_{}_aligned_{}_F_0_100_0".format(
                GENOMES[genome_id][1][-1].split(".")[0], 100 + i, i), sequence))
            anonymous_id = "S0R{}".format(counter)
            anonymous.append((anonymous_id, sequence))
            truth[anonymous_id] = genome_id
            reported = winner.get(genome_id, genome_id)
            mapping_rows.append((anonymous_id, reported, GENOMES[reported][0],
                                 "{}-{}".format(GENOMES[reported][1][-1], i)))
            counter += 1
        write_fastq(os.path.join(read_dir, "sample0_{}_nanosim3_aligned_reads.fastq".format(genome_id)),
                    records)

    mapping = os.path.join(workdir, "reads_mapping_nanosim3.tsv")
    with open(mapping, "w") as out:
        out.write("#anonymous_read_id\tgenome_id\ttax_id\tread_id\n")
        for row in mapping_rows:
            out.write("\t".join(row) + "\n")
    anonymous_path = os.path.join(workdir, "anonymous_reads_nanosim3.fq")
    write_fastq(anonymous_path, anonymous)
    return locations, metadata, mapping, read_dir, anonymous_path, truth


def repaired_genomes(path):
    result = {}
    for line in open(path):
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        result[fields[0]] = fields[1]
    return result


def test_repair_single_active_member_needs_no_reads():
    workdir = tempfile.mkdtemp()
    try:
        # only pASVa has reads, but the mapping credits them to pASVb
        locations, metadata, mapping, read_dir, _, truth = build_sample(
            workdir, {"pASVa": 5, "ASV1": 3}, winner={"pASVa": "pASVb"})
        out = os.path.join(workdir, "repaired.tsv")
        run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
            "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
            "-suffix", "_nanosim3_aligned_reads.fastq", "-out", out)
        got = repaired_genomes(out)
        check(got == truth, "repair without sequence matching wrong: {}".format(
            {k: v for k, v in got.items() if truth.get(k) != v}))
        # read_id must now name a sequence of the true genome
        for line in open(out):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if fields[1] == "pASVa":
                check(fields[3].rsplit("-", 1)[0] in GENOMES["pASVa"][1],
                      "read_id should name a pASVa sequence, got {}".format(fields[3]))
                break
    finally:
        shutil.rmtree(workdir)


def test_repair_resolves_several_active_members_by_sequence():
    workdir = tempfile.mkdtemp()
    try:
        # both plasmids have reads and the mapping credits all of them to pASVb
        locations, metadata, mapping, read_dir, anonymous, truth = build_sample(
            workdir, {"pASVa": 6, "pASVb": 4, "ASV2": 2}, winner={"pASVa": "pASVb"})
        out = os.path.join(workdir, "repaired.tsv")
        report = os.path.join(workdir, "report.tsv")
        run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
            "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
            "-suffix", "_nanosim3_aligned_reads.fastq", "-anonymous_reads", anonymous,
            "-out", out, "-report", report)
        got = repaired_genomes(out)
        wrong = {k: (truth[k], v) for k, v in got.items() if truth.get(k) != v}
        check(not wrong, "sequence matching mis-assigned {}".format(wrong))
        counts = {}
        for genome in got.values():
            counts[genome] = counts.get(genome, 0) + 1
        check(counts == {"pASVa": 6, "pASVb": 4, "ASV2": 2},
              "row counts after repair wrong: {}".format(counts))
        deltas = [l.split("\t") for l in open(report).read().splitlines() if not l.startswith("#")]
        check(sum(int(d[4]) for d in deltas) == 0, "the report's deltas must sum to zero")
    finally:
        shutil.rmtree(workdir)


def test_repair_needs_the_anonymous_reads_when_ambiguous():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, mapping, read_dir, _, _ = build_sample(
            workdir, {"pASVa": 3, "pASVb": 3}, winner={"pASVa": "pASVb"})
        out = os.path.join(workdir, "repaired.tsv")
        try:
            run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
                "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
                "-suffix", "_nanosim3_aligned_reads.fastq", "-out", out)
            check(False, "should refuse to guess without -anonymous_reads")
        except RuntimeError as error:
            check("anonymous_reads" in str(error), "unhelpful error: {}".format(error))
    finally:
        shutil.rmtree(workdir)


def test_repair_never_writes_in_place():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, mapping, read_dir, _, _ = build_sample(
            workdir, {"pASVa": 2}, winner={})
        try:
            run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
                "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
                "-suffix", "_nanosim3_aligned_reads.fastq", "-out", mapping)
            check(False, "writing over the input mapping must be refused")
        except RuntimeError as error:
            check("refusing" in str(error), "unhelpful error: {}".format(error))
        existing = os.path.join(workdir, "already.tsv")
        open(existing, "w").write("keep me")
        try:
            run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
                "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
                "-suffix", "_nanosim3_aligned_reads.fastq", "-out", existing)
            check(False, "an existing output must not be clobbered without -force")
        except RuntimeError:
            check(open(existing).read() == "keep me", "the existing file was modified")
    finally:
        shutil.rmtree(workdir)


def test_repair_leaves_untouched_rows_byte_identical():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, mapping, read_dir, _, _ = build_sample(
            workdir, {"pASVa": 3, "ASV1": 4, "ASV2": 2}, winner={"pASVa": "pASVb"})
        out = os.path.join(workdir, "repaired.tsv")
        run("repair_nanosim_read_mapping.py", "-genomes", locations, "-metadata", metadata,
            "-mapping", mapping, "-read_dir", read_dir, "-prefix", "sample0_",
            "-suffix", "_nanosim3_aligned_reads.fastq", "-out", out)
        before = [l for l in open(mapping).read().splitlines() if "pASV" not in l]
        after = [l for l in open(out).read().splitlines() if "pASV" not in l]
        check(before == after, "rows of unaffected genomes must not change")
    finally:
        shutil.rmtree(workdir)


def test_scripts_have_working_help():
    for script in ("count_reads_per_genome.py", "genome_sizes.py", "read_based_profile.py",
                   "repair_nanosim_read_mapping.py"):
        result = subprocess.run([sys.executable, os.path.join(SHARED, script), "--help"],
                                capture_output=True, text=True)
        check(result.returncode == 0, "{} --help failed: {}".format(script, result.stderr[:200]))


if __name__ == "__main__":
    for case in [
        test_count_reads_per_genome_counts_real_lengths,
        test_genome_sizes,
        test_profile_abundance_is_depth_normalised,
        test_profile_keeps_genomes_without_a_strain_node,
        test_strain_ids_match_the_community_design_profile,
        test_include_zero_abundance_and_contamination,
        test_plasmids_land_on_the_other_entries_track,
        test_repair_single_active_member_needs_no_reads,
        test_repair_resolves_several_active_members_by_sequence,
        test_repair_needs_the_anonymous_reads_when_ambiguous,
        test_repair_never_writes_in_place,
        test_repair_leaves_untouched_rows_byte_identical,
        test_scripts_have_working_help,
    ]:
        test(case)

    print()
    if FAILURES:
        print("{} failure(s)".format(len(FAILURES)))
        for failure in FAILURES:
            print("  - " + failure)
        sys.exit(1)
    print("all tests passed")
