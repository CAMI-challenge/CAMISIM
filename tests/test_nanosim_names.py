#!/usr/bin/env python
"""Tests for the collision-free NanoSim reference naming.

Run with::

    python tests/test_nanosim_names.py

Only the standard library and Biopython (already required by the scripts under
test) are needed; there is no pytest dependency.

The regression these tests pin down: NanoSim rewrites reference names to
``name.split('.')[0]`` with ``_`` turned into ``-``.  That is not injective, and
CAMISIM used it as a dictionary key in two places, so circularly permuted
plasmids such as ``ASV35.5__plasmid0__...`` and ``ASV35.9__plasmid0__...`` (both
``ASV35``) had all their reads attributed to a single genome.
"""
from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
import tempfile

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "pipelines", "shared", "scripts")
sys.path.insert(0, SCRIPTS)

from nanosim_names import (  # noqa: E402
    AmbiguousNanosimName,
    build_reverse_map,
    is_nanosim_safe_id,
    nanosim_legacy_key,
    nanosim_safe_id,
    write_safe_reference,
)
from goldstandardfileformat import GoldStandardFileFormat  # noqa: E402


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
    except Exception as error:  # noqa: BLE001 - a raising test is a failing test
        FAILURES.append("{}: raised {!r}".format(fn.__name__, error))
        print("  FAIL: raised {!r}".format(error))
        return
    if len(FAILURES) == before:
        print("  ok")


def nanosim_transform(sequence_name):
    """Exactly what NanoSim does to a reference name (simulator.py, genome mode)::

        info = re.split(r'[_\\s]\\s*', seqN)
        chr_name = "-".join(info)
        seq_dict[chr_name.split(".")[0]] = seqS
    """
    return "-".join(re.split(r"[_\s]\s*", sequence_name)).split(".")[0]


# Two plasmids whose circular permutations all collapse onto 'ASV35', plus a
# normal multi-contig bacterial genome. This mirrors pASV13 / pASV14.
PLASMID_A = ["ASV35.5__plasmid0__NZ_JAWDET010000005.1__rot{}".format(i) for i in range(3)]
PLASMID_B = ["ASV35.9__plasmid0__NZ_JAGHEE010000005.1__rot{}".format(i) for i in range(3)]
BACTERIUM = ["NZ_JAZHMI01000000{}.1".format(i) for i in range(1, 4)]


def test_nanosim_would_collapse_the_original_names():
    """The premise: NanoSim's rewriting really is lossy for these names."""
    check(len({nanosim_transform(s) for s in PLASMID_A}) == 1,
          "all permutations of plasmid A should collapse to one NanoSim name")
    check(nanosim_transform(PLASMID_A[0]) == nanosim_transform(PLASMID_B[0]),
          "the two plasmids should collide under NanoSim's rewriting")
    check(nanosim_transform(PLASMID_A[0]) == "ASV35",
          "the collapsed name should be 'ASV35'")
    check(len({nanosim_transform(s) for s in BACTERIUM}) == 3,
          "distinct accessions should not collapse")
    check(nanosim_transform(BACTERIUM[0]) == "NZ-JAZHMI010000001",
          "bacterial contig should map to NZ-JAZHMI010000001")


def test_safe_ids_survive_nanosims_rewriting():
    """A safe id must be a fixed point of NanoSim's transformation."""
    names = PLASMID_A + PLASMID_B + BACTERIUM + [
        "plain", "with space in header", "a.b.c", "x__y__z", "UPPER_case.1",
        "*weird*|chars;here", "1234", "-leading-dash", "trailing.",
    ]
    for name in names:
        safe = nanosim_safe_id(name)
        check(nanosim_transform(safe) == safe,
              "safe id for {!r} is not a fixed point: {} -> {}".format(
                  name, safe, nanosim_transform(safe)))
        check(is_nanosim_safe_id(safe), "safe id {!r} not recognised".format(safe))
        # The read-name parser used everywhere strips exactly 7 trailing fields.
        read_name = "{}_1234_aligned_0_F_10_500_3".format(safe)
        check(read_name.rsplit("_", 7)[0] == safe,
              "read name for {!r} does not parse back".format(name))


def test_safe_ids_are_injective_and_deterministic():
    names = PLASMID_A + PLASMID_B + BACTERIUM
    safe = [nanosim_safe_id(n) for n in names]
    check(len(set(safe)) == len(names), "safe ids are not unique")
    check(safe == [nanosim_safe_id(n) for n in names], "safe ids are not deterministic")
    check(nanosim_safe_id("x") != nanosim_safe_id("y"), "distinct inputs gave the same id")


def write_fasta(path, sequence_ids, length=120):
    with open(path, "w") as handle:
        for index, sequence_id in enumerate(sequence_ids):
            handle.write(">{}\n".format(sequence_id))
            base = "ACGT"[index % 4]
            handle.write((base * length) + "\n")


def test_write_safe_reference_preserves_the_sequences():
    workdir = tempfile.mkdtemp()
    try:
        source = os.path.join(workdir, "genome.fa")
        safe = os.path.join(workdir, "safe.fa")
        mapping = os.path.join(workdir, "names.tsv")
        ids = PLASMID_A + BACTERIUM
        write_fasta(source, ids)

        result = write_safe_reference(source, safe, mapping)

        source_headers, source_seqs = read_fasta(source)
        safe_headers, safe_seqs = read_fasta(safe)
        check(source_seqs == safe_seqs, "sequences changed")
        check(len(safe_headers) == len(source_headers), "record count changed")
        check(safe_headers == [nanosim_safe_id(i) for i in ids],
              "headers are not the expected safe ids, in the original order")
        check(result == dict(zip(safe_headers, source_headers)), "returned map is wrong")
        check(os.path.exists(mapping), "map file was not written")
        with open(mapping) as handle:
            rows = [line.split("\t") for line in handle if not line.startswith("#")]
        check(len(rows) == len(ids), "map file has the wrong number of rows")

        # NanoSim reads its reference with a plain dict, so a collision silently drops
        # sequences. With safe names no key is reused.
        check(len({nanosim_transform(h) for h in safe_headers}) == len(ids),
              "safe headers still collapse under NanoSim's rewriting")

        duplicated = os.path.join(workdir, "dup.fa")
        write_fasta(duplicated, ["same", "same"])
        try:
            write_safe_reference(duplicated, os.path.join(workdir, "dup.safe.fa"))
            check(False, "duplicate sequence ids should be rejected")
        except ValueError:
            pass
    finally:
        shutil.rmtree(workdir)


def read_fasta(path):
    headers, sequences, current = [], [], []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                headers.append(line[1:].strip())
                if current:
                    sequences.append("".join(current))
                    current = []
            else:
                current.append(line.strip())
    if current:
        sequences.append("".join(current))
    return headers, sequences


def test_build_reverse_map_resolves_both_naming_schemes():
    ids = PLASMID_A + BACTERIUM
    reverse = build_reverse_map(ids)
    for sequence_id in ids:
        check(reverse[nanosim_safe_id(sequence_id)] == sequence_id,
              "safe id for {} does not resolve".format(sequence_id))
    # legacy keys still resolve, deterministically, to the smallest member
    check(reverse[nanosim_legacy_key(BACTERIUM[0])] == BACTERIUM[0],
          "legacy key of an unambiguous sequence should resolve to it")
    # NanoSim's seq_dict keeps the LAST record with a given key, so that is the
    # sequence pre-fix reads were really drawn from.
    check(reverse["ASV35"] == PLASMID_A[-1],
          "a legacy key must resolve to the last member, like NanoSim's seq_dict")


def test_build_reverse_map_refuses_to_guess_across_genomes():
    sequence_to_genome = {}
    for sequence_id in PLASMID_A:
        sequence_to_genome[sequence_id] = "pASVa"
    for sequence_id in PLASMID_B:
        sequence_to_genome[sequence_id] = "pASVb"
    for sequence_id in BACTERIUM:
        sequence_to_genome[sequence_id] = "ASV1"

    # Building the map is fine; only *using* an ambiguous name is an error, so a
    # reference set containing collisions is harmless once the reads carry safe names.
    reverse = build_reverse_map(sequence_to_genome.keys(),
                                sequence_id_to_genome_id=sequence_to_genome)
    check(reverse[nanosim_safe_id(PLASMID_A[0])] == PLASMID_A[0],
          "safe ids must keep resolving even when legacy keys collide")
    try:
        reverse["ASV35"]
        check(False, "looking up a legacy name shared by two genomes should raise")
    except AmbiguousNanosimName as error:
        check("pASVa" in str(error) and "pASVb" in str(error),
              "the error should name the conflicting genomes")

    warnings = []
    reverse = build_reverse_map(sequence_to_genome.keys(),
                                sequence_id_to_genome_id=sequence_to_genome,
                                allow_ambiguous=True, warn=warnings.append)
    check(reverse["ASV35"] in PLASMID_A + PLASMID_B, "fallback should still resolve")
    reverse["ASV35"]
    check(len(warnings) == 1, "allow_ambiguous should warn once, not once per read")

    # Permutations of a single genome are not a problem: the genome is unambiguous.
    single = {sequence_id: "pASVa" for sequence_id in PLASMID_A}
    single_map = build_reverse_map(single.keys(), sequence_id_to_genome_id=single)
    check(single_map["ASV35"] == PLASMID_A[-1],
          "a key confined to one genome must resolve without raising")


# --------------------------------------------------------------------------
# End-to-end: gs_read_mapping over a synthetic sample
# --------------------------------------------------------------------------

GENOMES = {
    "pASVa": (PLASMID_A, "45202"),
    "pASVb": (PLASMID_B, "45202"),
    "ASV1": (BACTERIUM, "820"),
}


def build_sample(workdir, use_safe_names):
    """Write genome_locations, metadata and an anonymisation map for GENOMES.

    Read names imitate NanoSim's
    ``<ref>_<start>_aligned_<index>_<strand>_<head>_<aligned>_<tail>``; ``<ref>`` is
    either the legacy rewritten name or the collision-free one.
    """
    locations_path = os.path.join(workdir, "genome_locations.tsv")
    metadata_path = os.path.join(workdir, "metadata.tsv")
    idmap_path = os.path.join(workdir, "idmap.tsv")

    with open(locations_path, "w") as locations, open(metadata_path, "w") as metadata:
        metadata.write("genome_ID\tOTU\tNCBI_ID\tnovelty_category\n")
        for genome_id, (sequence_ids, taxid) in GENOMES.items():
            fasta_path = os.path.join(workdir, genome_id + ".fa")
            write_fasta(fasta_path, sequence_ids)
            locations.write("{}\t{}\n".format(genome_id, fasta_path))
            metadata.write("{}\t{}\t{}\tknown_strain\n".format(genome_id, taxid, taxid))

    expected = {}
    counter = 0
    with open(idmap_path, "w") as idmap:
        for genome_id, (sequence_ids, _) in GENOMES.items():
            for index, sequence_id in enumerate(sequence_ids):
                reference = (nanosim_safe_id(sequence_id) if use_safe_names
                             else nanosim_transform(sequence_id))
                read_id = "{}_{}_aligned_{}_F_0_100_0".format(reference, 100 + index, counter)
                anonymous_id = "S0R{}".format(counter)
                idmap.write("{}\t{}\n".format(read_id, anonymous_id))
                expected[anonymous_id] = genome_id
                counter += 1

    return locations_path, metadata_path, idmap_path, expected


def run_read_mapping(workdir, idmap_path, locations_path, metadata_path, **kwargs):
    output_path = os.path.join(workdir, "reads_mapping.tsv")
    with open(idmap_path) as idmap, open(output_path, "w") as output:
        GoldStandardFileFormat().gs_read_mapping(
            locations_path, metadata_path, idmap, output, workdir,
            nanosim_real_fastq=True, simulator="", metatranscriptomic=False, **kwargs)
    rows = {}
    with open(output_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            rows[fields[0]] = (fields[1], fields[2], fields[3])
    return rows


def test_safe_names_attribute_every_read_to_its_own_genome():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, idmap, expected = build_sample(workdir, use_safe_names=True)
        rows = run_read_mapping(workdir, idmap, locations, metadata)
        check(len(rows) == len(expected), "every read should appear in the mapping")
        wrong = [a for a, genome in expected.items() if rows[a][0] != genome]
        check(not wrong, "reads attributed to the wrong genome: {}".format(wrong[:5]))
        # the read_id column must name the exact source sequence, not a sibling
        sequence_ids = {s for ids, _ in GENOMES.values() for s in ids}
        bad = [a for a, row in rows.items() if row[2].rsplit("-", 1)[0] not in sequence_ids]
        check(not bad, "read_id does not name a real sequence: {}".format(bad[:3]))
    finally:
        shutil.rmtree(workdir)


def test_legacy_names_are_rejected_instead_of_silently_misattributed():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, idmap, _ = build_sample(workdir, use_safe_names=False)
        try:
            run_read_mapping(workdir, idmap, locations, metadata)
            check(False, "legacy colliding names should raise AmbiguousNanosimName")
        except AmbiguousNanosimName:
            pass
    finally:
        shutil.rmtree(workdir)


def test_legacy_opt_out_reproduces_the_old_behaviour():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, idmap, expected = build_sample(workdir, use_safe_names=False)
        rows = run_read_mapping(workdir, idmap, locations, metadata,
                                allow_ambiguous_nanosim_names=True)
        check(len(rows) == len(expected), "opt-out should still emit every read")
        plasmid_reads = {a for a, genome in expected.items() if genome.startswith("pASV")}
        attributed = {rows[a][0] for a in plasmid_reads}
        check(attributed == {"pASVa"} or attributed == {"pASVb"},
              "the old behaviour lumps both plasmids onto one genome, got {}".format(attributed))
        bacterium = [a for a, genome in expected.items() if genome == "ASV1"]
        check(all(rows[a][0] == "ASV1" for a in bacterium),
              "genomes without colliding names must stay correct even in opt-out mode")
    finally:
        shutil.rmtree(workdir)


def test_other_simulators_are_untouched():
    """art / wgsim / iss / art_modern never go through the nanosim name map."""
    workdir = tempfile.mkdtemp()
    try:
        locations_path = os.path.join(workdir, "genome_locations.tsv")
        metadata_path = os.path.join(workdir, "metadata.tsv")
        with open(locations_path, "w") as locations, open(metadata_path, "w") as metadata:
            metadata.write("genome_ID\tOTU\tNCBI_ID\tnovelty_category\n")
            for genome_id, (sequence_ids, taxid) in GENOMES.items():
                fasta_path = os.path.join(workdir, genome_id + ".fa")
                write_fasta(fasta_path, sequence_ids)
                locations.write("{}\t{}\n".format(genome_id, fasta_path))
                metadata.write("{}\t{}\t{}\tknown_strain\n".format(genome_id, taxid, taxid))

        cases = {
            "": lambda sequence_id, i: "{}-{}".format(sequence_id, i),          # art / nanosim fasta
            "wgsim": lambda sequence_id, i: "{}_1_2_0:0:0_0:0:0_{}".format(sequence_id, i),
            "iss": lambda sequence_id, i: "{}_{}_1".format(sequence_id, i),
            "art_modern": lambda sequence_id, i: "{}:{}".format(sequence_id, i),
        }
        for simulator, make_read_id in cases.items():
            idmap_path = os.path.join(workdir, "idmap_{}.tsv".format(simulator or "art"))
            expected = {}
            counter = 0
            with open(idmap_path, "w") as idmap:
                for genome_id, (sequence_ids, _) in GENOMES.items():
                    for sequence_id in sequence_ids:
                        anonymous_id = "S0R{}".format(counter)
                        idmap.write("{}\t{}\n".format(make_read_id(sequence_id, counter),
                                                      anonymous_id))
                        expected[anonymous_id] = genome_id
                        counter += 1

            output_path = os.path.join(workdir, "out_{}.tsv".format(simulator or "art"))
            with open(idmap_path) as idmap, open(output_path, "w") as output:
                GoldStandardFileFormat().gs_read_mapping(
                    locations_path, metadata_path, idmap, output, workdir,
                    nanosim_real_fastq=False, simulator=simulator, metatranscriptomic=False)
            rows = {}
            with open(output_path) as handle:
                for line in handle:
                    if not line.startswith("#"):
                        fields = line.rstrip("\n").split("\t")
                        rows[fields[0]] = fields[1]
            wrong = [a for a, genome in expected.items() if rows.get(a) != genome]
            check(not wrong,
                  "simulator {!r}: misattributed reads {}".format(simulator or "art", wrong[:5]))
    finally:
        shutil.rmtree(workdir)


def test_contamination_filtering_still_works():
    workdir = tempfile.mkdtemp()
    try:
        locations, metadata, idmap, expected = build_sample(workdir, use_safe_names=True)
        rows = run_read_mapping(workdir, idmap, locations, metadata,
                                contamination_asvs=["pASVa"])
        kept = {a for a, genome in expected.items() if genome != "pASVa"}
        check(set(rows) == kept, "contamination ASV reads should be dropped")
    finally:
        shutil.rmtree(workdir)


def test_scripts_still_import_and_run():
    for script in ("goldstandardfileformat.py", "sam_from_reads.py", "nanosim_names.py"):
        path = os.path.join(SCRIPTS, script)
        result = subprocess.run([sys.executable, path, "--help"],
                                capture_output=True, text=True)
        check(result.returncode == 0,
              "{} --help failed: {}".format(script, result.stderr.strip()[:200]))


if __name__ == "__main__":
    for case in [
        test_nanosim_would_collapse_the_original_names,
        test_safe_ids_survive_nanosims_rewriting,
        test_safe_ids_are_injective_and_deterministic,
        test_write_safe_reference_preserves_the_sequences,
        test_build_reverse_map_resolves_both_naming_schemes,
        test_build_reverse_map_refuses_to_guess_across_genomes,
        test_safe_names_attribute_every_read_to_its_own_genome,
        test_legacy_names_are_rejected_instead_of_silently_misattributed,
        test_legacy_opt_out_reproduces_the_old_behaviour,
        test_other_simulators_are_untouched,
        test_contamination_filtering_still_works,
        test_scripts_still_import_and_run,
    ]:
        test(case)

    print()
    if FAILURES:
        print("{} failure(s)".format(len(FAILURES)))
        for failure in FAILURES:
            print("  - " + failure)
        sys.exit(1)
    print("all tests passed")
