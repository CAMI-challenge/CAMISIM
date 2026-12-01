#!/usr/bin/env python
"""Tests for the genome id on strain rows of a taxonomic profile.

Run with::

    python tests/test_profile_strain_genome_ids.py

Standard library only.  Runs on a miniature NCBI taxdump.

The regression these tests pin down: every genome gets one strain row, and its
_CAMI_genomeID / _CAMI_OTU columns name the genome.  build_ncbi_taxonomy
synthesises a strain id "<taxid>.<n>" for a genome whose NCBI taxid is a species,
and recorded which genome it belongs to; but for a genome whose NCBI taxid is
already a strain-rank taxon it used that taxid as the strain id WITHOUT recording
the genome, and stream_tp_rows looked genomes up only for ids containing a '.'.
Such genomes were printed with empty _CAMI_genomeID and _CAMI_OTU.  Two genomes
sharing one strain-rank taxid would also have been merged into a single row.
"""
from __future__ import annotations

import io
import os
import shutil
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "pipelines", "metagenomic", "scripts"))

import build_ncbi_taxonomy as taxonomy  # noqa: E402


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


# species 1590 has no strain node in the genomes below; 1590777 and 1590888 are
# strain-rank taxa of it.  10239 makes build_ncbi_taxonomy use the modern tracks.
NODES = [
    ("1", "1", "no rank"), ("10239", "1", "acellular root"), ("131567", "1", "cellular root"),
    ("2", "131567", "domain"), ("1783272", "2", "kingdom"), ("1239", "1783272", "phylum"),
    ("91061", "1239", "class"), ("186826", "91061", "order"), ("33958", "186826", "family"),
    ("2767842", "33958", "genus"), ("1590", "2767842", "species"),
    ("1590777", "1590", "strain"), ("1590888", "1590", "strain"),
]
NAMES = {"1": "root", "10239": "Viruses", "131567": "cellular organisms", "2": "Bacteria",
         "1783272": "Bacillati", "1239": "Bacillota", "91061": "Bacilli",
         "186826": "Lactobacillales", "33958": "Lactobacillaceae", "2767842": "Lactiplantibacillus",
         "1590": "Lactiplantibacillus plantarum", "1590777": "Lactiplantibacillus plantarum A",
         "1590888": "Lactiplantibacillus plantarum B"}

# genome -> (OTU, NCBI_ID, abundance).  S1 and S2 share the strain-rank taxid 1590777.
GENOMES = {
    "SP1": ("OTU_a", "1590", 0.10),
    "S1": ("OTU_b", "1590777", 0.40),
    "SP2": ("OTU_a", "1590", 0.20),
    "S2": ("OTU_c", "1590777", 0.25),
    "S3": ("OTU_d", "1590888", 0.05),
}


class Fixture:
    def __enter__(self):
        self.dir = tempfile.mkdtemp()
        dmp = lambda name: os.path.join(self.dir, name)  # noqa: E731
        with open(dmp("nodes.dmp"), "w") as out:
            for taxid, parent, rank in NODES:
                out.write("{}\t|\t{}\t|\t{}\t|\n".format(taxid, parent, rank))
        with open(dmp("names.dmp"), "w") as out:
            for taxid, name in NAMES.items():
                out.write("{}\t|\t{}\t|\t\t|\tscientific name\t|\n".format(taxid, name))
        open(dmp("merged.dmp"), "w").close()
        self.metadata = dmp("metadata.tsv")
        with open(self.metadata, "w") as out:
            out.write("genome_ID\tOTU\tNCBI_ID\tnovelty_category\n")
            for genome_id, (otu, taxid, _) in GENOMES.items():
                out.write("{}\t{}\t{}\tknown_strain\n".format(genome_id, otu, taxid))
        taxonomy.load_taxonomy(dmp("names.dmp"), dmp("merged.dmp"), dmp("nodes.dmp"))
        return self

    def __exit__(self, *exc):
        shutil.rmtree(self.dir)

    def design_profile(self, abundances):
        stream = io.StringIO()
        taxonomy.write_taxonomic_profile(iter(abundances.items()), stream, 0, self.metadata)
        return rows(stream.getvalue())

    def reads_profile(self, percent):
        stream = io.StringIO()
        taxonomy.stream_taxonomic_profile(stream, percent, 0, self.metadata, include_zero_abundance=False)
        return rows(stream.getvalue())


def rows(text):
    """rank -> {taxid: (percentage, genome id, otu)}"""
    out = {}
    for line in text.splitlines():
        if line.startswith("@") or not line:
            continue
        f = line.split("\t")
        out.setdefault(f[1], {})[f[0]] = (float(f[4]), f[5], f[6])
    return out


def abundances():
    return {g: a for g, (_, _, a) in GENOMES.items()}


def test_a_strain_rank_genome_is_named():
    with Fixture() as fx:
        strain = fx.design_profile(abundances())["strain"]
        check(strain.get("1590888", (0, "", ""))[1:] == ("S3", "OTU_d"),
              "the row of strain-rank taxid 1590888 should name S3 / OTU_d, got {}".format(strain.get("1590888")))
        check(abs(strain.get("1590888", (0,))[0] - 5.0) < 1e-6, "S3 should be 5%")


def test_genomes_sharing_a_strain_taxid_keep_separate_rows():
    with Fixture() as fx:
        profile = fx.design_profile(abundances())
        strain = profile["strain"]
        named = {gid: (taxid, pct) for taxid, (pct, gid, _) in strain.items()}
        check(named.get("S1") == ("1590777", 40.0), "S1 keeps its strain taxid 1590777, got {}".format(named.get("S1")))
        check(named.get("S2", ("",))[0] == "1590777.1" and abs(named["S2"][1] - 25.0) < 1e-6,
              "S2 gets its own row 1590777.1 at 25%, got {}".format(named.get("S2")))
        check(len(strain) == len(GENOMES), "one strain row per genome, got {}".format(sorted(strain)))
        check(all(gid for _, gid, _ in strain.values()), "every strain row names a genome")
        check(abs(sum(p for p, _, _ in strain.values()) - 100.0) < 1e-6, "the strain rank sums to 100")
        check(abs(profile["species"]["1590"][0] - 100.0) < 1e-6, "the species row still sums every genome")


def test_synthesised_strain_ids_are_unchanged():
    with Fixture() as fx:
        strain = fx.design_profile(abundances())["strain"]
        check(strain.get("1590.1", (0, ""))[1] == "SP1" and strain.get("1590.2", (0, ""))[1] == "SP2",
              "species-taxid genomes keep 1590.1 / 1590.2, got {}".format(
                  {t: v[1] for t, v in strain.items() if t.startswith("1590.")}))


def test_read_based_profile_uses_the_same_strain_ids():
    with Fixture() as fx:
        design = {gid: taxid for taxid, (_, gid, _) in fx.design_profile(abundances())["strain"].items()}
        # Only S2 and S3 observed: S2 must still be 1590777.1, because ids are
        # assigned over every genome before the unobserved ones are dropped.
        reads = fx.reads_profile({"SP1": 0.0, "S1": 0.0, "SP2": 0.0, "S2": 0.8, "S3": 0.2})["strain"]
        got = {gid: taxid for taxid, (_, gid, _) in reads.items()}
        check(got == {"S2": design["S2"], "S3": design["S3"]},
              "read-based strain ids should match the design profile's, got {}".format(got))


if __name__ == "__main__":
    for case in [
        test_a_strain_rank_genome_is_named,
        test_genomes_sharing_a_strain_taxid_keep_separate_rows,
        test_synthesised_strain_ids_are_unchanged,
        test_read_based_profile_uses_the_same_strain_ids,
    ]:
        test(case)

    print()
    if FAILURES:
        print("{} failure(s)".format(len(FAILURES)))
        for failure in FAILURES:
            print("  - " + failure)
        sys.exit(1)
    print("all tests passed")
