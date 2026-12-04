#!/usr/bin/env python
"""Tests for sequence names that contain a hyphen in gs_contig_mapping.

Run with::

    python tests/test_sequence_name_hyphen.py

Only the standard library is needed; there is no pytest dependency.

The regression these tests pin down: get_dict_sequence_name_to_positions reads
the files written by read_start_positions_from_dir_of_bam, whose first column
is the BAM's RNAME -- the reference SEQUENCE name, with no read index attached.
It used to keep only ``key.split("-")[0]``, which corrupts every sequence name
containing a hyphen (``ABC-12-34.contig5`` became ``ABC``), so gs_contig_mapping
raised KeyError for those contigs.  Names without a hyphen were never affected.
"""
from __future__ import annotations

import os
import sys
import tempfile

SCRIPTS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "pipelines", "shared", "scripts")
sys.path.insert(0, SCRIPTS)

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


def positions(rows, **kwargs):
    """Write `rows` (name, start) as a positions file and parse it back."""
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "positions.tsv")
        with open(path, "w") as handle:
            for name, start in rows:
                handle.write("{}\t{}\n".format(name, start))
        return GoldStandardFileFormat(verbose=False).get_dict_sequence_name_to_positions([path], **kwargs)


def test_hyphenated_sequence_names_are_kept_whole():
    got = positions([("ABC-12-34.contig5", 100), ("ABC-12-34.contig5", 40), ("XYZ-9.scaffold2", 7)])
    check(set(got) == {"ABC-12-34.contig5", "XYZ-9.scaffold2"},
          "hyphenated names must survive intact, got {}".format(sorted(got)))
    check(sorted(got.get("ABC-12-34.contig5", [])) == [40, 100],
          "both start positions of ABC-12-34.contig5 must be kept, got {}".format(got.get("ABC-12-34.contig5")))


def test_names_without_a_hyphen_are_unchanged():
    got = positions([("NZ_CP012345.1", 5), ("contig_7", 9)])
    check(set(got) == {"NZ_CP012345.1", "contig_7"}, "plain names unchanged, got {}".format(sorted(got)))


def test_distinct_names_sharing_a_prefix_stay_distinct():
    # Under the old split("-")[0] all three collapsed onto "ABC".
    got = positions([("ABC-1.contig1", 1), ("ABC-2.contig1", 2), ("ABC", 3)])
    check(set(got) == {"ABC-1.contig1", "ABC-2.contig1", "ABC"},
          "names sharing a prefix must not merge, got {}".format(sorted(got)))


def test_other_branches_are_untouched():
    got = positions([("gene-1-2", 1)], metatranscriptomic=True)
    check(set(got) == {"gene-1"}, "metatranscriptomic still strips the last '-' field, got {}".format(sorted(got)))
    got = positions([("CP001958.1_986000_986310_0:0:0_0:0:0_1167/1", 1)], simulator="wgsim")
    check(set(got) == {"CP001958.1"}, "wgsim parsing unchanged, got {}".format(sorted(got)))
    got = positions([("ABC-12.contig5:read7", 1)], simulator="art_modern")
    check(set(got) == {"ABC-12.contig5"}, "art_modern parsing unchanged, got {}".format(sorted(got)))


if __name__ == "__main__":
    for case in [
        test_hyphenated_sequence_names_are_kept_whole,
        test_names_without_a_hyphen_are_unchanged,
        test_distinct_names_sharing_a_prefix_stay_distinct,
        test_other_branches_are_untouched,
    ]:
        test(case)

    print()
    if FAILURES:
        print("{} failure(s)".format(len(FAILURES)))
        for failure in FAILURES:
            print("  - " + failure)
        sys.exit(1)
    print("all tests passed")
