#!/usr/bin/env python
"""Collision-free reference names for NanoSim runs.

NanoSim rewrites every reference name before it uses it (simulator.py, genome
mode)::

    info = re.split(r'[_\\s]\\s*', seqN)
    chr_name = "-".join(info)
    seq_dict[chr_name.split(".")[0]] = seqS

so ``NZ_JAZHMI010000005.1`` becomes ``NZ-JAZHMI010000005`` and everything from
the first ``.`` onwards is dropped.  The transformation is **not injective**, and
it is applied to a plain dict assignment, which causes two distinct problems for
any two sequences that share a prefix up to the first ``.``:

1. Inside NanoSim, the second sequence *overwrites* the first in ``seq_dict``,
   so reads are only ever drawn from the last one.  The number of reads is
   unaffected (``calculate_read_number_from_coverage`` sums the raw FASTA), so
   the abundance is right but the reads all come from one sequence.
2. Inside CAMISIM, the inverse map used to get from a read name back to a
   sequence (and hence to a genome) has one slot per key, so reads of one genome
   are attributed to another.  This corrupts the read-level gold standard.

Circularly permuted plasmids hit this hard: ``ASV35.5__plasmid0__…`` and
``ASV35.9__plasmid0__…`` both reduce to ``ASV35``.

The fix is to hand NanoSim reference names on which its transformation is the
identity — ``NS`` followed by hex digits contains no ``.``, no ``_`` and no
whitespace — and to derive them deterministically from the original sequence id,
so every consumer can rebuild the inverse map from the reference FASTA it
already reads.  No side-car files have to be threaded through the pipeline.

Sequences whose ids do not collide keep their reads bit-identical: NanoSim
iterates ``seq_len`` in insertion order, and this module preserves record order
and lengths, so ``genome_len`` and the RNG draw sequence are unchanged.
"""
from __future__ import annotations

import hashlib
import os
import re

SAFE_PREFIX = "NS"
SAFE_DIGEST_BYTES = 8  # 16 hex characters

_SAFE_RE = re.compile(r"^%s[0-9a-f]{%d}$" % (SAFE_PREFIX, SAFE_DIGEST_BYTES * 2))


def nanosim_safe_id(sequence_id):
    """Deterministic reference name that survives NanoSim's rewriting unchanged.

    Contains only ``NS`` and hex digits, so NanoSim's ``re.split`` /
    ``"-".join`` / ``split(".")[0]`` chain returns it verbatim.
    """
    digest = hashlib.blake2b(
        str(sequence_id).encode("utf-8"), digest_size=SAFE_DIGEST_BYTES
    ).hexdigest()
    return SAFE_PREFIX + digest


def is_nanosim_safe_id(name):
    return bool(_SAFE_RE.match(str(name)))


def nanosim_legacy_key(sequence_id):
    """The lossy name NanoSim derives from an unmodified reference id.

    Kept so that data simulated before this fix can still be processed.
    """
    return str(sequence_id).split(".", 1)[0].replace("_", "-")


def write_safe_reference(source_fasta, safe_fasta, map_file=None):
    """Copy ``source_fasta`` to ``safe_fasta`` with collision-free sequence names.

    Record order, sequence lines and lengths are preserved verbatim; only the
    header is replaced.  Returns the ``{safe_id: original_id}`` mapping and, when
    ``map_file`` is given, also writes it as TSV for debugging.

    Raises ValueError if two sequence ids hash to the same safe id (practically
    impossible, but a hard failure is preferable to a silent collision) or if the
    source has duplicate sequence ids.
    """
    if os.path.abspath(source_fasta) == os.path.abspath(safe_fasta):
        raise ValueError("refusing to overwrite the reference in place: " + source_fasta)

    safe_to_original = {}
    seen_original = set()

    with open(source_fasta, "rt") as fin, open(safe_fasta, "wt") as fout:
        for line in fin:
            if not line.startswith(">"):
                fout.write(line)
                continue
            original_id = line[1:].split(None, 1)[0].strip()
            if not original_id:
                raise ValueError("empty sequence id in {}".format(source_fasta))
            if original_id in seen_original:
                raise ValueError(
                    "duplicate sequence id '{}' in {}".format(original_id, source_fasta)
                )
            seen_original.add(original_id)

            safe_id = nanosim_safe_id(original_id)
            clash = safe_to_original.get(safe_id)
            if clash is not None and clash != original_id:
                raise ValueError(
                    "hash collision between sequence ids '{}' and '{}' in {}".format(
                        clash, original_id, source_fasta
                    )
                )
            safe_to_original[safe_id] = original_id
            fout.write(">" + safe_id + "\n")

    if map_file:
        with open(map_file, "wt") as fout:
            fout.write("#nanosim_name\toriginal_sequence_id\n")
            for safe_id, original_id in safe_to_original.items():
                fout.write("{}\t{}\n".format(safe_id, original_id))

    return safe_to_original


class AmbiguousNanosimName(ValueError):
    """A legacy NanoSim read name maps to sequences of more than one genome."""


def _ambiguity_message(name, genomes):
    listed = ", ".join(genomes[:6]) + (" ..." if len(genomes) > 6 else "")
    return (
        "NanoSim reference name '{}' is shared by more than one genome ({}), so its reads "
        "cannot be attributed to a genome. They were simulated before the collision-free "
        "naming fix; re-run the NanoSim simulation, or pass "
        "-allow_ambiguous_nanosim_names to keep the previous behaviour of attributing all "
        "of them to a single genome."
    ).format(name, listed)


class NanosimNameMap(dict):
    """``{nanosim read-name prefix: full sequence id}`` that refuses to guess.

    Safe ids are always unambiguous.  Legacy keys may be shared by several
    sequences; when such a key spans more than one genome, looking it up raises
    ``AmbiguousNanosimName`` rather than silently returning one of them.  The
    check happens on lookup, not on construction, so a reference set that
    contains colliding ids is harmless as long as no read actually resolves
    through the colliding key -- which is exactly the case once the simulation
    uses safe names.
    """

    def __init__(self, mapping, ambiguous=None, allow_ambiguous=False, warn=None):
        super(NanosimNameMap, self).__init__(mapping)
        self.ambiguous = dict(ambiguous or {})
        self.allow_ambiguous = allow_ambiguous
        self._warn = warn
        self._warned = set()

    def __getitem__(self, key):
        genomes = self.ambiguous.get(key)
        if genomes is not None:
            if not self.allow_ambiguous:
                raise AmbiguousNanosimName(_ambiguity_message(key, genomes))
            if key not in self._warned:
                self._warned.add(key)
                if self._warn is not None:
                    self._warn("WARNING: " + _ambiguity_message(key, genomes))
        return super(NanosimNameMap, self).__getitem__(key)


def build_reverse_map(sequence_ids, sequence_id_to_genome_id=None, allow_ambiguous=False,
                      warn=None):
    """Map NanoSim read-name prefixes back to full sequence ids.

    ``sequence_ids`` is any iterable of the *original* sequence ids.  The result
    holds one entry per safe id (always unambiguous) plus one entry per legacy
    key, so reads simulated before and after this fix both resolve.

    A legacy key shared by several sequences of the *same* genome resolves to the
    last of them in input order, because that is the one NanoSim itself kept:
    ``seq_dict[chr_name.split(".")[0]] = seqS`` overwrites, so the reads really
    were drawn from the last record of the reference FASTA.  Passing the sequence
    ids in FASTA order therefore gives the right answer for data simulated before
    this fix.

    When ``sequence_id_to_genome_id`` is given, keys that span more than one
    genome are flagged and looking one up raises (see ``NanosimNameMap``).
    """
    safe_entries = {}
    legacy_groups = {}

    for sequence_id in sequence_ids:
        safe_id = nanosim_safe_id(sequence_id)
        clash = safe_entries.get(safe_id)
        if clash is not None and clash != sequence_id:
            raise ValueError(
                "hash collision between sequence ids '{}' and '{}'".format(clash, sequence_id)
            )
        safe_entries[safe_id] = sequence_id
        legacy_groups.setdefault(nanosim_legacy_key(sequence_id), []).append(sequence_id)

    # Legacy first, safe ids on top, so a safe id can never be shadowed by a
    # sequence that happens to be named like one.
    reverse = {key: members[-1] for key, members in legacy_groups.items()}
    reverse.update(safe_entries)

    ambiguous = {}
    if sequence_id_to_genome_id is not None:
        for legacy_key, members in legacy_groups.items():
            if len(members) == 1 or legacy_key in safe_entries:
                continue
            genomes = sorted({sequence_id_to_genome_id[member] for member in members
                              if member in sequence_id_to_genome_id})
            if len(genomes) > 1:
                ambiguous[legacy_key] = genomes

    return NanosimNameMap(reverse, ambiguous=ambiguous, allow_ambiguous=allow_ambiguous,
                          warn=warn)


def _main():
    import argparse

    parser = argparse.ArgumentParser(
        description="Rewrite a reference FASTA with collision-free NanoSim names."
    )
    parser.add_argument("source_fasta")
    parser.add_argument("safe_fasta")
    parser.add_argument("-map", dest="map_file", default=None,
                        help="also write the safe_id <tab> original_id table here")
    args = parser.parse_args()
    write_safe_reference(args.source_fasta, args.safe_fasta, args.map_file)


if __name__ == "__main__":
    _main()
