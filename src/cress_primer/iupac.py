from __future__ import annotations

import itertools

# Standard IUPAC nucleotide ambiguity codes -> the set of concrete bases each
# represents. U is kept distinct from T (RNA-derived input isn't normalized
# elsewhere in the pipeline, so a literal 'U' should only match 'U').
IUPAC_DNA_EXPANSIONS: dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "U",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

IUPAC_NUCLEOTIDE_CHARS = frozenset(IUPAC_DNA_EXPANSIONS)

# Reverse of IUPAC_DNA_EXPANSIONS: the exact set of concrete bases present at a
# position maps to exactly one IUPAC code (the expansion table is a bijection
# over all 15 non-empty subsets of {A,C,G,T}, plus U on its own). Single source
# of truth -- used by both Stage 05's consensus building and Stage 10's
# suggested-degenerate-primer feature; don't rebuild this table elsewhere.
BASES_TO_IUPAC_CODE: dict[frozenset[str], str] = {
    frozenset(expansion): code for code, expansion in IUPAC_DNA_EXPANSIONS.items()
}


def iupac_code_for_bases(bases_present: frozenset[str]) -> str:
    if not bases_present:
        return "N"
    return BASES_TO_IUPAC_CODE.get(bases_present, "N")


def is_degenerate_base(base: str) -> bool:
    return len(IUPAC_DNA_EXPANSIONS[base]) > 1


def count_degenerate_positions(sequence: str) -> int:
    """Count of ambiguous (non-single-base) IUPAC positions -- a different
    metric from calculate_degeneracy()'s combinatorial variant count. One `N`
    counts as 1 degenerate position here (degeneracy 4); two 2-fold-ambiguous
    positions (e.g. two `R`s) count as 2 here (degeneracy 4 there too) -- the
    two metrics agree in effect but not in general.
    """
    return sum(1 for base in sequence if is_degenerate_base(base))

# Base-pairing complement for every IUPAC code, including ambiguity codes (built
# now, not just A/C/G/T, so this doesn't become a landmine when degenerate
# primers are introduced). U complements to A, same as T; nothing in this
# pipeline ever needs to produce U as a complement.
IUPAC_COMPLEMENT: dict[str, str] = {
    "A": "T",
    "T": "A",
    "C": "G",
    "G": "C",
    "U": "A",
    "R": "Y",
    "Y": "R",
    "S": "S",
    "W": "W",
    "K": "M",
    "M": "K",
    "B": "V",
    "V": "B",
    "D": "H",
    "H": "D",
    "N": "N",
}


def reverse_complement(sequence: str) -> str:
    return "".join(IUPAC_COMPLEMENT[base] for base in reversed(sequence))


def calculate_degeneracy(sequence: str) -> int:
    """Number of concrete-base variants an IUPAC-degenerate sequence represents.

    Cheap (just multiplies expansion-set sizes) — always safe to call before
    deciding whether expand_degenerate_sequence() is worth calling at all.
    """
    degeneracy = 1
    for base in sequence:
        degeneracy *= len(IUPAC_DNA_EXPANSIONS[base])
    return degeneracy


def expand_degenerate_sequence(sequence: str) -> tuple[str, ...]:
    """All concrete variants of an IUPAC-degenerate sequence.

    Caller is responsible for keeping calculate_degeneracy(sequence) bounded
    (e.g. below a configured max_degeneracy) before calling this — it does not
    itself guard against combinatorial blowup for a highly degenerate input.
    """
    choices = [IUPAC_DNA_EXPANSIONS[base] for base in sequence]
    return tuple("".join(combo) for combo in itertools.product(*choices))
