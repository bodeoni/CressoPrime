from __future__ import annotations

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
