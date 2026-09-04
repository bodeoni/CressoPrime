from __future__ import annotations

from cress_primer.iupac import reverse_complement

# Default thresholds for the self-complementarity heuristics below. Not
# user-configurable in v1 -- not asked for by the plan, and these are already
# clearly-labeled approximations rather than a tunable thermodynamic model.
DEFAULT_MIN_STEM = 4
DEFAULT_MIN_LOOP = 3
DEFAULT_MIN_DIMER_RUN = 4


def calculate_gc_percent(sequence: str) -> float:
    if not sequence:
        return 0.0
    gc = sum(1 for base in sequence if base in "GC")
    return gc / len(sequence) * 100


def calculate_tm(sequence: str) -> float:
    """Approximate melting temperature in degrees C.

    Uses the GC%-based formula (Tm = 81.5 + 0.41*%GC - 675/length), a common
    simplified approximation -- NOT nearest-neighbor thermodynamics, and NOT
    salt/ion-concentration adjusted. Reasonable for the 18-22 nt range this
    pipeline targets by default; revisit if real-data validation shows it
    isn't accurate enough.
    """
    length = len(sequence)
    if length == 0:
        raise ValueError("cannot calculate Tm of an empty sequence")
    return 81.5 + 0.41 * calculate_gc_percent(sequence) - 675 / length


def has_hairpin_risk(
    sequence: str, min_stem: int = DEFAULT_MIN_STEM, min_loop: int = DEFAULT_MIN_LOOP
) -> bool:
    """Simple deterministic self-complementarity scan for possible hairpin
    formation: looks for two non-overlapping same-length windows (>= min_stem)
    separated by an unpaired loop (>= min_loop) where one window's sequence is
    the reverse complement of the other.

    Only checks exactly `min_stem`-length windows (not every longer stem too)
    -- a longer qualifying stem generally implies a min_stem-length one exists
    within it, and this keeps the scan O(n^2) instead of O(n^3). This is a
    heuristic screen, not a full nearest-neighbor DeltaG hairpin predictor.
    """
    n = len(sequence)
    for i in range(n - min_stem + 1):
        left = sequence[i : i + min_stem]
        for right_start in range(i + min_stem + min_loop, n - min_stem + 1):
            right = sequence[right_start : right_start + min_stem]
            if left == reverse_complement(right):
                return True
    return False


def has_homodimer_risk(sequence: str, min_complementary_run: int = DEFAULT_MIN_DIMER_RUN) -> bool:
    """Simple deterministic self-complementarity scan for primer-primer dimer
    risk: true if any k-mer (k = min_complementary_run) in the sequence also
    appears in its own reverse complement, i.e. two copies of this primer
    could hybridize to each other at that k-mer. A heuristic screen, not a
    full nearest-neighbor DeltaG dimer predictor.
    """
    if len(sequence) < min_complementary_run:
        return False
    rc = reverse_complement(sequence)
    seq_kmers = {sequence[i : i + min_complementary_run] for i in range(len(sequence) - min_complementary_run + 1)}
    rc_kmers = {rc[i : i + min_complementary_run] for i in range(len(rc) - min_complementary_run + 1)}
    return bool(seq_kmers & rc_kmers)


def has_heterodimer_risk(
    sequence_a: str, sequence_b: str, min_complementary_run: int = DEFAULT_MIN_DIMER_RUN
) -> bool:
    """Same heuristic as has_homodimer_risk, but between two different primers
    (e.g. a forward/reverse pair) rather than a primer and itself: true if any
    k-mer of sequence_a also appears in the reverse complement of sequence_b.
    """
    if len(sequence_a) < min_complementary_run or len(sequence_b) < min_complementary_run:
        return False
    rc_b = reverse_complement(sequence_b)
    a_kmers = {sequence_a[i : i + min_complementary_run] for i in range(len(sequence_a) - min_complementary_run + 1)}
    rc_b_kmers = {rc_b[i : i + min_complementary_run] for i in range(len(rc_b) - min_complementary_run + 1)}
    return bool(a_kmers & rc_b_kmers)
