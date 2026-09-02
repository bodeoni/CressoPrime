from cress_primer.rotation.repeat_trim import RepeatTrimStrategy


def test_exact_repeat_is_trimmed_correctly():
    n = 15
    repeat = "ACGTACGTACGTACG"
    assert len(repeat) == n
    core = "G" * 50
    sequence = repeat + core + repeat

    strategy = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.9)
    outcome = strategy.resolve("seq1", sequence)

    assert outcome.retained
    assert outcome.offset == 0
    assert outcome.rotated_sequence == sequence[:-n]
    assert len(outcome.rotated_sequence) == len(sequence) - n
    assert outcome.evidence["overlap_identity"] == 1.0


def test_mismatched_overlap_is_excluded_not_trimmed():
    n = 15
    sequence = "A" * n + "G" * 50 + "T" * n

    strategy = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.9)
    outcome = strategy.resolve("seq1", sequence)

    assert not outcome.retained
    assert outcome.exclusion_reason == "repeat_overlap_mismatch"
    assert outcome.rotated_sequence is None
    assert outcome.offset is None


def test_partial_overlap_identity_computed_correctly():
    n = 10
    repeat = "ACGTACGTAC"
    # tail differs from head at exactly 2 of 10 positions -> 80% identity
    tail = "ACGTACGTTT"
    sequence = repeat + "G" * 40 + tail

    strategy = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.9)
    outcome = strategy.resolve("seq1", sequence)

    assert not outcome.retained
    assert outcome.evidence["overlap_identity"] == 0.8


def test_identity_exactly_at_threshold_is_retained():
    n = 10
    repeat = "ACGTACGTAC"
    tail = "ACGTACGTTT"  # 80% identity
    sequence = repeat + "G" * 40 + tail

    strategy = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.8)
    outcome = strategy.resolve("seq1", sequence)

    assert outcome.retained


def test_repeat_length_too_long_for_sequence_is_excluded_not_corrupted():
    n = 60  # head and tail windows would overlap on a 100-base sequence
    sequence = "ACGT" * 25  # length 100

    strategy = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.9)
    outcome = strategy.resolve("seq1", sequence)

    assert not outcome.retained
    assert outcome.exclusion_reason == "repeat_overlap_mismatch"


def test_custom_min_overlap_identity_is_respected():
    n = 10
    repeat = "ACGTACGTAC"
    tail = "ACGTACGTTT"  # 80% identity
    sequence = repeat + "G" * 40 + tail

    lenient = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.5)
    assert lenient.resolve("seq1", sequence).retained

    strict = RepeatTrimStrategy(repeat_length=n, min_overlap_identity=0.95)
    assert not strict.resolve("seq1", sequence).retained
