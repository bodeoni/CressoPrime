import pytest

from cress_primer.models.coordinates import CircularInterval, LinearInterval
from cress_primer.models.sequence import (
    Representation,
    SequenceCollection,
    SequenceRecord,
    Topology,
)


def make_record(id="seq1", sequence="ACGTACGTAC"):
    return SequenceRecord(
        id=id,
        description="test sequence",
        sequence=sequence,
        topology=Topology.CIRCULAR,
        representation=Representation.GENOME,
    )


def test_sequence_record_defaults_original_coordinates_to_full_span():
    record = make_record(sequence="ACGTACGTAC")
    assert record.original_fasta_coordinates == LinearInterval(0, 10)
    assert record.length == 10


def test_sequence_record_accepts_explicit_original_coordinates():
    record = SequenceRecord(
        id="cds1",
        description="a CDS from a circular genome",
        sequence="ATGACG",
        topology=Topology.LINEAR,
        representation=Representation.CDS,
        original_fasta_coordinates=CircularInterval(start=1900, end=6, sequence_length=2000),
    )
    assert record.original_fasta_coordinates.wraps()


def test_sequence_record_rejects_empty_sequence():
    with pytest.raises(ValueError):
        SequenceRecord(
            id="seq1",
            description="",
            sequence="",
            topology=Topology.LINEAR,
            representation=Representation.FRAGMENT,
        )


def test_sequence_record_rejects_empty_id():
    with pytest.raises(ValueError):
        SequenceRecord(
            id="",
            description="",
            sequence="ACGT",
            topology=Topology.LINEAR,
            representation=Representation.FRAGMENT,
        )


def test_sequence_collection_lookup_by_id():
    collection = SequenceCollection((make_record("a"), make_record("b")))
    assert len(collection) == 2
    assert collection.by_id("b").id == "b"
    assert collection.ids() == ("a", "b")


def test_sequence_collection_missing_id_raises():
    collection = SequenceCollection((make_record("a"),))
    with pytest.raises(KeyError):
        collection.by_id("missing")


def test_sequence_collection_rejects_duplicate_ids():
    with pytest.raises(ValueError):
        SequenceCollection((make_record("a"), make_record("a")))
