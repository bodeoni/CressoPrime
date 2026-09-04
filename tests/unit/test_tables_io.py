import csv

from cress_primer.io.tables import write_csv


def test_write_csv_round_trips(tmp_path):
    path = tmp_path / "out.csv"
    rows = [{"a": 1, "b": "x"}, {"a": 2, "b": "y"}]
    write_csv(rows, path)

    with path.open() as f:
        read_rows = list(csv.DictReader(f))
    assert read_rows == [{"a": "1", "b": "x"}, {"a": "2", "b": "y"}]


def test_write_csv_handles_empty_rows(tmp_path):
    path = tmp_path / "out.csv"
    write_csv([], path, fieldnames=["a", "b"])
    assert path.read_text().strip() == "a,b"
