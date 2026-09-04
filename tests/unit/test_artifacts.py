import hashlib

from cress_primer.artifacts import _HASH_CHUNK_SIZE, hash_file


def test_hash_file_matches_direct_sha256(tmp_path):
    path = tmp_path / "small.txt"
    path.write_bytes(b"hello world")

    assert hash_file(path) == hashlib.sha256(b"hello world").hexdigest()


def test_hash_file_correct_across_chunk_boundary(tmp_path):
    # Exercise the chunked-read loop across more than one _HASH_CHUNK_SIZE
    # read, including a partial final chunk -- a naive off-by-one in the
    # chunking loop would still pass on any file smaller than one chunk.
    data = b"x" * (_HASH_CHUNK_SIZE * 2 + 123)
    path = tmp_path / "large.bin"
    path.write_bytes(data)

    assert hash_file(path) == hashlib.sha256(data).hexdigest()


def test_hash_file_empty_file(tmp_path):
    path = tmp_path / "empty.txt"
    path.write_bytes(b"")

    assert hash_file(path) == hashlib.sha256(b"").hexdigest()
