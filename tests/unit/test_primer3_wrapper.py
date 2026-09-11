import random
import shutil

import pytest

from cress_primer.primer3.wrapper import Primer3NotFoundError, find_primer3, primer3_version, run_primer3

primer3_available = shutil.which("primer3_core") is not None
requires_primer3 = pytest.mark.skipif(not primer3_available, reason="primer3_core is not installed")


def test_find_primer3_raises_clear_error_for_nonexistent_executable():
    with pytest.raises(Primer3NotFoundError):
        find_primer3("definitely-not-a-real-primer3-binary-xyz")


def test_run_primer3_raises_clear_error_for_nonexistent_executable():
    with pytest.raises(Primer3NotFoundError):
        run_primer3({}, {}, executable="definitely-not-a-real-primer3-binary-xyz")


@requires_primer3
def test_primer3_version_returns_nonempty_string():
    version = primer3_version()
    assert version
    assert version != "unknown"


@requires_primer3
def test_run_primer3_designs_a_pair_on_a_random_template():
    random.seed(1)
    template = "".join(random.choice("ACGT") for _ in range(400))
    seq_args = {"SEQUENCE_ID": "test", "SEQUENCE_TEMPLATE": template}
    global_args = {
        "PRIMER_OPT_SIZE": 20,
        "PRIMER_MIN_SIZE": 18,
        "PRIMER_MAX_SIZE": 22,
        "PRIMER_OPT_TM": 60.0,
        "PRIMER_MIN_TM": 55.0,
        "PRIMER_MAX_TM": 65.0,
        "PRIMER_MIN_GC": 40.0,
        "PRIMER_MAX_GC": 60.0,
        "PRIMER_PRODUCT_SIZE_RANGE": "100-300",
        "PRIMER_NUM_RETURN": 3,
    }

    result = run_primer3(seq_args, global_args)

    assert result.exit_code == 0
    assert result.version
    assert int(result.fields["PRIMER_PAIR_NUM_RETURNED"]) > 0
    assert "PRIMER_LEFT_0_SEQUENCE" in result.fields
    assert "PRIMER_RIGHT_0_SEQUENCE" in result.fields
    assert float(result.fields["PRIMER_LEFT_0_TM"]) > 0


@requires_primer3
def test_run_primer3_respects_region_list_constraint():
    random.seed(2)
    template = "".join(random.choice("ACGT") for _ in range(400))
    seq_args = {
        "SEQUENCE_ID": "test",
        "SEQUENCE_TEMPLATE": template,
        "SEQUENCE_PRIMER_PAIR_OK_REGION_LIST": "20,40,250,40",
    }
    global_args = {
        "PRIMER_OPT_SIZE": 20,
        "PRIMER_MIN_SIZE": 18,
        "PRIMER_MAX_SIZE": 22,
        "PRIMER_OPT_TM": 60.0,
        "PRIMER_MIN_TM": 55.0,
        "PRIMER_MAX_TM": 65.0,
        "PRIMER_MIN_GC": 40.0,
        "PRIMER_MAX_GC": 60.0,
        "PRIMER_PRODUCT_SIZE_RANGE": "100-300",
        "PRIMER_NUM_RETURN": 3,
    }

    result = run_primer3(seq_args, global_args)

    left_start, left_len = (int(x) for x in result.fields["PRIMER_LEFT_0"].split(","))
    assert 20 <= left_start
    assert left_start + left_len <= 60


@requires_primer3
def test_run_primer3_reports_primer_error_field_on_bad_config():
    seq_args = {"SEQUENCE_ID": "test", "SEQUENCE_TEMPLATE": "ACGT" * 30}
    global_args = {"PRIMER_MIN_SIZE": 99}  # opt/default size (18) < min size -> primer3 error

    result = run_primer3(seq_args, global_args)

    assert result.exit_code != 0
    assert "PRIMER_ERROR" in result.fields
