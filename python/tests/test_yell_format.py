"""The python side must write exactly the file meerkat2 writes.

The format is defined once, in OutputData::save_data_as_is, and export_maps normally shells out
to the C++ tool so there is nothing to get wrong. But a python fallback exists for when the
tool is not built, and a fallback that quietly differs is worse than none: the first version of
it matched in every respect except that h5py tags strings UTF-8 where the C++ tags them ASCII,
which is invisible until a viewer refuses the file.

These tests hold the two writers against each other. They skip when the C++ tool is absent,
since there is then nothing to compare against.
"""

import os
import subprocess

import h5py
import numpy as np
import pytest

import export_maps


class FakeTable:
    lower_limits = np.array([-2.0, -2.0, -2.0])
    step_sizes = np.array([0.1, 0.1, 0.1])
    unit_cell = np.array([5.4, 5.4, 5.4, 90.0, 90.0, 90.0])


def type_signature(filename, dataset):
    """Everything about a dataset's type that a strict reader might look at."""
    with h5py.File(filename, "r") as f:
        d = f[dataset]
        t = d.id.get_type()
        sig = {
            "shape": d.shape,
            "dtype": d.dtype.str,
            "class": t.get_class(),
            "size": t.get_size(),
        }
        if isinstance(t, h5py.h5t.TypeStringID):
            sig["cset"] = t.get_cset()          # 0 = ASCII, 1 = UTF-8
            sig["strpad"] = t.get_strpad()
            sig["variable"] = t.is_variable_str()
        return sig


@pytest.fixture
def writer():
    w = export_maps.find_writer()
    if w is None:
        pytest.skip("meerkat2-write-yell is not built; nothing to compare the fallback against")
    return w


@pytest.fixture
def maps(tmp_path, writer):
    rng = np.random.default_rng(0)
    data = rng.normal(size=(5, 4, 3)).astype(np.float32)
    t = FakeTable()
    cpp = str(tmp_path / "cpp.h5")
    py = str(tmp_path / "py.h5")
    export_maps.write_yell(cpp, data, t, writer=writer)
    export_maps._write_yell_h5py(py, data, t)
    return cpp, py, data


def test_cpp_writer_produces_the_expected_datasets(maps):
    cpp, _, _ = maps
    with h5py.File(cpp, "r") as f:
        assert set(f.keys()) == {"data", "format", "is_direct", "lower_limits",
                                 "step_sizes", "unit_cell"}
        assert f["format"][()] == b"Yell 1.0"
        assert f["is_direct"][()] == 0


def test_format_string_is_ascii_not_utf8(maps):
    """The trap: h5py's default string type is UTF-8, the C++ writes ASCII."""
    cpp, py, _ = maps
    assert type_signature(cpp, "format")["cset"] == h5py.h5t.CSET_ASCII
    assert type_signature(py, "format")["cset"] == h5py.h5t.CSET_ASCII


@pytest.mark.parametrize("dataset", ["data", "format", "is_direct", "lower_limits",
                                     "step_sizes", "unit_cell"])
def test_python_fallback_matches_the_cpp_writer(maps, dataset):
    cpp, py, _ = maps
    assert type_signature(cpp, dataset) == type_signature(py, dataset)


def test_both_writers_round_trip_the_data(maps):
    cpp, py, data = maps
    for f in (cpp, py):
        with h5py.File(f, "r") as h:
            np.testing.assert_array_equal(h["data"][:], data)
            np.testing.assert_allclose(h["lower_limits"][:], FakeTable.lower_limits, rtol=1e-6)
            np.testing.assert_allclose(h["step_sizes"][:], FakeTable.step_sizes, rtol=1e-6)
            np.testing.assert_allclose(h["unit_cell"][:], FakeTable.unit_cell, rtol=1e-6)


def test_h5dump_sees_no_difference_at_all(maps):
    """The strongest form: whatever h5dump reports about the two files must agree."""
    cpp, py, _ = maps
    try:
        out = [subprocess.run(["h5dump", "-H", f], capture_output=True, text=True,
                              check=True).stdout for f in (cpp, py)]
    except (FileNotFoundError, subprocess.CalledProcessError):
        pytest.skip("h5dump is not available")
    strip = lambda s: [l.strip() for l in s.splitlines()[1:] if l.strip()]
    assert strip(out[0]) == strip(out[1])


def test_writer_rejects_a_truncated_input(tmp_path, writer):
    raw = tmp_path / "short.raw"
    raw.write_bytes(np.array([5, 4, 3], dtype=np.int64).tobytes())   # header only, no data
    r = subprocess.run([writer, str(raw), str(tmp_path / "out.h5")],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "unexpected end of input" in r.stdout.lower()


def test_writer_rejects_a_missing_input(tmp_path, writer):
    r = subprocess.run([writer, str(tmp_path / "nope.raw"), str(tmp_path / "out.h5")],
                       capture_output=True, text=True)
    assert r.returncode != 0
    assert "does not exist" in r.stdout.lower()
