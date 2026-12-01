import gzip
import struct

import numpy as np
import pytest

from synltr.view.pack import MAGIC, _unvarint, chunk_js, chunk_payload, fit_unsigned, pack, unpack, zigzag_varints


def test_varints_round_trip_signed_and_past_32_bits():
    values = np.array([0, 1, -1, 5, 2**33, 7, -(2**33), 127, 128, 16383, 16384], dtype=np.int64)
    blob = zigzag_varints(values)
    assert _unvarint(blob, len(values)).tolist() == values.tolist()
    # one byte per small difference: 0, +1, -2 (zigzag 0, 2, 3)
    assert zigzag_varints(np.array([0, 1, -1])) == bytes([0, 2, 3])
    assert len(blob) > len(values)


def test_pack_raw_columns_of_every_dtype_and_shape():
    rng = np.random.default_rng(1)
    cols = {"a": (rng.integers(0, 255, 7).astype(np.uint8), "raw"),
            "b": (rng.integers(0, 60000, (3, 4)).astype(np.uint16), "raw"),
            "c": (rng.integers(0, 2**32 - 1, 5, dtype=np.uint64).astype(np.uint32), "raw"),
            "d": (np.array([np.nan, 1.5, -2.25], dtype=np.float32), "raw"),
            "e": (np.array([-5, 3], dtype=np.int32), "raw"),
            "f": (np.array([1e300], dtype=np.float64), "raw"),
            "g": (np.array([10, 20, 15, 4_000_000_000], dtype=np.uint32), "delta"),
            "empty": (np.zeros(0, dtype=np.uint32), "delta")}
    data = pack(cols, {"x": [1, "two"]})
    got, info = unpack(data)
    assert info == {"x": [1, "two"]}
    for name, (arr, _) in cols.items():
        assert got[name].shape == arr.shape and got[name].dtype == arr.dtype
        np.testing.assert_array_equal(got[name], arr)
    raw = gzip.decompress(data)
    assert raw[:4] == MAGIC
    (hlen,) = struct.unpack("<I", raw[4:8])
    import json
    header = json.loads(raw[8:8 + hlen])
    assert all(c["offset"] % 8 == 0 for c in header["columns"])
    assert pack(cols, {"x": [1, "two"]}) == data  # deterministic: no time stamp


def test_pack_rejects_what_the_reader_cannot_read():
    with pytest.raises(ValueError, match="dtype"):
        pack({"x": (np.zeros(2, dtype=np.int64), "raw")}, {})
    with pytest.raises(ValueError, match="codec"):
        pack({"x": (np.zeros(2, dtype=np.float32), "delta")}, {})


def test_fit_unsigned():
    assert fit_unsigned(np.array([0, 255])).dtype == np.uint8
    assert fit_unsigned(np.array([256])).dtype == np.uint16
    assert fit_unsigned(np.array([70000])).dtype == np.uint32
    assert fit_unsigned(np.zeros(0, dtype=np.int64)).dtype == np.uint8
    with pytest.raises(ValueError):
        fit_unsigned(np.array([2**32]))


def test_chunk_js_is_one_call_that_carries_the_bytes():
    data = pack({"v": (np.arange(10, dtype=np.uint32), "delta")}, {"k": 1})
    text = chunk_js("g0_c1", data)
    assert text.startswith('synltrChunk("g0_c1","') and text.endswith('");\n') and text.count("\n") == 1
    assert chunk_payload(text) == data
