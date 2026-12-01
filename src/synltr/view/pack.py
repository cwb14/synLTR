"""The viewer's data files: numeric columns in a gzip container, each file one line of JavaScript.

Container (the bytes before gzip): b"SLV1", the header's length (uint32, little-endian), the header (JSON, UTF-8),
then each column's bytes; the first column and each next one start at a multiple of 8 bytes. The header is
{"columns": [{"name", "dtype", "shape", "codec", "offset", "nbytes"}, ...], "info": {...}}: offset counts from
the container's first byte; shape is the array's shape, rows first. dtype is u8, u16, u32, i32, f32 or f64; codec
raw holds the values little-endian; codec delta (integers) holds the differences of successive values in row-major
order (the first from 0), zigzag-coded (0, -1, 1, -2 ... as 0, 1, 2, 3 ...) as unsigned LEB128 varints, which
gzip then packs well for sorted positions and near-sorted locus numbers.

A data file is one line, synltrChunk("<name>", "<base64 of the gzip>"); a <script> element loads it, which a
browser allows from disk as well as from a server (a page opened from disk may not read files beside it any other
way). assets/core.js holds the reader; `unpack` here reads the same bytes for the tests.
"""
from __future__ import annotations

import base64
import gzip
import json
import struct

import numpy as np

MAGIC = b"SLV1"
DTYPES = {"u8": np.uint8, "u16": np.uint16, "u32": np.uint32, "i32": np.int32, "f32": np.float32, "f64": np.float64}
_NAMES = {np.dtype(v): k for k, v in DTYPES.items()}
_LEVEL = 6  # gzip level: 9 saves under 2 % on loci data and takes twice as long


def fit_unsigned(values: np.ndarray) -> np.ndarray:
    """`values` (non-negative integers) in the smallest unsigned dtype that holds them."""
    top = int(values.max()) if values.size else 0
    for dt in (np.uint8, np.uint16, np.uint32):
        if top <= np.iinfo(dt).max:
            return values.astype(dt, copy=False)
    raise ValueError(f"value {top} does not fit in 32 bits")


def zigzag_varints(values: np.ndarray) -> bytes:
    """The delta codec: successive differences, zigzag-coded, as LEB128 varints."""
    v = np.ascontiguousarray(values, dtype=np.int64).ravel()
    d = np.diff(v, prepend=np.int64(0))
    z = ((d << 1) ^ (d >> 63)).view(np.uint64)
    nb = np.ones(z.size, dtype=np.int64)
    rest = z >> np.uint64(7)
    while rest.any():
        nb += rest > 0
        rest >>= np.uint64(7)
    pos = np.cumsum(nb) - nb
    out = np.zeros(int(nb.sum()), dtype=np.uint8)
    for b in range(int(nb.max()) if nb.size else 0):
        m = nb > b
        low = ((z[m] >> np.uint64(7 * b)) & np.uint64(0x7F)).astype(np.uint8)
        out[pos[m] + b] = low | ((nb[m] > b + 1).astype(np.uint8) << 7)
    return out.tobytes()


def _unvarint(data: bytes, count: int) -> np.ndarray:
    b = np.frombuffer(data, dtype=np.uint8)
    ends = np.flatnonzero(b < 0x80)
    if ends.size != count:
        raise ValueError(f"delta column holds {ends.size} values, its header says {count}")
    starts = np.concatenate(([0], ends[:-1] + 1)).astype(np.int64)
    z = np.zeros(count, dtype=np.uint64)
    for k in range(int((ends - starts).max()) + 1 if count else 0):
        m = starts + k <= ends
        z[m] |= (b[starts[m] + k].astype(np.uint64) & np.uint64(0x7F)) << np.uint64(7 * k)
    d = (z >> np.uint64(1)).astype(np.int64) ^ -(z & np.uint64(1)).astype(np.int64)
    return np.cumsum(d)


def pack(columns: dict[str, tuple[np.ndarray, str]], info: dict) -> bytes:
    """The gzip container of `columns` (name -> (array, codec "raw" or "delta")) with `info` in its header."""
    blobs, specs = [], []
    for name, (arr, codec) in columns.items():
        arr = np.ascontiguousarray(arr)
        dtype = _NAMES.get(arr.dtype)
        if dtype is None:
            raise ValueError(f"column {name}: dtype {arr.dtype} has no container code")
        if codec == "raw":
            blob = arr.astype(arr.dtype.newbyteorder("<"), copy=False).tobytes()
        elif codec == "delta" and np.issubdtype(arr.dtype, np.integer):
            blob = zigzag_varints(arr)
        else:
            raise ValueError(f"column {name}: codec {codec!r} does not apply to {arr.dtype}")
        blobs.append(blob)
        specs.append({"name": name, "dtype": dtype, "shape": list(arr.shape), "codec": codec, "nbytes": len(blob)})
    # offsets depend on the header's length, which holds them: grow the reserve until it fits
    reserve = 0
    while True:
        head = 8 + reserve
        offset = _align(head)
        for spec, blob in zip(specs, blobs):
            spec["offset"] = offset
            offset = _align(offset + len(blob))
        header = json.dumps({"columns": specs, "info": info}, separators=(",", ":"), sort_keys=True).encode()
        if len(header) <= reserve:
            break
        reserve = len(header) + 64
    header = header.ljust(reserve)
    out = bytearray(MAGIC + struct.pack("<I", reserve) + header)
    for spec, blob in zip(specs, blobs):
        out.extend(b"\0" * (spec["offset"] - len(out)))
        out.extend(blob)
    return gzip.compress(bytes(out), compresslevel=_LEVEL, mtime=0)


def _align(n: int) -> int:
    return (n + 7) // 8 * 8


def unpack(data: bytes) -> tuple[dict[str, np.ndarray], dict]:
    """The columns and info of a container made by `pack` (the reader core.js implements)."""
    raw = gzip.decompress(data)
    if raw[:4] != MAGIC:
        raise ValueError("not a synltr view container")
    (hlen,) = struct.unpack("<I", raw[4:8])
    header = json.loads(raw[8:8 + hlen])
    cols = {}
    for spec in header["columns"]:
        blob = raw[spec["offset"]:spec["offset"] + spec["nbytes"]]
        dt = np.dtype(DTYPES[spec["dtype"]]).newbyteorder("<")
        count = int(np.prod(spec["shape"]))
        arr = np.frombuffer(blob, dtype=dt) if spec["codec"] == "raw" else _unvarint(blob, count).astype(dt)
        cols[spec["name"]] = arr.reshape(spec["shape"])
    return cols, header["info"]


def chunk_js(name: str, data: bytes) -> str:
    """The data file's text: one call of synltrChunk with the base64 of `data`."""
    return f'synltrChunk({json.dumps(name)},"{base64.b64encode(data).decode("ascii")}");\n'


def chunk_payload(text: str) -> bytes:
    """The bytes a data file's text carries (the inverse of `chunk_js`)."""
    _, b64 = text.rsplit(',"', 1)
    return base64.b64decode(b64.rstrip().removesuffix('");'))
