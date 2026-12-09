"""Reading and writing the raw band files exchanged with the codec.

A band file is width*height int32 values in native byte order (little-endian
on every platform OpenJPEG runs on), row-major, no header.
"""

import os
from array import array


def read_band(path: str, width: int, height: int) -> array:
    if array("i").itemsize != 4:
        raise RuntimeError("this platform has no 4-byte C int")
    expected = width * height * 4
    actual = os.path.getsize(path)
    if actual != expected:
        raise ValueError("%s: %d bytes, expected %d for a %dx%d band"
                         % (path, actual, expected, width, height))
    band = array("i")
    with open(path, "rb") as f:
        band.frombytes(f.read())
    return band


def write_band(path: str, band: array) -> None:
    # write-then-rename: the codec never sees a half-written file
    tmp = path + ".tmp"
    with open(tmp, "wb") as f:
        f.write(band.tobytes())
    os.replace(tmp, path)
