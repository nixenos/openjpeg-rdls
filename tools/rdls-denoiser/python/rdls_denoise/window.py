"""Helper for neighbourhood filters."""

from array import array
from typing import Callable, List


def apply_window(band: array, width: int, height: int, rx: int, ry: int,
                 fn: Callable[[List[int], int], int]) -> array:
    """Calls fn(window, centre) for every sample and collects the results.

    The window holds the (2*rx+1) x (2*ry+1) neighbourhood clipped to the band
    (so it is smaller at the borders), row by row; window[centre] is the
    sample itself. fn must not rely on the window being a copy it may keep.
    """
    out = array("i", bytes(4 * width * height))
    if width == 0 or height == 0:
        return out
    rx, ry = min(rx, width), min(ry, height)
    for y in range(height):
        y0, y1 = max(y - ry, 0), min(y + ry, height - 1)
        for x in range(width):
            x0, x1 = max(x - rx, 0), min(x + rx, width - 1)
            win: List[int] = []
            for yy in range(y0, y1 + 1):
                win.extend(band[yy * width + x0: yy * width + x1 + 1])
            out[y * width + x] = fn(win, (y - y0) * (x1 - x0 + 1) + (x - x0))
    return out
