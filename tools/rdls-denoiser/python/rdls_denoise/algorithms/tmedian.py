"""Template for a new algorithm: median replacement above a threshold.

Copy this file, change the function and import the module in
algorithms/__init__.py. Rules an algorithm must follow:
  * integer arithmetic only (floating point can differ between the encoding
    and the decoding machine, and then the image is not recovered exactly);
  * deterministic: the result depends only on the band and the context;
  * return exactly width*height int32 values.
"""

from ..registry import register
from ..window import apply_window


@register("tmedian", "median if |sample - median| > t, else keep; rx ry t")
def tmedian(band, ctx):
    rx, ry = ctx.radii()
    t = ctx.get_int("t", 8)

    def fn(win, centre):
        c = win[centre]
        m = sorted(win)[len(win) >> 1]
        return m if abs(c - m) > t else c

    return apply_window(band, ctx.width, ctx.height, rx, ry, fn)
