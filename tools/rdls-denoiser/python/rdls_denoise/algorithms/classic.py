"""Reference implementations of the built-in filters of the C module.

They are bit-exact copies of rdls_filters.c (tt 1..6) and exist so that the
whole external chain can be verified against the built-in filters. Note the
integer semantics: C divides towards zero, Python's // floors.
"""

from ..registry import register
from ..window import apply_window


def _div_trunc(a: int, b: int) -> int:
    """a / b for b > 0 with C semantics (rounds towards zero)."""
    return -((-a) // b) if a < 0 else a // b


@register("identity", "leave the band unchanged")
def identity(band, ctx):
    return band


@register("zero", "replace every sample by 0 (tt 6)")
def zero(band, ctx):
    return [0] * len(band)


@register("average", "weighted average, params rx ry wc wn (tt 1)")
def average(band, ctx):
    rx, ry = ctx.radii()
    wc, wn = ctx.get_int("wc", 1), ctx.get_int("wn", 1)

    def fn(win, centre):
        c = win[centre]
        weights = wc + wn * (len(win) - 1)
        if weights <= 0:
            return c
        total = wc * c + wn * (sum(win) - c)
        total += -(weights >> 1) if total < 0 else (weights >> 1)
        return _div_trunc(total, weights)

    return apply_window(band, ctx.width, ctx.height, rx, ry, fn)


@register("median", "median, upper median for even counts; rx ry (tt 2)")
def median(band, ctx):
    rx, ry = ctx.radii()
    return apply_window(band, ctx.width, ctx.height, rx, ry,
                        lambda win, centre: sorted(win)[len(win) >> 1])


@register("rcrs", "median only if the sample is a strict extreme; rx ry (tt 3)")
def rcrs(band, ctx):
    rx, ry = ctx.radii()

    def fn(win, centre):
        c, n = win[centre], len(win)
        if n < 2:
            return c
        s = sorted(win)
        if (c == s[0] and c != s[1]) or (c == s[-1] and c != s[-2]):
            return s[n >> 1]
        return c

    return apply_window(band, ctx.width, ctx.height, rx, ry, fn)


@register("rcrs2", "next neighbour value if the sample is an extreme; rx ry (tt 4)")
def rcrs2(band, ctx):
    rx, ry = ctx.radii()

    def fn(win, centre):
        c, n = win[centre], len(win)
        if n < 2:
            return c
        s = sorted(win)
        if c == s[0]:
            return s[1]
        if c == s[-1]:
            return s[-2]
        return c

    return apply_window(band, ctx.width, ctx.height, rx, ry, fn)


@register("rcrs3", "closest different value not crossing the median; rx ry (tt 5)")
def rcrs3(band, ctx):
    rx, ry = ctx.radii()

    def fn(win, centre):
        c, n = win[centre], len(win)
        if n < 4:
            return c
        s = sorted(win)
        if c == s[0]:
            stop = n // 2 if n & 1 else n // 2 - 1
            i = 1
            while i < stop and s[i] == s[0]:
                i += 1
            return s[i]
        if c == s[-1]:
            stop = n // 2
            i = n - 2
            while i > stop and s[i] == s[-1]:
                i -= 1
            return s[i]
        return c

    return apply_window(band, ctx.width, ctx.height, rx, ry, fn)
