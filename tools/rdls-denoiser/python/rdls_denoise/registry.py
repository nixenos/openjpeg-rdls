"""Algorithm registry.

An algorithm is a function f(band, ctx) -> sequence of width*height ints that
is the denoised version of band (an array('i'), row-major). Register it with
the decorator and make sure its module is imported in algorithms/__init__.py:

    @register("mine", "one line description")
    def mine(band, ctx):
        ...
"""

from typing import Callable, Dict, Tuple

ALGORITHMS: Dict[str, Tuple[Callable, str]] = {}


def register(name: str, about: str = ""):
    def deco(fn):
        if name in ALGORITHMS:
            raise ValueError("algorithm %r registered twice" % name)
        ALGORITHMS[name] = (fn, about)
        return fn
    return deco


def get(name: str) -> Callable:
    try:
        return ALGORITHMS[name][0]
    except KeyError:
        raise KeyError("unknown algorithm %r (known: %s)"
                       % (name, ", ".join(sorted(ALGORITHMS))))
