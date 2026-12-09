"""Command line of the external denoiser, see ../../README.md for the protocol."""

import argparse
import sys
from array import array

from . import algorithms  # noqa: F401  (registers the algorithms)
from . import rawio, registry
from .context import Context

USAGE_ERROR, RUN_ERROR = 2, 1


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="rdls-denoise",
        description="Denoises one band for the OpenJPEG RDLS external filters. "
                    "The positionals are those passed by the codec.")
    p.add_argument("--algo", default="identity", help="algorithm name (see --list)")
    p.add_argument("--param", action="append", default=[], metavar="KEY=VALUE",
                   help="algorithm parameter, may be repeated")
    p.add_argument("--list", action="store_true", help="list the algorithms and exit")
    p.add_argument("-v", "--verbose", action="store_true", help="print statistics to stderr")
    p.add_argument("raw", nargs="?", help="band file, int32 row-major; rewritten in place")
    p.add_argument("descr", nargs="?", help="description file (ignored)")
    p.add_argument("width", nargs="?", type=int)
    p.add_argument("height", nargs="?", type=int)
    p.add_argument("depth", nargs="?", type=int, help="must be 1")
    p.add_argument("fwd", nargs="?", type=int, help="1 when encoding, 0 when decoding")
    p.add_argument("level", nargs="?", type=int, help="decomposition level, 0 = finest")
    p.add_argument("step_id", nargs="?", type=int, help="DWT step id")
    p.add_argument("flag", nargs="?", help="unused")
    return p


def parse_params(items):
    params = {}
    for item in items:
        key, sep, value = item.partition("=")
        if not sep or not key:
            raise ValueError("--param expects KEY=VALUE, got %r" % item)
        params[key] = value
    return params


def run(argv) -> int:
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
    except SystemExit as e:
        return 0 if e.code in (0, None) else USAGE_ERROR

    if args.list:
        for name in sorted(registry.ALGORITHMS):
            print("%-10s %s" % (name, registry.ALGORITHMS[name][1]))
        return 0

    positional = [args.raw, args.descr, args.width, args.height, args.depth,
                  args.fwd, args.level, args.step_id]
    if any(v is None for v in positional):
        parser.print_usage(sys.stderr)
        print("rdls-denoise: expected RAW DESCR WIDTH HEIGHT DEPTH FWD LEVEL STEP_ID [FLAG]",
              file=sys.stderr)
        return USAGE_ERROR
    try:
        fn = registry.get(args.algo)
        ctx = Context(width=args.width, height=args.height, level=args.level,
                      step_id=args.step_id, forward=args.fwd != 0,
                      params=parse_params(args.param))
        if args.depth != 1:
            raise ValueError("only 2D bands are supported (depth must be 1)")
    except (KeyError, ValueError) as e:
        print("rdls-denoise: %s" % e.args[0], file=sys.stderr)
        return USAGE_ERROR

    try:
        band = rawio.read_band(args.raw, ctx.width, ctx.height)
        out = fn(band, ctx)
        out = out if isinstance(out, array) and out.typecode == "i" else array("i", out)
        if len(out) != len(band):
            raise ValueError("%s returned %d samples, expected %d"
                             % (args.algo, len(out), len(band)))
        rawio.write_band(args.raw, out)
    except (OSError, ValueError, OverflowError, TypeError) as e:
        print("rdls-denoise: %s" % e, file=sys.stderr)
        return RUN_ERROR

    if args.verbose:
        changed = sum(1 for a, b in zip(band, out) if a != b)
        print("rdls-denoise: %s level %d step %d %dx%d: %d/%d samples changed"
              % (args.algo, ctx.level, ctx.step_id, ctx.width, ctx.height,
                 changed, len(band)), file=sys.stderr)
    return 0


def main() -> None:
    sys.exit(run(sys.argv[1:]))
