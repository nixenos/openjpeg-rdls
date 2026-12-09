import os
import subprocess
import sys
import tempfile
import unittest
from array import array

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

from rdls_denoise import registry  # noqa: E402
from rdls_denoise.algorithms import classic  # noqa: E402,F401
from rdls_denoise.cli import run  # noqa: E402
from rdls_denoise.context import Context  # noqa: E402

LAUNCHER = os.path.join(os.path.dirname(HERE), "rdls-denoise")


def denoise(name, band, w, h, **params):
    ctx = Context(w, h, 0, 3, True, {k: str(v) for k, v in params.items()})
    return list(registry.get(name)(array("i", band), ctx))


class AlgorithmTests(unittest.TestCase):
    SPIKE = [1, 2, 3, 4, 50, 6, 7, 8, 9]

    def test_identity_and_zero(self):
        self.assertEqual(denoise("identity", self.SPIKE, 3, 3), self.SPIKE)
        self.assertEqual(denoise("zero", self.SPIKE, 3, 3), [0] * 9)

    def test_median(self):
        out = denoise("median", self.SPIKE, 3, 3)
        self.assertEqual((out[4], out[0], out[8]), (6, 4, 9))

    def test_median_radius_zero_is_identity(self):
        self.assertEqual(denoise("median", self.SPIKE, 3, 3, rx=0, ry=0), self.SPIKE)

    def test_median_radius_larger_than_band(self):
        out = denoise("median", self.SPIKE, 3, 3, rx=99, ry=99)
        self.assertEqual(out, [6] * 9)

    def test_average_rounding(self):
        self.assertEqual(denoise("average", self.SPIKE, 3, 3)[4], 10)
        # rounds half away from zero like C, Python's // would give -2
        self.assertEqual(denoise("average", [-1, -1, -2], 3, 1, ry=0)[:2], [-1, -1])

    def test_average_non_positive_weights_keep_sample(self):
        self.assertEqual(denoise("average", self.SPIKE, 3, 3, wc=0, wn=0), self.SPIKE)

    def test_rcrs_family_on_a_spike(self):
        self.assertEqual(denoise("rcrs", self.SPIKE, 3, 3)[4], 6)
        self.assertEqual(denoise("rcrs2", self.SPIKE, 3, 3)[4], 9)
        self.assertEqual(denoise("rcrs3", self.SPIKE, 3, 3)[4], 9)

    def test_rcrs_keeps_inner_samples(self):
        band = [5, 5, 5, 5, 5, 5, 5, 5, 5]
        for name in ("rcrs", "rcrs2", "rcrs3"):
            self.assertEqual(denoise(name, band, 3, 3), band)

    def test_tmedian_threshold(self):
        self.assertEqual(denoise("tmedian", self.SPIKE, 3, 3, t=100), self.SPIKE)
        self.assertEqual(denoise("tmedian", self.SPIKE, 3, 3, t=10)[4], 6)

    def test_unknown_algorithm(self):
        with self.assertRaises(KeyError):
            registry.get("nope")


class ProtocolTests(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.raw = os.path.join(self.dir.name, "band.raw")

    def tearDown(self):
        self.dir.cleanup()

    def write(self, values):
        with open(self.raw, "wb") as f:
            f.write(array("i", values).tobytes())

    def read(self):
        a = array("i")
        with open(self.raw, "rb") as f:
            a.frombytes(f.read())
        return list(a)

    def args(self, w, h, *extra):
        return list(extra) + [self.raw, "unused.descr", str(w), str(h), "1", "1", "0", "3", "1"]

    def test_median_in_place(self):
        self.write(AlgorithmTests.SPIKE)
        self.assertEqual(run(self.args(3, 3, "--algo", "median")), 0)
        self.assertEqual(self.read()[4], 6)
        self.assertFalse(os.path.exists(self.raw + ".tmp"))

    def test_size_mismatch_fails_and_keeps_file(self):
        self.write([1, 2, 3])
        self.assertEqual(run(self.args(3, 3, "--algo", "median")), 1)
        self.assertEqual(self.read(), [1, 2, 3])

    def test_unknown_algorithm_and_bad_param(self):
        self.write([1])
        self.assertEqual(run(self.args(1, 1, "--algo", "nope")), 2)
        self.assertEqual(run(self.args(1, 1, "--algo", "median", "--param", "rx")), 2)
        self.assertEqual(run(self.args(1, 1, "--algo", "median", "--param", "rx=a")), 1)

    def test_depth_must_be_one(self):
        self.write([1])
        args = self.args(1, 1)
        args[4] = "2"  # depth
        self.assertEqual(run(args), 2)

    def test_missing_positionals(self):
        self.assertEqual(run([self.raw]), 2)

    def test_launcher_process(self):
        self.write(AlgorithmTests.SPIKE)
        r = subprocess.run([sys.executable, LAUNCHER, "--algo", "median"] + self.args(3, 3),
                           capture_output=True, text=True)
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertEqual(self.read()[4], 6)


class CrossCheckTests(unittest.TestCase):
    """Python and Rust must agree bit for bit (skipped without the Rust binary)."""

    CASES = [
        ("identity", []), ("zero", []),
        ("average", ["rx=1", "ry=1", "wc=1", "wn=1"]),
        ("average", ["rx=2", "ry=1", "wc=3", "wn=2"]),
        ("median", []), ("median", ["rx=2", "ry=0"]),
        ("rcrs", []), ("rcrs2", []), ("rcrs3", []), ("rcrs3", ["rx=2", "ry=2"]),
        ("tmedian", ["t=5"]),
    ]
    SIZES = [(1, 1), (1, 9), (9, 1), (2, 2), (7, 5), (16, 13)]

    def setUp(self):
        here = os.path.dirname(HERE)
        self.rust = os.environ.get("RDLS_DENOISE_RUST_BIN") or os.path.join(
            here, "..", "rust", "target", "release", "rdls-denoise")
        if not os.path.exists(self.rust):
            self.skipTest("Rust binary not built (cargo build --release in tools/rdls-denoiser/rust)")

    def test_same_output(self):
        import random
        rnd = random.Random(7)
        with tempfile.TemporaryDirectory() as d:
            for name, params in self.CASES:
                opts = ["--algo", name] + [x for p in params for x in ("--param", p)]
                for w, h in self.SIZES:
                    # small value range -> many ties, negatives included
                    band = array("i", [rnd.randint(-6, 6) * rnd.choice((1, 1, 1000))
                                       for _ in range(w * h)])
                    outs = []
                    for prog in ([sys.executable, LAUNCHER], [self.rust]):
                        raw = os.path.join(d, "b.raw")
                        with open(raw, "wb") as f:
                            f.write(band.tobytes())
                        r = subprocess.run(prog + opts + [raw, "x", str(w), str(h), "1", "1", "0", "3", "1"],
                                           capture_output=True, text=True)
                        self.assertEqual(r.returncode, 0, r.stderr)
                        with open(raw, "rb") as f:
                            outs.append(f.read())
                    self.assertEqual(outs[0], outs[1], "%s %s %dx%d" % (name, params, w, h))


if __name__ == "__main__":
    unittest.main()
