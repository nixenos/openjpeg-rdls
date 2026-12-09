# RDLS external denoiser (reference program)

A small program that plugs into the external-filter hook (`tt 11`) of the RDLS
module of this OpenJPEG tree (`src/lib/openjp2/rdls*.c`, see `doc/rdls.md`). It
exists so you can prototype denoising algorithms outside the C code base, in
Python or in Rust, and compare them with the built-in filters.

Two interchangeable implementations with the same command line, the same
algorithms and the same plug-in structure:

| | |
|---|---|
| `python/rdls-denoise` | Python 3 standard library only (no numpy needed). Easiest to experiment with, slow on big bands. |
| `rust/` | `cargo build --release` -> `rust/target/release/rdls-denoise`. No dependencies. |

## Using it with the codec

```sh
export OPJ_RDLS_ALLOW_EXTERNAL=1                      # external programs are opt-in
export OPJ_RDLS_EXTERNAL_CMD="$PWD/tools/rdls-denoiser/python/rdls-denoise --algo median --param rx=1 --param ry=1"
export OPJ_RDLS_CONFIG=my.dat                         # steps use tt 11, see below
opj_compress   -i in.pgm -o out.j2k -n 4 -GuardBits 3
opj_decompress -i out.j2k -o out.pgm                  # needs the same variables
```

`OPJ_RDLS_EXTERNAL_CMD` is a shell command line; the codec appends the nine
arguments of the protocol. Put the algorithm options in the command, because
the config file has no room for them: for `tt 11` the config row parameters are
`id 11 save_descr save_pgm load_weight` (`load_weight` = 100 means "use the
program's output as is"). A config using it for all 2D steps, every level:

```
1001 4
1011
0 0 0 0 0 0 0
1 0 0 0 0 0 0
2 0 0 0 0 0 0
3 11 0 0 100 0 0
4 0 0 0 0 0 0
5 11 0 0 100 0 0
6 0 0 0 0 0 0
7 11 0 0 100 0 0
8 11 0 0 100 0 0
9 0 0 0 0 0 0
10 0 0 0 0 0 0
11 11 0 0 100 0 0
12 11 0 0 100 0 0
13 0 0 0 0 0 0
14 0 0 0 0 0 0
9999
```

Setting `save_descr` / `save_pgm` to 1 also leaves `l<level>_s<step>_t<tile>_c<comp>.descr/.PGM`
next to the `.raw` files in the working directory, handy for looking at what
each step sees (the `.raw` file holds the denoised result after the program ran).

## Protocol

```
rdls-denoise [--algo NAME] [--param KEY=VALUE]... [-v] RAW DESCR WIDTH HEIGHT DEPTH FWD LEVEL STEP_ID [FLAG]
rdls-denoise --list
```

| argument | meaning |
|---|---|
| `RAW` | band file: `WIDTH*HEIGHT` native-endian int32, row-major, no header. **The program rewrites it in place** with the denoised band (same size). |
| `DESCR` | description file the codec may have written; ignored. |
| `WIDTH HEIGHT` | band size; `DEPTH` is always 1. |
| `FWD` | 1 while encoding, 0 while decoding. |
| `LEVEL` | decomposition level, 0 = finest. |
| `STEP_ID` | 3/5 vertical predict/update; 7/11 horizontal on the vertically low-pass rows; 8/12 same on the high-pass rows. |
| `FLAG` | unused (1). |

Exit code: 0 success, 1 run-time failure (bad file, bad parameter value,
algorithm error), 2 usage error (bad arguments, unknown algorithm). On any
failure the band file is left as the codec wrote it and the codec aborts.

What the band is: the samples a DWT step *reads* before computing its other
half. Predict steps (3, 7, 8) get the low-pass samples (the codec then predicts
the high-pass ones from the denoised copy); update steps (5, 11, 12) get the
high-pass samples (the update is computed from the denoised copy). The original
samples are kept, the program's output only steers the prediction/update; this
is what makes the transform exactly reversible. For vertical steps a "row" of
the band is one low/high-pass row of the sub-image, for horizontal steps the
band holds the rows of one half (low or high) of the vertical split.

## Rules for algorithms

The decoder calls the program again, on the *reconstructed* samples, and must
get exactly the same output as the encoder did. Therefore an algorithm

* uses **integer arithmetic only**: floating point can give different results
  on the encoding and the decoding machine (compiler, library, CPU), and then
  the image is not recovered exactly. If you must use floats, round
  deterministically and test encode and decode on both machines;
* is a **pure function** of the band and of the arguments (no randomness, no
  clock, no state kept between calls, no use of `FWD`);
* returns exactly `WIDTH*HEIGHT` values within int32 range.

It sees the whole band, so non-local algorithms (global statistics, transform
domain filters, ...) are fine.

## Adding an algorithm

### Python

1. Copy `python/rdls_denoise/algorithms/tmedian.py` to a new module and edit:

   ```python
   @register("mine", "one line description")
   def mine(band, ctx):          # band: array('i'), ctx.width/height/level/step_id/params
       return [...]              # width*height ints
   ```

   `ctx.get_int("name", default)` reads `--param name=value`; `ctx.radii()` reads
   `rx`, `ry`; `apply_window(band, w, h, rx, ry, fn)` runs `fn(window, centre)` on
   every clipped neighbourhood.
2. Add the module to the import line in `algorithms/__init__.py`.
3. `rdls-denoise --list` shows it; use `--algo mine`.

For numpy, view the band without copying with
`numpy.frombuffer(band, dtype=numpy.int32).reshape(ctx.height, ctx.width)` and
return an `int32` array's `.ravel()`; any sequence of ints is accepted. Keep the
integer-only rule above in mind.

### Rust

1. Copy `rust/src/algorithms/tmedian.rs`, implement the `Denoiser` trait (`name`,
   `about`, `apply(&self, band, ctx) -> Result<Vec<i32>, String>`).
2. In `rust/src/algorithms/mod.rs` add `pub mod mine;` and one `Box::new(...)` line in
   `registry()`.
3. `cargo build --release`.

`window::apply(band, w, h, rx, ry, |window, centre| ...)` is the neighbourhood helper.

## Built-in algorithms

`identity`, `zero`, `average` (`rx ry wc wn`), `median`, `rcrs`, `rcrs2`, `rcrs3`
(`rx ry`; defaults 1) are bit-exact copies of the built-in C filters tt 0..6
(`average` `wc`/`wn` default 1). `tmedian` (`rx ry t`) is the template for new
algorithms. Note C and Rust divide towards zero while Python's `//` floors;
`classic.py` shows how to keep C semantics.

## Tests

```sh
python3 -m unittest discover -s python/tests          # also cross-checks Rust if built
(cd rust && cargo test)
tests/e2e.sh <openjpeg build>/bin                     # needs python3; uses cargo if available
```

`tests/e2e.sh` encodes and decodes an image with each built-in filter, and again
with the same algorithm supplied by the Python and by the Rust program through
`tt 11`; the codestreams must be byte-identical.

## Cost

The codec starts one process per DWT step and level (a 5-level encode of one
tile-component is about 30 calls, the decode the same), and exchanges the band
through files. That is fine for research on images up to a few megapixels with
the Rust program; the pure Python version needs a few seconds per megapixel
and window pass.
