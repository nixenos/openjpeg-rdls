#!/bin/sh
# End-to-end check of the external denoisers: for every algorithm that also
# exists as a built-in filter (tt 0..6), the codestream produced with the
# Python program and with the Rust program must be identical to the one of the
# built-in filter, and decode back to the original image.
#
# usage: e2e.sh <dir containing opj_compress/opj_decompress>
set -u
BIN=$(cd "${1:?usage: $0 <bin dir>}" && pwd)
TOOLS=$(cd "$(dirname "$0")/.." && pwd)
PY="python3 $TOOLS/python/rdls-denoise"
RUST_BIN=$TOOLS/rust/target/release/rdls-denoise
if command -v cargo >/dev/null 2>&1; then
  (cd "$TOOLS/rust" && cargo build --release --quiet) || exit 1
fi
[ -x "$RUST_BIN" ] || echo "SKIP rust (no cargo / binary)"

W=$(mktemp -d "${TMPDIR:-/tmp}/rdls_ext.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W" || exit 1
fail=0

# gradient + noise + a few outliers, 8-bit PGM
printf 'P5\n64 48\n255\n' >img.pgm
printf "$(awk 'BEGIN {
  srand(3)
  for (y = 0; y < 48; y++) for (x = 0; x < 64; x++) {
    v = (x * 2 + y * 3 + int(rand() * 9)) % 256
    if (rand() < 0.03) v = (v + 128) % 256
    printf "\\%03d", (int(v / 64) * 100 + int(v / 8) % 8 * 10 + v % 8)
  }
}')" >>img.pgm

# cfg <file> <tt> <rx> <ry> <rz> <wc> <wn>: same row for every 2D step
cfg() {
  { echo "1001 4"; echo 1011
    s=0
    while [ $s -le 14 ]; do
      case $s in 3|5|7|8|11|12) echo "$s $2 $3 $4 $5 $6 $7" ;; *) echo "$s 0 0 0 0 0 0" ;; esac
      s=$((s + 1))
    done
    echo 9999; } >"$1"
}

encode_decode() { # config out-prefix [external command]
  unset OPJ_RDLS_ALLOW_EXTERNAL OPJ_RDLS_EXTERNAL_CMD
  if [ $# -ge 3 ]; then export OPJ_RDLS_ALLOW_EXTERNAL=1 OPJ_RDLS_EXTERNAL_CMD="$3"; fi
  export OPJ_RDLS_CONFIG=$PWD/$1
  "$BIN/opj_compress" -i img.pgm -o "$2.j2k" -n 4 >/dev/null 2>"$2.err" &&
  "$BIN/opj_decompress" -i "$2.j2k" -o "$2.pgm" >/dev/null 2>>"$2.err"
}

same_pixels() { # image
  n=$(( $(wc -c <img.pgm) - $(head -3 img.pgm | wc -c) ))
  [ "$(tail -c $n img.pgm | cksum)" = "$(tail -c $n "$1" | cksum)" ]
}

for entry in identity:0 zero:6 average:1 median:2 rcrs:3 rcrs2:4 rcrs3:5; do
  algo=${entry%%:*}; tt=${entry##*:}
  cfg builtin.dat $tt 1 1 0 2 1
  cfg external.dat 11 0 0 100 0 0
  if ! encode_decode builtin.dat ref || ! same_pixels ref.pgm; then
    echo "FAIL $algo: built-in reference"; head -3 ref.err; fail=1; continue
  fi
  for impl in py rust; do
    case $impl in
      py)   cmd="$PY --algo $algo --param rx=1 --param ry=1 --param wc=2 --param wn=1" ;;
      rust) [ -x "$RUST_BIN" ] || continue
            cmd="$RUST_BIN --algo $algo --param rx=1 --param ry=1 --param wc=2 --param wn=1" ;;
    esac
    if encode_decode external.dat "$impl" "$cmd" && same_pixels "$impl.pgm" &&
       cmp -s ref.j2k "$impl.j2k"; then
      echo "PASS $algo ($impl) == built-in tt $tt, $(wc -c <ref.j2k) bytes"
    else
      echo "FAIL $algo ($impl)"; head -3 "$impl.err"; fail=1
    fi
  done
done
exit $fail
