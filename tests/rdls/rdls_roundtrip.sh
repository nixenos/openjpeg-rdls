#!/bin/sh
# RDLS lossless round-trip tests.
# usage: rdls_roundtrip.sh <dir containing opj_compress/opj_decompress>
set -u
BIN=${1:?usage: $0 <bin dir>}
W=$(mktemp -d "${TMPDIR:-/tmp}/rdls.XXXXXX")
trap 'rm -rf "$W"' EXIT
cd "$W" || exit 1
fail=0

# pgm <name> <width> <height> <channels>: deterministic gradient + noise
pgm() {
  case $4 in 1) magic=P5 ;; *) magic=P6 ;; esac
  printf '%s\n%d %d\n255\n' $magic "$2" "$3" >"$1"
  # bytes are emitted as octal escapes: awk's %c cannot be trusted for NUL
  printf "$(awk -v w="$2" -v h="$3" -v ch="$4" 'BEGIN {
    srand(1)
    for (y = 0; y < h; y++) for (x = 0; x < w; x++) for (c = 0; c < ch; c++) {
      v = (x * 3 + y * 5 + c * 40 + int(rand() * 7)) % 256
      printf "\\%03d", (int(v / 64) * 100 + int(v / 8) % 8 * 10 + v % 8)
    }
  }')" >>"$1"
}

# cfg_rows <tt> <steps> <params>: 15 transfParams rows, tt applied to <steps>
cfg_rows() {
  s=0
  while [ $s -le 14 ]; do
    t=0
    case " $2 " in *" $s "*) t=$1 ;; esac
    echo "$s $t $3"
    s=$((s + 1))
  done
}

pgm a.pgm 96 80 1
pgm odd.pgm 61 47 1
pgm thin.pgm 200 3 1
pgm rgb.ppm 50 41 3

echo 9999 >id.dat
# every 2D step uses filter tt, plus predictors
for tt in 1 2 3 4 5 6; do
  { echo "1001 4"; echo 1011; cfg_rows $tt "3 5 7 8 11 12" "1 1 2 1 0"; echo "1030 1"; echo 9999; } >tt$tt.dat
done
# step skipping, no predictors
{ echo "1001 4"; echo 1011; cfg_rows 100 "5 11 12" "1 1 0 0 0"; echo "1030 0"; echo 9999; } >skip.dat

check() { # cfg image args...
  cfg=$1; im=$2; shift 2
  ext=${im##*.}
  export OPJ_RDLS_CONFIG=$PWD/$cfg OPJ_RDLS_PRED_PREFIX=$PWD/pred
  rm -f pred_*
  n=$(( $(wc -c <"$im") - $(head -3 "$im" | wc -c) ))
  "$BIN/opj_compress" -i "$im" -o t.j2k -GuardBits 3 "$@" >/dev/null 2>err.txt &&
  "$BIN/opj_decompress" -i t.j2k -o "t.$ext" >/dev/null 2>>err.txt &&
  [ "$(tail -c $n "$im" | cksum)" = "$(tail -c $n "t.$ext" | cksum)" ]
  if [ $? -eq 0 ]; then echo "PASS $cfg $im $*"; else echo "FAIL $cfg $im $*"; head -3 err.txt; fail=1; fi
}

for c in id tt1 tt2 tt3 tt4 tt5 tt6 skip; do
  check $c.dat a.pgm -n 4
  check $c.dat odd.pgm -n 5
done
check tt2.dat odd.pgm -n 3 -t 30,20
check tt5.dat thin.pgm -n 1
check tt1.dat rgb.ppm -n 3
check tt1.dat rgb.ppm -n 3 -mct 0

# identity config must reproduce the stock codestream bit for bit
unset OPJ_RDLS_CONFIG
"$BIN/opj_compress" -i a.pgm -o stock.j2k -n 4 >/dev/null 2>&1
export OPJ_RDLS_CONFIG=$PWD/id.dat
"$BIN/opj_compress" -i a.pgm -o idn.j2k -n 4 >/dev/null 2>&1
if cmp -s stock.j2k idn.j2k; then echo "PASS identity == stock"; else echo "FAIL identity != stock"; fail=1; fi

# more than 5 levels, or predictors without 3 guard bits, must fail
if "$BIN/opj_compress" -i a.pgm -o x.j2k -n 7 >/dev/null 2>&1; then echo "FAIL -n 7 accepted"; fail=1; else echo "PASS -n 7 rejected"; fi
export OPJ_RDLS_CONFIG=$PWD/tt1.dat
if "$BIN/opj_compress" -i a.pgm -o x.j2k -n 3 >/dev/null 2>&1; then echo "FAIL 2 guard bits accepted"; fail=1; else echo "PASS 2 guard bits rejected"; fi

exit $fail
