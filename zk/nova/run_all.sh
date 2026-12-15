#!/usr/bin/env bash
# Nova proof for every test pair in an inputs folder: builds each pair's fold
# inputs, proves and verifies with the king_fold example, and checks the level
# and site count against the plain computation (king_fold asserts this).
#
# Run from zk/ after compiling nova/king_fold.circom and building the example
# in Nova-Scotia (cargo build --release --example king_fold):
#   ./nova/run_all.sh inputs_10000 > nova/results_10000.txt
set -euo pipefail
cd "$(dirname "$0")/.."

DIR=${1:-inputs_10000}
BIN=${NOVA_BIN:-$HOME/Code/Nova-Scotia/target/release/examples/king_fold}
B=nova/build
printf "%-7s %-18s %6s %6s %-11s %8s %9s %9s %s\n" pair pedigree sites level call fold_s compress_s verify_s ok
tail -n +2 "$DIR/expected.tsv" | while IFS=$'\t' read -r name ped a b sites hethet ibs0 het phi level; do
  node nova/build_fold_inputs.js "$DIR/$name.json" "$B/${name}_fold.json" >/dev/null
  if out=$("$BIN" "$B/king_fold.r1cs" "$B/king_fold_js/king_fold.wasm" "$B/${name}_fold.json" 2>&1); then ok=yes; else ok=NO; fi
  got=$(sed -n 's/.*sites called in both \([0-9]*\); KING level \([0-9]\) (\(.*\))/\1 \2 \3/p' <<<"$out")
  fold=$(sed -n 's/^fold \([0-9.]*\) s.*/\1/p' <<<"$out")
  comp=$(sed -n 's/^compress prove \([0-9.]*\) s/\1/p' <<<"$out")
  ver=$(sed -n 's/^compressed verify \([0-9.]*\) s.*/\1/p' <<<"$out")
  read -r gs gl gc <<<"$got"
  printf "%-7s %-18s %6s %6s %-11s %8s %9s %9s %s\n" "$name" "$ped" "${gs:--}" "${gl:--}" "${gc:--}" "${fold:--}" "${comp:--}" "${ver:--}" "$ok"
  [ "$ok" = yes ] || sed 's/^/    /' <<<"$out" | tail -5
  rm -f "$B/${name}_fold.json"
done
