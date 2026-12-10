#!/usr/bin/env bash
# Compile the KING circuit for an N-site panel, run a Groth16 setup, then
# prove and verify one pair. Prints constraint count, timings and proof size.
#
# Needs a prepared powers-of-tau file big enough for the circuit
# (data/ptau/pot14_final.ptau for N=1000, pot17_final.ptau for N=10000).
# These are generated locally with one contribution: fine for testing,
# NOT a secure setup for real use.
#
# Usage (from zk/): ./prove.sh 1000 inputs_1000/pair00.json
set -euo pipefail
cd "$(dirname "$0")"
N=$1
INPUT=$2
S=node_modules/.bin/snarkjs
B=build
case $N in 1000) POT=../data/ptau/pot14_final.ptau ;; *) POT=../data/ptau/pot17_final.ptau ;; esac
mkdir -p $B

t() { local s=$(date +%s); "$@" >/dev/null; echo "  $(( $(date +%s) - s ))s  ${*:1:3}"; }

[ -f $B/main_$N.r1cs ] || npx circom2 main_$N.circom --r1cs --wasm --O2 -o $B >/dev/null
$S r1cs info $B/main_$N.r1cs | grep -E "Constraints|Private Inputs|Outputs" | sed 's/.*\] //'

if [ ! -f $B/main_$N.vkey.json ]; then
  echo "setup (once per circuit):"
  t $S groth16 setup $B/main_$N.r1cs $POT $B/main_${N}_0.zkey
  t $S zkey contribute $B/main_${N}_0.zkey $B/main_$N.zkey --name="local test" -e="$(head -c 32 /dev/urandom | xxd -p)"
  rm $B/main_${N}_0.zkey
  $S zkey export verificationkey $B/main_$N.zkey $B/main_$N.vkey.json >/dev/null
fi

echo "prove and verify one pair ($INPUT):"
t node $B/main_${N}_js/generate_witness.js $B/main_${N}_js/main_$N.wasm "$INPUT" $B/witness.wtns
t $S groth16 prove $B/main_$N.zkey $B/witness.wtns $B/proof.json $B/public.json
t $S groth16 verify $B/main_$N.vkey.json $B/public.json $B/proof.json
$S groth16 verify $B/main_$N.vkey.json $B/public.json $B/proof.json | tail -1
echo "public outputs [level, sites]: $(tr -d ' \n' < $B/public.json)"
echo "proof size: $(wc -c < $B/proof.json | tr -d ' ') bytes as JSON; proving key $(du -h $B/main_$N.zkey | cut -f1)"
