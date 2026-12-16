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
#        CIRCUIT=main_commit ./prove.sh 1000 commit_1000/pair00.json   (committed version)
set -euo pipefail
cd "$(dirname "$0")"
N=$1
INPUT=$2
C=${CIRCUIT:-main}_$N
S=node_modules/.bin/snarkjs
B=build
case $N in 1000) POT=../data/ptau/pot14_final.ptau ;; *) POT=../data/ptau/pot17_final.ptau ;; esac
mkdir -p $B

t() { local s=$(date +%s); "$@" >/dev/null; echo "  $(( $(date +%s) - s ))s  ${*:1:3}"; }

# native circom if installed (minutes for 10,000 sites), else the WebAssembly build (about an hour)
if command -v circom >/dev/null; then CIRCOM=circom; else CIRCOM="npx circom2"; fi
[ -f $B/$C.r1cs ] || $CIRCOM $C.circom --r1cs --wasm --O2 -o $B >/dev/null
$S r1cs info $B/$C.r1cs | grep -E "Constraints|Private Inputs|Outputs" | sed 's/.*\] //'

if [ ! -f $B/$C.vkey.json ]; then
  echo "setup (once per circuit):"
  t $S groth16 setup $B/$C.r1cs $POT $B/${C}_0.zkey
  t $S zkey contribute $B/${C}_0.zkey $B/$C.zkey --name="local test" -e="$(head -c 32 /dev/urandom | xxd -p)"
  rm $B/${C}_0.zkey
  $S zkey export verificationkey $B/$C.zkey $B/$C.vkey.json >/dev/null
fi

echo "prove and verify one pair ($INPUT):"
t node $B/${C}_js/generate_witness.js $B/${C}_js/$C.wasm "$INPUT" $B/witness.wtns
t $S groth16 prove $B/$C.zkey $B/witness.wtns $B/proof.json $B/public.json
t $S groth16 verify $B/$C.vkey.json $B/public.json $B/proof.json
$S groth16 verify $B/$C.vkey.json $B/public.json $B/proof.json | tail -1
echo "public signals (outputs, then public inputs): $(tr -d ' \n' < $B/public.json)"
echo "proof size: $(wc -c < $B/proof.json | tr -d ' ') bytes as JSON; proving key $(du -h $B/$C.zkey | cut -f1)"
