// Build Nova fold inputs for one pair from a zk/inputs_N/<pair>.json file.
//
//   node nova/build_fold_inputs.js inputs_10000/pair00.json nova/build/pair00_fold.json [B]
//
// Writes, for each block of B sites, the step's private inputs (both people's
// codes, the counts before the block, the salt), plus:
//   commit1, commit2  each person's genotype commitment: acc = 0, then
//                     acc = Poseidon(acc, packed block) per block, codes packed 2 bits each.
//                     In real use each person publishes this beforehand.
//   expected          final sites and KING level, computed here without the circuit
const fs = require("fs");
const crypto = require("crypto");
const { buildPoseidon } = require("circomlibjs");

const CUT = [442n, 884n, 1770n, 3540n];

function level(hethet, ibs0, het) {
  return CUT.filter((c) => 10000n * hethet > c * het + 20000n * ibs0).length;
}

async function main() {
  const [inPath, outPath, Barg] = process.argv.slice(2);
  const B = parseInt(Barg || "100", 10);
  const { g1, g2 } = JSON.parse(fs.readFileSync(inPath));
  if (g1.length % B) throw new Error(`panel size ${g1.length} is not a multiple of ${B}`);

  const poseidon = await buildPoseidon();
  const H = (xs) => poseidon.F.toObject(poseidon(xs.map(BigInt)));
  const pack = (g) => g.reduce((acc, c, k) => acc + BigInt(c) * 4n ** BigInt(k), 0n);
  const salt = BigInt("0x" + crypto.randomBytes(31).toString("hex"));   // < field size

  let [hh, i0, het, sites] = [0n, 0n, 0n, 0n];
  let commit1 = 0n, commit2 = 0n;
  const steps = [];
  for (let s = 0; s < g1.length; s += B) {
    const a = g1.slice(s, s + B), b = g2.slice(s, s + B);
    steps.push({ g1: a, g2: b, prev: [hh, i0, het, sites].map(String), salt: salt.toString() });
    for (let k = 0; k < B; k++) {
      const [x, y] = [a[k], b[k]];
      if (x === 1 && y === 1) hh++;
      if ((x === 0 && y === 2) || (x === 2 && y === 0)) i0++;
      if (x !== 3 && y !== 3) { sites++; het += BigInt((x === 1) + (y === 1)); }
    }
    commit1 = H([commit1, pack(a)]);
    commit2 = H([commit2, pack(b)]);
  }
  const out = {
    block: B, nSteps: steps.length,
    commit1: commit1.toString(), commit2: commit2.toString(),
    expected: { sites: sites.toString(), level: level(hh, i0, het),
                phi: Number(hh - 2n * i0) / Number(het) },
    steps,
  };
  fs.writeFileSync(outPath, JSON.stringify(out));
  console.log(`${inPath}: ${steps.length} steps of ${B} sites, expected level ${out.expected.level}, ` +
              `sites ${sites}, phi ${out.expected.phi.toFixed(4)}`);
}
main().then(() => process.exit(0));
