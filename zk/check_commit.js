// Test the committed KING circuit (kinship_commit.circom) on every pair in an
// inputs folder.
//
// For each pair it computes both people's commitments here, outside the
// circuit (same packing and Poseidon chain as GenomeCommit), then runs the
// circuit at the four KING cutoffs and checks `related` and `sites` against
// a plain computation. Then it tries to cheat on the first pair and expects
// every attempt to be rejected. Writes commit_<N>/pair00.json, a ready input
// for prove.sh.
//
// Usage (from zk/): node check_commit.js build/main_commit_1000_js/main_commit_1000.wasm inputs_1000
const fs = require("fs");
const path = require("path");
const crypto = require("crypto");
const { buildPoseidon } = require("circomlibjs");

const PER = 125, RATE = 15;
const CUTS = [442, 884, 1770, 3540];   // 3rd degree, 2nd, 1st, duplicate (phi x 10000)

async function main() {
  const [wasmPath, dir] = process.argv.slice(2);
  const builder = require(path.resolve(path.dirname(wasmPath), "witness_calculator.js"));
  const wc = await builder(fs.readFileSync(wasmPath));
  const poseidon = await buildPoseidon();
  const H = (xs) => poseidon.F.toObject(poseidon(xs));

  // The commitment, computed without the circuit.
  function commit(g, salt) {
    const e = [];
    for (let j = 0; j < g.length / PER; j++) {
      let acc = 0n;
      for (let k = PER - 1; k >= 0; k--) acc = acc * 4n + BigInt(g[PER * j + k]);
      e.push(acc);
    }
    let h = salt;
    for (let i = 0; i * RATE < e.length; i++) {
      const group = Array.from({ length: RATE }, (_, k) => e[RATE * i + k] ?? 0n);
      h = H([h, ...group]);
    }
    return h;
  }
  const newSalt = () => BigInt("0x" + crypto.randomBytes(31).toString("hex"));   // < field size

  function counts(g1, g2) {
    let hh = 0n, i0 = 0n, het = 0n, sites = 0n;
    for (let k = 0; k < g1.length; k++) {
      const [x, y] = [g1[k], g2[k]];
      if (x === 3 || y === 3) continue;
      sites++;
      if (x === 1 && y === 1) hh++;
      if ((x === 0 && y === 2) || (x === 2 && y === 0)) i0++;
      het += BigInt((x === 1) + (y === 1));
    }
    return { hh, i0, het, sites };
  }

  // Run the circuit; returns [related, sites] or the error message.
  async function run(input) {
    try {
      const w = await wc.calculateWitness(input, true);
      return { related: Number(w[1]), sites: Number(w[2]) };
    } catch (x) {
      return { err: String(x.message || x).split("\n")[0].slice(0, 70) };
    }
  }

  const rows = fs.readFileSync(path.join(dir, "expected.tsv"), "utf8").trim().split("\n");
  const header = rows.shift().split("\t");
  let bad = 0, runs = 0, first;
  for (const line of rows) {
    const e = Object.fromEntries(line.split("\t").map((v, i) => [header[i], v]));
    const { g1, g2 } = JSON.parse(fs.readFileSync(path.join(dir, e.name + ".json")));
    const [salt1, salt2] = [newSalt(), newSalt()];
    const [C1, C2] = [commit(g1, salt1), commit(g2, salt2)];
    const c = counts(g1, g2);
    const got = [];
    for (const T of CUTS) {
      const want = 10000n * c.hh > BigInt(T) * c.het + 20000n * c.i0 ? 1 : 0;
      const r = await run({ g1, g2, salt1, salt2, C1, C2, T });
      runs++;
      const ok = !r.err && r.related === want && r.sites === Number(c.sites);
      if (!ok) bad++;
      got.push(ok ? `${r.related}` : `FAIL(${r.err || r.related})`);
    }
    console.log(`${e.name} ${e.pedigree.padEnd(18)} phi ${Number(e.phi).toFixed(4).padStart(7)}  ` +
                `related at T = ${CUTS.join("/")}: ${got.join(" ")}   sites ${c.sites}`);
    if (!first) first = { g1, g2, salt1, salt2, C1, C2 };
  }
  console.log(bad ? `${bad} of ${runs} runs wrong` : `all ${runs} runs match the plain computation (${rows.length} pairs x ${CUTS.length} thresholds)`);

  // Cheating attempts on the first pair: each must make the circuit unsatisfiable.
  const p = first;
  const flipped = p.g1.slice(); flipped[0] = flipped[0] === 1 ? 0 : 1;
  const bad4 = p.g1.slice(); bad4[0] = 4;
  const other = JSON.parse(fs.readFileSync(path.join(dir, "pair08.json")));
  const cheats = [
    ["person 1's genome swapped for someone else's", { ...p, g1: other.g2 }],
    ["one site of person 1 changed", { ...p, g1: flipped }],
    ["wrong salt for person 1", { ...p, salt1: p.salt1 + 1n }],
    ["commitment C1 swapped for C2", { ...p, C1: p.C2 }],
    ["genotype code 4", { ...p, g1: bad4, C1: commit(bad4, p.salt1) }],
    ["threshold T = 20000 (out of range)", { ...p, T: 20000 }],
  ];
  let accepted = 0;
  for (const [what, input] of cheats) {
    const r = await run({ T: 442, ...input });
    if (!r.err) accepted++;
    console.log(`  cheat: ${what.padEnd(46)} ${r.err ? "rejected" : "ACCEPTED (bad)"}`);
  }
  console.log(accepted ? `${accepted} cheats accepted` : `all ${cheats.length} cheats rejected`);

  const n = p.g1.length, out = `commit_${n}`;
  fs.mkdirSync(out, { recursive: true });
  fs.writeFileSync(path.join(out, "pair00.json"), JSON.stringify(
    { ...p, salt1: String(p.salt1), salt2: String(p.salt2), C1: String(p.C1), C2: String(p.C2), T: 442 }));
  process.exit(bad || accepted ? 1 : 0);
}
main();
