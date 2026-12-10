// Run the compiled circuit on every input in a folder and compare its public
// outputs (level, sites) with the numpy answer in expected.tsv.
//
// Usage: node check_witness.js build/main_1000_js/main_1000.wasm inputs_1000
const fs = require("fs");
const path = require("path");

async function main() {
  const [wasmPath, dir] = process.argv.slice(2);
  const builder = require(path.resolve(path.dirname(wasmPath), "witness_calculator.js"));
  const wc = await builder(fs.readFileSync(wasmPath));
  const rows = fs.readFileSync(path.join(dir, "expected.tsv"), "utf8").trim().split("\n");
  const header = rows.shift().split("\t");
  let bad = 0;
  for (const line of rows) {
    const e = Object.fromEntries(line.split("\t").map((v, i) => [header[i], v]));
    const input = JSON.parse(fs.readFileSync(path.join(dir, e.name + ".json")));
    let level, sites, err = "";
    try {
      const w = await wc.calculateWitness(input, true);   // checks every constraint
      [level, sites] = [Number(w[1]), Number(w[2])];      // w[0] = 1, then the public outputs
    } catch (x) {
      err = String(x.message || x).split("\n")[0];
    }
    const ok = !err && level === Number(e.level) && sites === Number(e.sites);
    if (!ok) bad++;
    console.log(`${ok ? "ok  " : "FAIL"} ${e.name} ${e.pedigree.padEnd(18)} circuit level ${level} sites ${sites}` +
                `  | numpy level ${e.level} sites ${e.sites} phi ${e.phi} ${err}`);
  }
  console.log(bad ? `${bad} mismatches` : `all ${rows.length} pairs match`);
  process.exit(bad ? 1 : 0);
}
main();
