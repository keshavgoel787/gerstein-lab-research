# KING kinship check as a zero-knowledge circuit

A first prototype of the circuit from the Dec 2 meeting: two people's genotypes go in privately, KING's degree of relatedness comes out, and nothing else is revealed. Built with Circom 2 and snarkjs (Groth16).

## What the circuit does

**Inputs (private):** one genotype code per site of the fixed public panel (`results/panel/panel_N.txt`) for each person:

| Code | Meaning |
|---|---|
| 0 | homozygous reference |
| 1 | heterozygous |
| 2 | homozygous alternate |
| 3 | **missing** (no call at this site) |

**Outputs (public):**
- `level`: how many KING cutoffs the pair passes: 0 unrelated, 1 = 3rd degree, 2 = 2nd, 3 = 1st, 4 = duplicate / identical twin
- `sites`: how many panel sites were called in both people

**Inside:**
1. Each code becomes two bits, `code = b0 + 2·b1`, and from those four 0/1 flags, exactly one of which is 1: hom-ref `r`, het `h`, hom-alt `a`, missing `m`. A code outside 0–3 can't satisfy the constraints.
2. For every site it adds up:
   - both het: `h1·h2`
   - opposite homozygotes (IBS0): `r1·a2 + a1·r2`
   - each person's het count, only where the other person was called: `h1·(1 − m2)` and `h2·(1 − m1)`
   - sites called in both: `(1 − m1)·(1 − m2)`

   A missing site has `r = h = a = 0`, so it drops out of every count automatically. This matches how KING handles missing genotypes: a site counts only if both people were called there.
3. It refuses to produce a proof if fewer than half the panel sites were called in both people. Without that check, someone could submit an all-missing genome and always come out "unrelated".
4. It compares KING's within-family estimator against each cutoff without dividing:

   φ = (N_hethet − 2·N_IBS0) / (N_het,1 + N_het,2) > C / 10000
   ⇔ 10000·N_hethet > C·(N_het,1 + N_het,2) + 20000·N_IBS0

   with C = 442, 884, 1770, 3540, the same cutoffs as `pedigree_check.py`.

## Results

Both panels use real 1000 Genomes genotypes, with 5% of each person's sites randomly set to missing.

| Panel | Constraints | Matches numpy on test pairs | Setup (once) | Prove one pair | Verify | Proof |
|---|---|---|---|---|---|---|
| 1,000 sites | 12,292 | 13 / 13 | 69 s | < 1 s | < 1 s | 803 bytes |
| 10,000 sites | 120,292 | 13 / 13 | 61 min | 4–5 s | < 1 s | 805 bytes |

Proving key: 9.7 MB for 1,000 sites, 92 MB for 10,000. Proofs at 10,000 sites were run for a parent–child pair (level 3, 8,996 sites called in both) and an unrelated pair (level 0, 9,012 sites); both verify. About 12 constraints per site: 3 for each person's genotype and 6 for the counts.

The 13 test pairs (`make_inputs.py`) are:
- 2 parent–child
- 2 full siblings
- 1 half sibling
- 2 grandparent
- 1 avuncular
- 3 unrelated
- a sample against itself
- one of the 20 relatives the pedigree doesn't list (HG02479 / HG02429)

Each pair's expected answer is computed separately in numpy. The circuit also:
- rejects a genotype code of 4
- rejects an all-missing genome
- rejects a pair with only 499 of 1,000 sites called in both (it accepts 500)
- fails verification if the proof's public output is changed from "1st degree" to "unrelated"

## Files

| File | What it is |
|---|---|
| `kinship.circom` | the circuit (`Genotype` and `Kinship(N, MIN_SITES)` templates) |
| `main_1000.circom`, `main_10000.circom` | the circuit for each panel size, with MIN_SITES = N/2 |
| `make_inputs.py` | exports the panel from `data/genome/autosomes`, writes one input file per test pair plus `expected.tsv` with the numpy answers |
| `check_witness.js` | runs the circuit on every test pair and compares its outputs with `expected.tsv` |
| `prove.sh` | compile, Groth16 setup, prove and verify one pair; prints timings |

## Running it

```
cd zk && npm install                      # circom2 (WebAssembly build of circom 2.2.3), snarkjs 0.7.6, circomlib
cd .. && python3 zk/make_inputs.py --n 1000 --missing 0.05 --out zk/inputs_1000
cd zk && npx circom2 main_1000.circom --r1cs --wasm --O2 -o build
node check_witness.js build/main_1000_js/main_1000.wasm inputs_1000
./prove.sh 1000 inputs_1000/pair00.json
```

`prove.sh` needs a powers-of-tau file in `data/ptau/`: `pot14_final.ptau` for 1,000 sites, `pot17_final.ptau` for 10,000. The public Hermez files were not downloadable (403), so these were generated locally with `snarkjs powersoftau` and a single contribution. **That setup is fine for testing but not secure:** whoever ran it could forge proofs. A real deployment would use a public ceremony file, or a proof system without a trusted setup. Generating them locally took 4 minutes for 2^14 and about an hour for 2^17.

The WebAssembly circom compiler is slow on the 10,000-site circuit (about an hour on a laptop). The native Rust circom should be much faster.

## Not done yet

- **Commitments.** Nothing yet ties the inputs to a genotype each person committed to beforehand, so a prover could feed in made-up genotypes. Next step: each person publishes a hash (e.g. Poseidon or a Merkle root, as in Eric's paper) of their genotype codes, and the circuit checks the inputs against it. Packing 2 bits per site, 10,000 sites fit in about 80 field elements, so hashing them should add only a few thousand constraints.
- **Nova / folding.** The circuit is one site after another, so it fits a folding scheme (Nova): one small step per block of sites, folded together. That would avoid a single large setup.
- **Between-family estimator.** It needs min(N_het,1, N_het,2), which is one extra comparison. The within-family form matched the pedigree just as well (99.95%).
- **Simulated pedigrees** with known relationships (Eric's suggestion), for more than the parent–child and sibling pairs 1000 Genomes can check.
