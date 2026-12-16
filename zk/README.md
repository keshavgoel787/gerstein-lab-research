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

Both panels use real 1000 Genomes genotypes, with 5% of each person's sites randomly set to missing. The panels are drawn from all 22 autosomes. The numpy match was rerun after the 22-chromosome panel replaced the earlier 20-chromosome one; the timings and the rejection tests below are from the 20-chromosome panel, and the circuit itself did not change.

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

## Tied to published commitments (`kinship_commit.circom`)

Following Eric's write-up (Dec 10), this version adds the commitment check to the same circuit, so a proof now says:

> "I know the genotypes behind the published commitments C1 and C2, and their KING coefficient is greater than T."

```
circuit:  KING(g1, g2) > T
          hash(pack(g1), salt1) == C1
          hash(pack(g2), salt2) == C2
```

- **Public:** C1 and C2 (each published by its owner beforehand) and the threshold T (φ × 10000, e.g. 442 = 3rd degree or closer).
- **Private:** both genomes and both salts.
- **Output:** `related` (1 if φ > T, else 0) and `sites`. Unlike the first version, this reveals one bit about relatedness, not the degree.
- **pack:** each code is 2 bits, so 125 sites fill one field element (250 bits). The codes are already forced to be 0–3, so the packing is one-to-one. That gives 80 elements for 10,000 sites.
- **hash:** Poseidon over the packed elements, 15 per call, chained and starting from the salt: `h = salt; h = Poseidon(h, e1..e15)` for each group of 15 elements, with the last group padded with zeros; `C = h`.
- **The salt** is a random private number per person. It makes the commitment hiding: without it, anyone with a guess at someone's genome (a relative's genome, for example) could hash the guess and compare it with the public commitment.
- **One circuit, no folding.** Folding is only needed for the database version, where one query is compared against every committed genome (see "Next" below).

**Results** (5% of sites missing, 22-chromosome panel, laptop):

| Panel | Constraints | Added by the commitments | Matches plain computation | Setup (once) | Prove | Verify | Proof |
|---|---|---|---|---|---|---|---|
| 1,000 sites | 13,288 | +996 | 52 / 52 | 32 s | 1 s | < 1 s | 804 bytes |
| 10,000 sites | 127,360 | +7,068 | 52 / 52 | 102 s | 3 s | 1 s | 808 bytes |

52 runs = 13 test pairs × 4 thresholds (T = 442, 884, 1770, 3540). Each run's `related` bit and site count match a plain JavaScript computation, and the commitments are computed outside the circuit, so the circuit's hash agrees with an independent implementation. It still fits the existing 2^17 powers-of-tau file.

**Cheating attempts** (`check_commit.js`), all rejected at both panel sizes:
- swapping person 1's genome for someone else's
- changing one site of person 1's genome
- using the wrong salt
- swapping C1 for C2
- a genotype code of 4
- an out-of-range threshold (T = 20000)

In addition, a real proof fails verification if its public `related` bit, C1 or T is changed.

**Next** (Eric's goal): "every entry in a committed database was compared to a query genotype, and the reported list is the only set that scores at least T". That needs this proof for each database entry, with each entry's commitment folded into the root of the database, as in uni-id.

## Files

| File | What it is |
|---|---|
| `kinship.circom` | the circuit (`Genotype` and `Kinship(N, MIN_SITES)` templates) |
| `main_1000.circom`, `main_10000.circom` | the circuit for each panel size, with MIN_SITES = N/2 |
| `make_inputs.py` | exports the panel from `data/genome/autosomes`, writes one input file per test pair plus `expected.tsv` with the numpy answers |
| `check_witness.js` | runs the circuit on every test pair and compares its outputs with `expected.tsv` |
| `prove.sh` | compile, Groth16 setup, prove and verify one pair; prints timings |
| `kinship_commit.circom` | the committed version: `GenomeCommit(N)` (pack + Poseidon) and `KingCommit(N, MIN_SITES)` |
| `main_commit_1000.circom`, `main_commit_10000.circom` | the committed circuit for each panel size; C1, C2 and T public |
| `check_commit.js` | runs the committed circuit on every pair at 4 thresholds, then the cheating attempts; writes `commit_N/pair00.json` for `prove.sh` |

## Running it

```
cd zk && npm install                      # circom2 (WebAssembly build of circom 2.2.3), snarkjs 0.7.6, circomlib
cd .. && python3 zk/make_inputs.py --n 1000 --missing 0.05 --out zk/inputs_1000
cd zk && npx circom2 main_1000.circom --r1cs --wasm --O2 -o build
node check_witness.js build/main_1000_js/main_1000.wasm inputs_1000
./prove.sh 1000 inputs_1000/pair00.json

# committed version
circom main_commit_1000.circom --r1cs --wasm --O2 -o build    # or npx circom2
node check_commit.js build/main_commit_1000_js/main_commit_1000.wasm inputs_1000
CIRCUIT=main_commit ./prove.sh 1000 commit_1000/pair00.json
```

`prove.sh` needs a powers-of-tau file in `data/ptau/`: `pot14_final.ptau` for 1,000 sites, `pot17_final.ptau` for 10,000. The public Hermez files were not downloadable (403), so these were generated locally with `snarkjs powersoftau` and a single contribution. **That setup is fine for testing but not secure:** whoever ran it could forge proofs. A real deployment would use a public ceremony file, or a proof system without a trusted setup. Generating them locally took 4 minutes for 2^14 and about an hour for 2^17.

The WebAssembly circom compiler is slow on the 10,000-site circuit (about an hour on a laptop). The native compiler takes 2 minutes: `cargo install --locked --git https://github.com/iden3/circom.git --tag v2.2.3 circom`. `prove.sh` uses it when it's installed.

## Nova folding version (`nova/`)

*Parked for now.* In the Dec 10 meeting we agreed folding isn't needed for comparing two genomes: the single committed circuit above does it. Folding comes back at the database stage. This version is kept for reference.

The same KING check, folded with Nova via [Nova-Scotia](https://github.com/nalinbhardwaj/Nova-Scotia). It uses the same toolchain as the all-variants proof in Eric's [uni-id](https://github.com/gersteinlab/uni-id/tree/main/zk), and `king_fold.rs` is modelled on his `uniid_fold.rs`. Each fold step handles a block of 100 sites, so the 10,000-site panel takes 100 steps. **There's no trusted setup.**

**Folding state** (public, five numbers): `[counts hash, sites, level, acc1, acc2]`

- **counts hash:** Poseidon(hethet, ibs0, het, sites, salt). The running counts stay private; each step checks the previous counts against this hash, then updates them. The salt is random and stays private, so nobody can guess the counts from the hash.
- **sites, level:** the number of sites called in both people, and the KING level so far. After the last step, these are the answer.
- **acc1, acc2:** each person's **genotype commitment**: start at 0, then `acc = Poseidon(acc, block)` for each block of 100 sites, with the codes packed 2 bits each. This is the same running-hash pattern as `C_LP` in uni-id. Each person publishes their commitment beforehand, and the verifier checks the final `acc1`/`acc2` against them. That stops a prover from feeding in made-up genotypes.

**The verifier checks** that the proof verifies, that both commitments match, and that at least half the panel was called in both people. It learns the level and the number of sites, but not φ, the counts, or any genotype.

**Results** (10,000-site panel, 5% missing, laptop):

| | |
|---|---|
| Constraints per step | 2,589 for the KING step; 14,135 including Nova's own verifier circuit |
| Public parameters | 13 s, once per circuit |
| Folding 100 steps | 25–28 s (about 0.26 s per step) |
| Compressing to a final SNARK | 2 s |
| Verifying the compressed proof | 0.1 s |
| Proof size | about 31 KB as JSON (vs. 0.8 KB for Groth16, but no trusted setup) |

| Test | Result |
|---|---|
| All 13 test pairs (`nova/run_all.sh`, output in `nova/results_10000.txt`) | each proves, verifies, and gives the same level and site count as numpy: 1st degree for the 4 parent–child and sibling pairs and the unlisted relative, 2nd for the half sibling, grandparents and avuncular pair, unrelated for the 3 unrelated pairs, duplicate for the sample against itself |
| Published commitment for person 1 swapped for someone else's | rejected: commitment does not match |
| Running counts reset to 0 halfway through | rejected: the folded proof doesn't verify |

**Running it:**

```
# once: Rust (rustup), and Nova-Scotia next to this repo
git clone https://github.com/nalinbhardwaj/Nova-Scotia.git ~/Code/Nova-Scotia
cp nova/king_fold.rs ~/Code/Nova-Scotia/examples/

cd zk
npx circom2 nova/king_fold.circom --r1cs --wasm --O2 -l node_modules/circomlib/circuits -o nova/build
node nova/build_fold_inputs.js inputs_10000/pair00.json nova/build/pair00_fold.json   # one pair, or:
# ./nova/run_all.sh inputs_10000   (every pair, after cargo build --release --example king_fold)
cd ~/Code/Nova-Scotia && cargo run --release --example king_fold -- \
  ~/Code/kinship/zk/nova/build/king_fold.r1cs ~/Code/kinship/zk/nova/build/king_fold_js/king_fold.wasm \
  ~/Code/kinship/zk/nova/build/pair00_fold.json
```

**Open question for Eric:** uni-id's `C_LP` commits to *which* common variants a person carries, with leaf = Poseidon(chrom, pos, ref, alt), but not whether they're heterozygous or homozygous. KING needs that difference, so this prototype uses its own per-person commitment to panel genotypes. To tie the two together, either the genotype goes into the uni-id leaf, or the circuit also proves that the panel commitment agrees with `C_LP`.

## Not done yet

- **Between-family estimator.** It needs min(N_het,1, N_het,2), which is one extra comparison. The within-family form matched the pedigree just as well (99.95%).
- **Simulated pedigrees** with known relationships (Eric's suggestion), for more than the parent–child and sibling pairs 1000 Genomes can check.
