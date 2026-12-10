#!/usr/bin/env python3
"""Build circuit inputs for test pairs from the fixed site panel, with the expected answer.

Exports the fixed panel (results/panel/panel_N.txt) from data/genome/autosomes
to a PLINK 1 .bed once, then for a set of test pairs (one or two of each
pedigree relationship, a sample against itself, and one of the unlisted
relatives) writes zk/inputs/<name>.json with each person's genotype codes:
0 hom-ref, 1 het, 2 hom-alt, 3 missing.

--missing p additionally blanks a random fraction p of each person's sites,
independently, to test the missing-value state.

The expected level and counts are computed here in plain numpy, independently
of the circuit, and written to zk/inputs/expected.tsv.

Usage (from the repo root):
    python3 zk/make_inputs.py --n 1000 --missing 0.05
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from genome_check import read_bed  # noqa: E402
from pedigree_check import read_pedigree, relationship  # noqa: E402

PED = "data/20130606_g1k_3202_samples_ped_population.txt"
CUT = [442, 884, 1770, 3540]   # KING cutoffs x 10000, as in the circuit
LEVEL_NAME = ["unrelated", "3rd", "2nd", "1st", "duplicate"]


def king(g1, g2):
    """Integer KING counts and level, skipping sites missing in either person."""
    both = (g1 != 3) & (g2 != 3)
    hethet = int(np.sum((g1 == 1) & (g2 == 1)))
    ibs0 = int(np.sum(((g1 == 0) & (g2 == 2)) | ((g1 == 2) & (g2 == 0))))
    het = int(np.sum((g1 == 1) & both) + np.sum((g2 == 1) & both))
    level = sum(10000 * hethet > c * het + 20000 * ibs0 for c in CUT)
    return dict(sites=int(both.sum()), hethet=hethet, ibs0=ibs0, het=het,
                phi=(hethet - 2 * ibs0) / het, level=level)


def test_pairs(ped):
    """One or two pairs of each pedigree relationship, within a population."""
    want = {"parent-child": 2, "full sibling": 2, "half sibling": 1, "grandparent": 2,
            "avuncular": 1, "none in pedigree": 3}
    by_pop = {}
    for s, r in ped.items():
        by_pop.setdefault(r["Population"], []).append(s)
    found = {k: [] for k in want}
    for pop in sorted(by_pop):
        ids = sorted(by_pop[pop])
        for i, a in enumerate(ids):
            for b in ids[i + 1:]:
                rel = relationship(a, b, ped)
                if len(found[rel]) < want[rel]:
                    found[rel].append((a, b))
        if all(len(found[k]) == want[k] for k in want):
            break
    pairs = [(rel, a, b) for rel, ps in found.items() for a, b in ps]
    pairs.append(("same sample", "HG00405", "HG00405"))
    pairs.append(("unlisted relative", "HG02479", "HG02429"))
    return pairs


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--n", type=int, default=1000, help="panel size (1000 or 10000)")
    p.add_argument("--missing", type=float, default=0.0, help="fraction of sites to blank per person")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", default="zk/inputs")
    args = p.parse_args()

    prefix = f"data/panel/panel_{args.n}"
    if not os.path.exists(prefix + ".bed"):
        subprocess.run(["plink2", "--pfile", "data/genome/autosomes", "--extract", f"results/panel/panel_{args.n}.txt",
                        "--make-bed", "--threads", "8", "--out", prefix], check=True, stdout=subprocess.DEVNULL)
    samples = [line.split()[1] for line in open(prefix + ".fam")]
    col = {s: i for i, s in enumerate(samples)}
    d = read_bed(prefix, len(samples))            # [sites x samples], -1 = missing
    codes = np.where(d < 0, 3, d).astype(np.int64)
    # read_bed gives A1 dosage; KING is symmetric in which allele is counted, so 0/2 orientation doesn't matter.
    assert codes.shape[0] == args.n, codes.shape

    ped = read_pedigree(PED)
    rng = np.random.default_rng(args.seed)
    os.makedirs(args.out, exist_ok=True)
    rows = []
    for k, (rel, a, b) in enumerate(test_pairs(ped)):
        g1, g2 = codes[:, col[a]].copy(), codes[:, col[b]].copy()
        if args.missing:
            g1[rng.random(args.n) < args.missing] = 3
            g2[rng.random(args.n) < args.missing] = 3
        e = king(g1, g2)
        name = f"pair{k:02d}"
        with open(f"{args.out}/{name}.json", "w") as f:
            json.dump({"g1": g1.tolist(), "g2": g2.tolist()}, f)
        rows.append((name, rel, a, b, e))
        print(f"{name}  {rel:<18} {a} {b}  sites {e['sites']:>5}  phi {e['phi']:+.4f}  "
              f"expected level {e['level']} ({LEVEL_NAME[e['level']]})")
    with open(f"{args.out}/expected.tsv", "w") as f:
        f.write("name\tpedigree\tsample_a\tsample_b\tsites\thethet\tibs0\thet\tphi\tlevel\n")
        for name, rel, a, b, e in rows:
            f.write(f"{name}\t{rel}\t{a}\t{b}\t{e['sites']}\t{e['hethet']}\t{e['ibs0']}\t{e['het']}\t{e['phi']:.5f}\t{e['level']}\n")


if __name__ == "__main__":
    main()
