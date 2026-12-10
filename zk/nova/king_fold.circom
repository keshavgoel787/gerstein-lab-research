pragma circom 2.1.0;

// KING kinship check as a Nova folding step (Nova-Scotia interface).
// Each step handles one block of B panel sites; the proof folds N/B steps.
//
// Folding state (public, carried from step to step):
//   step_in[0]  counts   hash of the running counts, Poseidon(hethet, ibs0, het, sites, salt);
//                        0 means "nothing counted yet" (the starting state)
//   step_in[1]  sites    sites called in both people so far
//   step_in[2]  level    KING level of the counts so far: 0 unrelated, 1 = 3rd degree,
//                        2 = 2nd, 3 = 1st, 4 = duplicate
//   step_in[3]  acc1     person 1's genotype commitment so far: acc = Poseidon(acc, block)
//   step_in[4]  acc2     person 2's, the same way
//
// Per-step private inputs: both people's genotype codes for the block (0 hom-ref,
// 1 het, 2 hom-alt, 3 missing), the counts before this block, and a salt.
//
// The running counts stay private: only their salted hash is in the state, so a
// verifier learns the final level and number of sites, not phi or the counts.
// After the last step, acc1 and acc2 must equal the commitments each person
// published beforehand; that ties the proof to their real genotypes.

include "poseidon.circom";
include "comparators.circom";
include "../kinship.circom";   // Genotype()

template KingFoldStep(B) {
    signal input step_in[5];
    signal output step_out[5];

    signal input g1[B];
    signal input g2[B];
    signal input prev[4];      // hethet, ibs0, het, sites before this block
    signal input salt;

    // The previous counts must be the ones hashed into the state, or all zero at the start.
    component start = IsZero();
    start.in <== step_in[0];
    component prevHash = Poseidon(5);
    for (var i = 0; i < 4; i++) prevHash.inputs[i] <== prev[i];
    prevHash.inputs[4] <== salt;
    // start = 1: prev must be zero; start = 0: hash must match.
    for (var i = 0; i < 4; i++) start.out * prev[i] === 0;
    (1 - start.out) * (prevHash.out - step_in[0]) === 0;
    prev[3] === step_in[1];

    // Count this block, and pack each person's codes (2 bits each) for the commitment.
    component x[B];
    component y[B];
    signal hethet[B];
    signal ra[B];
    signal ar[B];
    signal het1[B];
    signal het2[B];
    signal both[B];
    var HETHET = prev[0];
    var IBS0 = prev[1];
    var HET = prev[2];
    var SITES = prev[3];
    var PACK1 = 0;
    var PACK2 = 0;
    var W = 1;
    for (var k = 0; k < B; k++) {
        x[k] = Genotype();
        x[k].code <== g1[k];
        y[k] = Genotype();
        y[k].code <== g2[k];
        hethet[k] <== x[k].h * y[k].h;
        ra[k] <== x[k].r * y[k].a;
        ar[k] <== x[k].a * y[k].r;
        het1[k] <== x[k].h * (1 - y[k].m);
        het2[k] <== y[k].h * (1 - x[k].m);
        both[k] <== (1 - x[k].m) * (1 - y[k].m);
        HETHET += hethet[k];
        IBS0 += ra[k] + ar[k];
        HET += het1[k] + het2[k];
        SITES += both[k];
        PACK1 += g1[k] * W;
        PACK2 += g2[k] * W;
        W *= 4;
    }

    component newHash = Poseidon(5);
    newHash.inputs[0] <== HETHET;
    newHash.inputs[1] <== IBS0;
    newHash.inputs[2] <== HET;
    newHash.inputs[3] <== SITES;
    newHash.inputs[4] <== salt;

    // KING level of the counts so far (same cutoffs as kinship.circom).
    var CUT[4] = [442, 884, 1770, 3540];
    component above[4];
    var L = 0;
    for (var c = 0; c < 4; c++) {
        above[c] = LessThan(64);
        above[c].in[0] <== CUT[c] * HET + 20000 * IBS0;
        above[c].in[1] <== 10000 * HETHET;
        L += above[c].out;
    }

    component c1 = Poseidon(2);
    c1.inputs[0] <== step_in[3];
    c1.inputs[1] <== PACK1;
    component c2 = Poseidon(2);
    c2.inputs[0] <== step_in[4];
    c2.inputs[1] <== PACK2;

    step_out[0] <== newHash.out;
    step_out[1] <== SITES;
    step_out[2] <== L;
    step_out[3] <== c1.out;
    step_out[4] <== c2.out;
}

// 100 sites per step: 2 bits x 100 = 200 bits, fits one BN254 field element.
component main { public [step_in] } = KingFoldStep(100);
