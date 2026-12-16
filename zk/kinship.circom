pragma circom 2.1.0;

// KING kinship check between two genomes, as a zero-knowledge circuit.
//
// Private inputs: one genotype code per panel site for each person.
//   0 = homozygous reference, 1 = heterozygous, 2 = homozygous alternate,
//   3 = missing (no call at this site).
// Public outputs:
//   level = how many KING cutoffs the pair passes:
//           0 unrelated, 1 = 3rd degree, 2 = 2nd, 3 = 1st, 4 = duplicate / twin
//   sites = number of panel sites observed in both people
//
// KING within-family estimator, counted only over sites observed in both:
//   phi = (N_hethet - 2 * N_IBS0) / (N_het,1 + N_het,2)
// "phi > C / 10000" is checked as 10000 * N_hethet > C * (N_het,1 + N_het,2) + 20000 * N_IBS0,
// so the circuit only uses whole numbers and never divides.

include "node_modules/circomlib/circuits/comparators.circom";

// Turn a code 0..3 into four 0/1 flags (exactly one is 1) using two bits:
// code = b0 + 2*b1, so 0 -> r, 1 -> h, 2 -> a, 3 -> m.
template Genotype() {
    signal input code;
    signal output r;   // homozygous reference
    signal output h;   // heterozygous
    signal output a;   // homozygous alternate
    signal output m;   // missing

    signal b0;
    signal b1;
    b0 <-- code & 1;
    b1 <-- (code >> 1) & 1;
    b0 * (b0 - 1) === 0;
    b1 * (b1 - 1) === 0;
    code === b0 + 2 * b1;

    m <== b0 * b1;
    h <== b0 - m;
    a <== b1 - m;
    r <== 1 - b0 - b1 + m;
}

// The four KING counts over two genomes. Also forces every code to be 0..3
// (through Genotype), which the commitment's packing relies on.
template KingCounts(N) {
    signal input g1[N];
    signal input g2[N];
    signal output hethet;   // both heterozygous
    signal output ibs0;     // opposite homozygotes
    signal output het;      // het count of each person, over sites both were called at
    signal output sites;    // sites called in both

    component x[N];
    component y[N];
    signal hh[N];       // both heterozygous
    signal ra[N];       // person 1 hom-ref, person 2 hom-alt
    signal ar[N];       // person 1 hom-alt, person 2 hom-ref
    signal both[N];     // observed in both
    signal het1[N];     // person 1 het, person 2 observed
    signal het2[N];     // person 2 het, person 1 observed

    var HETHET = 0;
    var IBS0 = 0;
    var HET = 0;
    var SITES = 0;
    for (var k = 0; k < N; k++) {
        x[k] = Genotype();
        x[k].code <== g1[k];
        y[k] = Genotype();
        y[k].code <== g2[k];

        // A missing site has h = r = a = 0, so these products already skip it.
        hh[k] <== x[k].h * y[k].h;
        ra[k] <== x[k].r * y[k].a;
        ar[k] <== x[k].a * y[k].r;
        // Het counts only over sites the other person was also called at.
        het1[k] <== x[k].h * (1 - y[k].m);
        het2[k] <== y[k].h * (1 - x[k].m);
        both[k] <== (1 - x[k].m) * (1 - y[k].m);

        HETHET += hh[k];
        IBS0 += ra[k] + ar[k];
        HET += het1[k] + het2[k];
        SITES += both[k];
    }
    hethet <== HETHET;
    ibs0 <== IBS0;
    het <== HET;
    sites <== SITES;
}

template Kinship(N, MIN_SITES) {
    signal input g1[N];
    signal input g2[N];
    signal output level;
    signal output sites;

    component k = KingCounts(N);
    k.g1 <== g1;
    k.g2 <== g2;
    sites <== k.sites;

    // Refuse to answer on too little overlap (otherwise an all-missing genome
    // would always come out "unrelated").
    component enough = LessThan(32);
    enough.in[0] <== MIN_SITES - 1;
    enough.in[1] <== k.sites;
    enough.out === 1;

    // KING cutoffs for 3rd, 2nd, 1st degree and duplicate, times 10000.
    var CUT[4] = [442, 884, 1770, 3540];
    component above[4];
    var L = 0;
    for (var c = 0; c < 4; c++) {
        above[c] = LessThan(64);
        above[c].in[0] <== CUT[c] * k.het + 20000 * k.ibs0;
        above[c].in[1] <== 10000 * k.hethet;
        L += above[c].out;
    }
    level <== L;
}
