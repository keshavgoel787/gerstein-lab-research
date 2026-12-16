pragma circom 2.1.0;

// KING check tied to published genotype commitments.
//
// Proves: "I know the genotypes behind the public commitments C1 and C2, and
// their KING kinship coefficient is greater than the public threshold T."
//
//   private: g1[N], g2[N]   genotype codes on the fixed panel (0 hom-ref, 1 het,
//                           2 hom-alt, 3 missing)
//            salt1, salt2   each person's random commitment salt
//   public:  C1, C2         each person's commitment, published beforehand
//            T              threshold on phi, times 10000 (442 = 3rd degree or closer)
//   output:  related        1 if phi > T / 10000, else 0
//            sites          sites called in both (must be at least MIN_SITES)
//
// Commitment (GenomeCommit): pack the codes 2 bits each, 125 sites per field
// element, then hash the packed elements with Poseidon, starting from the salt:
//   h = salt;  for each group of 15 packed elements:  h = Poseidon(h, e_1..e_15)
//   C = h
// The salt makes the commitment hiding: without it, anyone with a guess at a
// person's genome could hash the guess and compare it to their commitment.

include "kinship.circom";
include "node_modules/circomlib/circuits/poseidon.circom";
include "node_modules/circomlib/circuits/bitify.circom";

// Poseidon commitment to N genotype codes. The codes must already be
// constrained to 0..3 (KingCounts does this), so 125 codes x 2 bits = 250 bits
// fit in one field element without wrapping and the packing is one-to-one.
template GenomeCommit(N) {
    var PER = 125;          // sites per packed element
    var RATE = 15;          // packed elements per Poseidon call (plus the chain value)
    assert(N % PER == 0);
    var E = N \ PER;
    var CALLS = (E + RATE - 1) \ RATE;

    signal input g[N];
    signal input salt;
    signal output c;

    signal e[E];
    for (var j = 0; j < E; j++) {
        var acc = 0;
        var w = 1;
        for (var k = 0; k < PER; k++) {
            acc += g[PER * j + k] * w;
            w *= 4;
        }
        e[j] <== acc;
    }

    component h[CALLS];
    for (var i = 0; i < CALLS; i++) {
        h[i] = Poseidon(RATE + 1);
        h[i].inputs[0] <== i == 0 ? salt : h[i - 1].out;
        for (var k = 0; k < RATE; k++) {
            var j = RATE * i + k;
            h[i].inputs[k + 1] <== j < E ? e[j] : 0;   // the last group is padded with zeros
        }
    }
    c <== h[CALLS - 1].out;
}

template KingCommit(N, MIN_SITES) {
    signal input g1[N];
    signal input g2[N];
    signal input salt1;
    signal input salt2;
    signal input C1;
    signal input C2;
    signal input T;
    signal output related;
    signal output sites;

    component k = KingCounts(N);
    k.g1 <== g1;
    k.g2 <== g2;
    sites <== k.sites;

    // The genotypes used for KING are the ones behind the published commitments.
    component c1 = GenomeCommit(N);
    c1.g <== g1;
    c1.salt <== salt1;
    c1.c === C1;
    component c2 = GenomeCommit(N);
    c2.g <== g2;
    c2.salt <== salt2;
    c2.c === C2;

    // Too little overlap: refuse (otherwise an all-missing genome always passes as unrelated).
    component enough = LessThan(32);
    enough.in[0] <== MIN_SITES - 1;
    enough.in[1] <== k.sites;
    enough.out === 1;

    // T must be a sensible threshold (0 <= T < 16384, i.e. phi below 1.64),
    // so the comparison below can't overflow.
    component tBits = Num2Bits(14);
    tBits.in <== T;

    // phi > T / 10000  <=>  10000 * hethet > T * het + 20000 * ibs0   (whole numbers, no division)
    signal tHet;
    tHet <== T * k.het;
    component above = LessThan(64);
    above.in[0] <== tHet + 20000 * k.ibs0;
    above.in[1] <== 10000 * k.hethet;
    related <== above.out;
}
