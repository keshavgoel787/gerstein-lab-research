pragma circom 2.1.0;
include "kinship_commit.circom";

// 10000-site panel: commitments C1, C2 and threshold T are public; refuse pairs
// observed together at fewer than half the sites.
component main {public [C1, C2, T]} = KingCommit(10000, 5000);
