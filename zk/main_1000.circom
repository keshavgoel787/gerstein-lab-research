pragma circom 2.1.0;
include "kinship.circom";

// 1000-site panel; refuse pairs observed together at fewer than half the sites.
component main = Kinship(1000, 500);
