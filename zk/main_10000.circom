pragma circom 2.1.0;
include "kinship.circom";

// 10000-site panel; refuse pairs observed together at fewer than half the sites.
component main = Kinship(10000, 5000);
