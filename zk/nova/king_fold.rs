// KING kinship proof with Nova folding (Nova-Scotia, BN254/Grumpkin).
//
// Place in Nova-Scotia/examples/ and run:
//   cargo run --release --example king_fold -- <king_fold.r1cs> <king_fold.wasm> <pairNN_fold.json>
//
// z_0 = [0, 0, 0, 0, 0] = [counts hash, sites, level, acc1, acc2]. Each step counts
// one block of sites. After the last step the verifier checks:
//   acc1, acc2  equal the two people's published genotype commitments
//   sites       at least half the panel was called in both people
// and reads off the KING level. The counts and phi stay hidden.
// Modelled on uniid_fold.rs from gersteinlab/uni-id.

use std::{collections::HashMap, fs, path::PathBuf, time::Instant};

use ff::PrimeField;
use nova_scotia::{
    circom::reader::load_r1cs, create_public_params, create_recursive_circuit, FileLocation, F, S,
};
use nova_snark::{provider, CompressedSNARK, PublicParams};
use serde_json::Value;

type G1 = provider::bn256_grumpkin::bn256::Point;
type G2 = provider::bn256_grumpkin::grumpkin::Point;

const LEVEL_NAME: [&str; 5] = ["unrelated", "3rd degree", "2nd degree", "1st degree", "duplicate"];

fn fe(s: &str) -> F<G1> {
    F::<G1>::from_str_vartime(s).expect("bad field element")
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: king_fold <r1cs> <wasm> <pair_fold.json>");
        std::process::exit(1);
    }
    let v: Value = serde_json::from_str(&fs::read_to_string(&args[3]).unwrap()).unwrap();
    let steps = v["steps"].as_array().unwrap();
    let n = steps.len();
    let block = v["block"].as_u64().unwrap();
    println!("{} steps of {} sites", n, block);

    let private_inputs: Vec<HashMap<String, Value>> = steps
        .iter()
        .map(|s| {
            ["g1", "g2", "prev", "salt"]
                .iter()
                .map(|k| (k.to_string(), s[*k].clone()))
                .collect()
        })
        .collect();

    let z0 = vec![F::<G1>::from(0); 5];
    let z0_secondary = [F::<G2>::from(0)];
    let r1cs = load_r1cs::<G1, G2>(&FileLocation::PathBuf(PathBuf::from(&args[1])));

    let t = Instant::now();
    let pp: PublicParams<G1, G2, _, _> = create_public_params(r1cs.clone());
    println!("public params {:.1} s; constraints/step: primary {} secondary {}",
             t.elapsed().as_secs_f64(), pp.num_constraints().0, pp.num_constraints().1);

    let t = Instant::now();
    let recursive_snark = create_recursive_circuit(
        FileLocation::PathBuf(PathBuf::from(&args[2])),
        r1cs.clone(),
        private_inputs,
        z0.clone(),
        &pp,
    )
    .unwrap();
    let fold_s = t.elapsed().as_secs_f64();
    println!("fold {:.1} s ({:.3} s/step)", fold_s, fold_s / n as f64);

    let t = Instant::now();
    let (z, _) = recursive_snark.verify(&pp, n, &z0, &z0_secondary).expect("recursive verify failed");
    println!("recursive verify {:.3} s", t.elapsed().as_secs_f64());

    // What a verifier checks on the final state.
    assert!(z[3] == fe(v["commit1"].as_str().unwrap()), "person 1's commitment does not match");
    assert!(z[4] == fe(v["commit2"].as_str().unwrap()), "person 2's commitment does not match");
    let panel = n as u64 * block;
    let sites = (0..=panel).find(|&k| z[1] == F::<G1>::from(k)).expect("sites out of range");
    assert!(2 * sites >= panel, "fewer than half the panel sites called in both people");
    let level = (0..5usize).find(|&k| z[2] == F::<G1>::from(k as u64)).expect("level out of range");
    println!("commitments match; sites called in both {}; KING level {} ({})",
             sites, level, LEVEL_NAME[level]);
    let expected = &v["expected"];
    assert_eq!(level as u64, expected["level"].as_u64().unwrap(), "level differs from the plain computation");
    assert_eq!(sites.to_string(), expected["sites"].as_str().unwrap(), "sites differ from the plain computation");
    println!("matches the plain computation (phi {:.4})", expected["phi"].as_f64().unwrap());

    let t = Instant::now();
    let (pk, vk) = CompressedSNARK::<_, _, _, _, S<G1>, S<G2>>::setup(&pp).unwrap();
    println!("compressed SNARK setup {:.1} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let compressed = CompressedSNARK::<_, _, _, _, S<G1>, S<G2>>::prove(&pp, &pk, &recursive_snark).unwrap();
    println!("compress prove {:.1} s", t.elapsed().as_secs_f64());
    let size = serde_json::to_vec(&compressed).map(|b| b.len()).unwrap_or(0);
    let t = Instant::now();
    let ok = compressed.verify(&vk, n, z0.clone(), z0_secondary.to_vec()).is_ok();
    println!("compressed verify {:.3} s: {}; proof {} bytes as JSON", t.elapsed().as_secs_f64(), ok, size);
    assert!(ok);
}
