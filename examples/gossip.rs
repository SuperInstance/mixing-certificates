//! Gossip on a ring of 12 agents: how long until everyone's belief
//! is within eps of the average — certified, not eyeballed.
use mixing_certificates::{certify, verify, Chain};

fn main() {
    let n = 12;
    let mut p = vec![vec![0.0; n]; n];
    for i in 0..n {
        p[i][i] = 0.5;
        p[i][(i + 1) % n] = 0.25;
        p[i][(i + n - 1) % n] = 0.25;
    }
    let chain = Chain::new(p).unwrap();
    for eps in [0.25, 0.05, 0.01] {
        let cert = certify(&chain, eps, 256).unwrap();
        let exact = chain.exact_t_mix(eps, 100_000).unwrap();
        println!(
            "eps={eps:<5} certified t_mix <= {:>5}  (exact {exact}, method {:?}, constant {:.4}, verify={})",
            cert.t_mix_bound,
            cert.method,
            cert.constant,
            verify(&chain, &cert)
        );
    }
    println!(
        "commute time across the ring: {:.1} steps",
        chain.commute_time(0, 6).unwrap()
    );
}
