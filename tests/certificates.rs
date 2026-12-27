use mixing_certificates::{certify, verify, Chain};

fn approx(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a} != {b}");
}

#[test]
fn two_state_certificate_bounds_exact() {
    let c = Chain::new(vec![vec![0.9, 0.1], vec![0.1, 0.9]]).unwrap();
    approx(c.stationary().unwrap()[0], 0.5, 1e-12);
    assert_eq!(c.exact_t_mix(0.01, 200), Some(18));
    let cert = certify(&c, 0.01, 64).unwrap();
    assert!(cert.t_mix_bound >= 18, "bound below exact: {cert:?}");
    assert!(c.exact_tv(cert.t_mix_bound) <= 0.01);
    assert!(verify(&c, &cert));
}

#[test]
fn complete_graph_mixes_in_one_step() {
    let n = 5;
    let c = Chain::new(vec![vec![1.0 / n as f64; n]; n]).unwrap();
    approx(c.doeblin_epsilon(1), 1.0, 1e-12);
    approx(c.dobrushin(), 0.0, 1e-12);
    let cert = certify(&c, 0.001, 8).unwrap();
    assert_eq!(cert.t_mix_bound, 1);
    approx(c.exact_tv(1), 0.0, 1e-12);
}

#[test]
fn periodic_chain_refused_lazy_chain_certified() {
    let flip = Chain::new(vec![vec![0.0, 1.0], vec![1.0, 0.0]]).unwrap();
    let err = certify(&flip, 0.25, 32).unwrap_err();
    approx(err.best_doeblin_epsilon, 0.0, 1e-12);
    assert_eq!(flip.exact_t_mix(0.25, 100), None);
    // The lazy flip is a different chain, and it does mix.
    let lazy = flip.lazy();
    let cert = certify(&lazy, 0.01, 32).unwrap();
    assert!(lazy.exact_tv(cert.t_mix_bound) <= 0.01);
}

#[test]
fn reducible_chain_refused() {
    // Two closed classes: no unique stationary distribution.
    let c = Chain::new(vec![
        vec![1.0, 0.0, 0.0],
        vec![0.0, 0.5, 0.5],
        vec![0.0, 0.5, 0.5],
    ])
    .unwrap();
    assert!(certify(&c, 0.1, 16).is_err());
    assert!(c.hitting_times(0).is_none() || c.hitting_times(0).unwrap()[1].is_nan());
}

#[test]
fn cycle_lazy_certificate_valid_against_exact() {
    // Lazy random walk on a 10-cycle: certificate must upper-bound
    // the exact mixing time and verify independently.
    let n = 10;
    let mut p = vec![vec![0.0; n]; n];
    for i in 0..n {
        p[i][i] = 0.5;
        p[i][(i + 1) % n] = 0.25;
        p[i][(i + n - 1) % n] = 0.25;
    }
    let c = Chain::new(p).unwrap();
    let exact = c.exact_t_mix(0.05, 5000).unwrap();
    let cert = certify(&c, 0.05, 128).unwrap();
    assert!(
        cert.t_mix_bound >= exact,
        "cert {} < exact {exact}",
        cert.t_mix_bound
    );
    assert!(verify(&c, &cert));
    println!(
        "10-cycle lazy: exact t_mix(0.05)={exact}, certified {}",
        cert.t_mix_bound
    );
}

#[test]
fn hitting_and_commute_times_known_values() {
    // Simple symmetric walk on {0,1,2} with absorbing-style
    // reflection at ends via self-loop 0.5.
    let c = Chain::new(vec![
        vec![0.5, 0.5, 0.0],
        vec![0.5, 0.0, 0.5],
        vec![0.0, 0.5, 0.5],
    ])
    .unwrap();
    let h = c.hitting_times(2).unwrap();
    approx(h[2], 0.0, 1e-12);
    // h1 = 1 + 0.5 h0 ; h0 = 1 + 0.5 h0 + 0.5 h1  =>  h0 = 2 + h1,
    // h1 = 1 + 0.5(2+h1) => h1 = 4, h0 = 6.
    approx(h[1], 4.0, 1e-9);
    approx(h[0], 6.0, 1e-9);
    approx(c.commute_time(0, 2).unwrap(), 12.0, 1e-9);
    // Stationary: pi0 = pi1 (from pi0 = .5 pi0 + .5 pi1) and
    // pi2 = pi1, so pi is uniform.
    let pi = c.stationary().unwrap();
    for x in &pi {
        approx(*x, 1.0 / 3.0, 1e-12);
    }
}

#[test]
fn invalid_chains_rejected() {
    assert!(Chain::new(vec![vec![0.5, 0.6], vec![0.5, 0.5]]).is_err());
    assert!(Chain::new(vec![vec![1.5, -0.5], vec![0.5, 0.5]]).is_err());
    assert!(Chain::new(vec![]).is_err());
}

#[test]
fn tampered_certificate_fails_verify() {
    let c = Chain::new(vec![vec![0.9, 0.1], vec![0.1, 0.9]]).unwrap();
    let mut cert = certify(&c, 0.01, 64).unwrap();
    cert.t_mix_bound = 2; // claim it mixes far faster than it does
    assert!(!verify(&c, &cert));
}
