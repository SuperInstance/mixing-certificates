# mixing-certificates

**Certify a mixing-time bound with honest constants — or honestly
refuse.** Doeblin minorization, Dobrushin contraction, exact TV
curves, stationary distributions and hitting times for finite
Markov chains.

```toml
[dependencies]
mixing-certificates = "0.1"
```

## Why this exists

Estimation is crowded; certification is empty. You can simulate a
chain and watch it settle, but "it looked converged" is not a bound,
and the constants in textbook `O(log(1/ε))` statements are where
honesty goes to die. The 2026-12-27 SuperInstance scouting report
(`synergy-brainstorming/SCOUTING.md`) found `markov-chain-mixing`,
`doeblin` and `hitting-time` at zero crates in Rust. This crate
emits checkable claims: a bound, the method, and the constant —
recomputable by any sceptic from the matrix alone via `verify`.

## Quick start

```rust
use mixing_certificates::{certify, verify, Chain};

let chain = Chain::new(vec![vec![0.9, 0.1], vec![0.1, 0.9]]).unwrap();
let cert = certify(&chain, 0.01, 64).unwrap();
assert!(cert.t_mix_bound >= 18); // exact t_mix(0.01) = 18
assert!(chain.exact_tv(cert.t_mix_bound) <= 0.01);
assert!(verify(&chain, &cert));

// The periodic flip never mixes, and the crate says so:
let flip = Chain::new(vec![vec![0.0, 1.0], vec![1.0, 0.0]]).unwrap();
assert!(certify(&flip, 0.25, 64).is_err());
```

## The three routes

- **Doeblin minorization.** `ε_m = Σ_j min_i P^m(i,j)` is the
  largest constant with `P^m(x,·) ≥ ε·ν(·)` for all starts `x`.
  TV to stationarity contracts by `(1−ε)` every `m` steps
  (Levin–Peres–Wilmer §4). Lags `1..=max_lag` are searched; the
  tightest bound wins.
- **Dobrushin contraction.** `δ = max_{x,y} TV(P(x,·), P(y,·))`;
  TV contracts by `δ` per step, so `d(t) ≤ δ^t`.
- **Exact TV.** `exact_tv(t) = max_x TV(P^t(x,·), π)` and
  `exact_t_mix` — ground truth for small chains, and the standard
  the certificates are tested against (a certificate below the
  exact mixing time fails the test suite).

Also: `stationary()` (linear solve; `None` when no unique
stationary distribution exists), `hitting_times()` /
`commute_time()` (linear solves; `None` when the target is
unreachable — infinite, reported as such), and `lazy()` — the
standard aperiodic fix, offered as an explicitly different chain
rather than smuggled into a bound for the original.

## The refusal is the product

`certify` returns `CannotCertify` with the best Doeblin ε seen and
the Dobrushin δ when no bound follows: periodic chains, reducible
chains, minorization too weak at the searched lags. A tool that
always returns a number is estimating; a tool that can refuse is
certifying.

## Honest limitations

- Dense matrices: built for certification of small/medium chains
  (state spaces where `P^m` is feasible), not sparse simulation at
  scale. `power` is dense repeated squaring.
- Doeblin/Dobrushin bounds are sufficient, not necessary: a chain
  can mix well while both constants are weak (the gap to exact
  `t_mix` is printed in the example — judge it yourself). Spectral
  bounds are the complementary route; see `spectral-gap-cert`.
- Floating point: constants are computed in `f64` with validation
  tolerance `1e-9`; certificates verify to the same tolerance.
  This is numerical certification, not interval-arithmetic proof.

## Not this? Look next

- Need graph spectral gap / Cheeger certificate? Use [spectral-gap-cert](https://github.com/SuperInstance/spectral-gap-cert) (exact conductance n≤24) or [certified-spectral-gap](https://github.com/SuperInstance/certified-spectral-gap) (residual λ₂ enclosure). This crate certifies Markov-chain mixing time (Doeblin/Dobrushin/exact TV) or honestly refuses (`CannotCertify` is a first-class answer).
- Sparse simulation at scale? Dense matrices, P^m feasible sizes only. Bounds are sufficient not necessary: weak constants ≠ slow mixing. f64 with 1e-9 tolerance — numerical certification, not interval proof.

## Goes with

Recipe: transition matrix → `Chain` → `certify` → `MixingCertificate` anyone re-checks with `verify(chain, cert)`; spectral route via [spectral-gap-cert](https://github.com/SuperInstance/spectral-gap-cert) λ₂ enclosure complements Doeblin/Dobrushin. Diffusion mixing priced in [conservation-core](https://github.com/SuperInstance/conservation-core) is the same question for graph walks.

## Help improve / expand

- Sparse chain support preserving verify-by-recomputation: state state-space ceiling measured, not claimed.
- Interval-arithmetic constants: tolerance must shrink or be stated; certificates verify to stated tolerance.
- A certificate `verify` accepts but whose TV curve exceeds the bound falsifies it — submit the chain.

## Where this fits

The dynamics member of the certificate-and-honesty family:
`spectral-gap-cert` certifies graph expansion, `manski-bounds`
bounds identification, `proof-carrying-generation` certifies
generated traces, `escrow-crdt`/`linear-budget` conserve budgets.
Fleet gossip, MCMC diagnostics and agent-belief averaging are the
intended consumers: anywhere "it converged" currently rests on
eyeballing.

Zero dependencies. MIT. `cargo run --example gossip` certifies
belief-averaging on a 12-agent ring against exact mixing times.
