//! Mixing certificates for Markov chains: certify a mixing-time
//! bound with honest constants, or honestly refuse.
//!
//! Software that *estimates* mixing (run it, watch it settle) is
//! everywhere. Software that *certifies* it — a checkable bound
//! `t_mix(ε) ≤ T` derived from the transition matrix, with the
//! constants in the open, and a refusal when no such bound follows
//! — was not in the Rust ecosystem (SuperInstance scouting report,
//! 2026-12-27: `markov-chain-mixing`, `doeblin`, `hitting-time` all
//! zero crates).
//!
//! Three classical routes, each emitting a [`MixingCertificate`]
//! naming its method and constants:
//!
//! * **Doeblin minorization.** If `P^m(x, ·) ≥ ε·ν(·)` for all
//!   starting states `x`, then total variation to stationarity
//!   contracts by `(1−ε)` every `m` steps. The largest such `ε` is
//!   `Σ_j min_i P^m(i, j)`, computed exactly; `m` is searched.
//! * **Dobrushin contraction.** `δ(P) = max_{x,y} TV(P(x,·), P(y,·))`
//!   contracts TV every step: `d(t) ≤ δ^t`.
//! * **Exact TV curve.** For small chains, `max_x TV(P^t(x,·), π)`
//!   computed directly — the ground truth the certificates are
//!   checked against, and itself a certificate for the `t` where
//!   it crosses `ε`.
//!
//! Plus exact stationary distributions and expected hitting/commute
//! times via linear solves, because a mixing claim usually travels
//! with "mixing to *what*, hitting *when*".
//!
//! A periodic chain (e.g. the two-state flip) gets
//! [`CannotCertify`], not a number. That refusal is the product.
//!
//! # Example
//!
//! ```
//! use mixing_certificates::{certify, Chain};
//!
//! // Two-state chain, stay-probability 0.9.
//! let chain = Chain::new(vec![vec![0.9, 0.1], vec![0.1, 0.9]]).unwrap();
//! let cert = certify(&chain, 0.01, 64).unwrap();
//! // Exact t_mix(0.01) is 18 (0.8^t / 2 <= 0.01); the certificate
//! // must be an upper bound, and a reasonably tight one.
//! assert!(cert.t_mix_bound >= 18 && cert.t_mix_bound <= 64);
//! assert!(chain.exact_tv(cert.t_mix_bound) <= 0.01);
//!
//! // The periodic flip cannot be certified: it never mixes.
//! let flip = Chain::new(vec![vec![0.0, 1.0], vec![1.0, 0.0]]).unwrap();
//! assert!(certify(&flip, 0.25, 64).is_err());
//! ```
#![doc = include_str!("../README.md")]
#![forbid(unsafe_code)]

use std::fmt;

/// A finite Markov chain: row-stochastic transition matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct Chain {
    p: Vec<Vec<f64>>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ChainError {
    Empty,
    NotSquare,
    NegativeEntry { i: usize, j: usize, v: f64 },
    RowNotStochastic { i: usize, sum: f64 },
    NonFinite,
}

impl fmt::Display for ChainError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChainError::Empty => write!(f, "chain has no states"),
            ChainError::NotSquare => write!(f, "transition matrix is not square"),
            ChainError::NegativeEntry { i, j, v } => {
                write!(f, "negative entry P[{i}][{j}] = {v}")
            }
            ChainError::RowNotStochastic { i, sum } => {
                write!(f, "row {i} sums to {sum}, not 1")
            }
            ChainError::NonFinite => write!(f, "non-finite entry"),
        }
    }
}
impl std::error::Error for ChainError {}

const TOL: f64 = 1e-9;

impl Chain {
    /// Validate and wrap a transition matrix. Rows must be
    /// non-negative and sum to 1 within `1e-9`.
    pub fn new(p: Vec<Vec<f64>>) -> Result<Chain, ChainError> {
        if p.is_empty() {
            return Err(ChainError::Empty);
        }
        let n = p.len();
        for (i, row) in p.iter().enumerate() {
            if row.len() != n {
                return Err(ChainError::NotSquare);
            }
            let mut sum = 0.0;
            for (j, &v) in row.iter().enumerate() {
                if !v.is_finite() {
                    return Err(ChainError::NonFinite);
                }
                if v < -TOL {
                    return Err(ChainError::NegativeEntry { i, j, v });
                }
                sum += v;
            }
            if (sum - 1.0).abs() > 1e-9 {
                return Err(ChainError::RowNotStochastic { i, sum });
            }
        }
        Ok(Chain { p })
    }

    pub fn n(&self) -> usize {
        self.p.len()
    }
    pub fn matrix(&self) -> &[Vec<f64>] {
        &self.p
    }

    /// The lazy version `(I + P)/2`: same stationary distribution,
    /// aperiodic whenever the original is irreducible. Mixing bounds
    /// for the lazy chain are the standard honest fix for periodic
    /// chains — stated as a different chain, not smuggled in.
    pub fn lazy(&self) -> Chain {
        let n = self.n();
        let mut q = self.p.clone();
        for i in 0..n {
            for j in 0..n {
                q[i][j] *= 0.5;
            }
            q[i][i] += 0.5;
        }
        Chain { p: q }
    }

    /// `P^t` by repeated squaring/multiplication (dense; small
    /// chains — this is a certification tool, not a simulator).
    pub fn power(&self, t: usize) -> Vec<Vec<f64>> {
        let n = self.n();
        let mut result = identity(n);
        let mut base = self.p.clone();
        let mut e = t;
        while e > 0 {
            if e & 1 == 1 {
                result = matmul(&result, &base);
            }
            e >>= 1;
            if e > 0 {
                base = matmul(&base, &base);
            }
        }
        result
    }

    /// Stationary distribution by linear solve (`πP = π`, `Σπ = 1`),
    /// replacing one equation with normalization. `None` if the
    /// system is singular (e.g. multiple closed classes — then
    /// "the" stationary distribution does not exist and we say so).
    pub fn stationary(&self) -> Option<Vec<f64>> {
        let n = self.n();
        // Solve (P^T - I) pi = 0 with last row replaced by ones.
        let mut a = vec![vec![0.0; n]; n];
        let mut b = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = self.p[j][i] - if i == j { 1.0 } else { 0.0 };
            }
        }
        for j in 0..n {
            a[n - 1][j] = 1.0;
        }
        b[n - 1] = 1.0;
        let pi = solve(&a, &b)?;
        if pi.iter().any(|&x| x < -1e-7) {
            return None;
        }
        Some(pi.iter().map(|x| x.max(0.0)).collect())
    }

    /// Exact worst-start total variation after `t` steps:
    /// `max_x TV(P^t(x,·), π)`. `f64::NAN` if no unique stationary
    /// distribution. This is the ground truth certificates answer to.
    pub fn exact_tv(&self, t: usize) -> f64 {
        let pi = match self.stationary() {
            Some(pi) => pi,
            None => return f64::NAN,
        };
        let pt = self.power(t);
        pt.iter()
            .map(|row| 0.5 * row.iter().zip(&pi).map(|(a, b)| (a - b).abs()).sum::<f64>())
            .fold(0.0, f64::max)
    }

    /// Exact mixing time at tolerance `eps`: smallest `t` with
    /// `exact_tv(t) <= eps`, searching to `t_max`. `None` if not
    /// reached (periodic chains: never).
    pub fn exact_t_mix(&self, eps: f64, t_max: usize) -> Option<usize> {
        (0..=t_max).find(|&t| self.exact_tv(t) <= eps)
    }

    /// Doeblin minorization constant of `P^m`:
    /// `ε_m = Σ_j min_i P^m(i, j)`, the largest `ε` with
    /// `P^m(x,·) ≥ ε·ν(·)` for the minorizing measure `ν`.
    /// `ε_m > 0` iff every state is reachable from every state in
    /// exactly `m` steps.
    pub fn doeblin_epsilon(&self, m: usize) -> f64 {
        let pm = self.power(m);
        let n = self.n();
        (0..n)
            .map(|j| pm.iter().map(|row| row[j]).fold(f64::INFINITY, f64::min))
            .sum()
    }

    /// Dobrushin contraction coefficient
    /// `δ = max_{x,y} TV(P(x,·), P(y,·)) ∈ [0, 1]`.
    /// `δ < 1` iff some state is reachable in one step from all
    /// states; TV contracts by `δ` per step.
    pub fn dobrushin(&self) -> f64 {
        let n = self.n();
        let mut d = 0.0f64;
        for x in 0..n {
            for y in (x + 1)..n {
                let tv = 0.5
                    * (0..n)
                        .map(|j| (self.p[x][j] - self.p[y][j]).abs())
                        .sum::<f64>();
                d = d.max(tv);
            }
        }
        d
    }

    /// Expected hitting time to `target` from every state, by
    /// linear solve of `h(target)=0`, `h(x)=1+Σ_y P(x,y)h(y)`.
    /// `None` if some state cannot reach the target (singular
    /// system) — infinite hitting time, reported as such.
    pub fn hitting_times(&self, target: usize) -> Option<Vec<f64>> {
        let n = self.n();
        assert!(target < n);
        let mut a = vec![vec![0.0; n]; n];
        let mut b = vec![1.0; n];
        for i in 0..n {
            for j in 0..n {
                a[i][j] = (if i == j { 1.0 } else { 0.0 }) - self.p[i][j];
            }
        }
        for j in 0..n {
            a[target][j] = if j == target { 1.0 } else { 0.0 };
        }
        b[target] = 0.0;
        solve(&a, &b)
    }

    /// Commute time between `x` and `y`: `h(x→y) + h(y→x)`.
    pub fn commute_time(&self, x: usize, y: usize) -> Option<f64> {
        Some(self.hitting_times(y)?[x] + self.hitting_times(x)?[y])
    }
}

/// Which classical route produced a certificate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Method {
    /// Doeblin minorization at lag `m` with constant `epsilon`.
    Doeblin { m: usize },
    /// Dobrushin per-step contraction.
    Dobrushin,
}

/// A checkable mixing claim: `t_mix(eps) <= t_mix_bound`, by the
/// named method, with the constant that was used. Anyone with the
/// matrix can recompute the constant and the bound.
#[derive(Debug, Clone, PartialEq)]
pub struct MixingCertificate {
    pub eps: f64,
    pub t_mix_bound: usize,
    pub method: Method,
    /// Doeblin ε (for `Method::Doeblin`) or Dobrushin δ.
    pub constant: f64,
}

/// The honest refusal: no bound follows by these routes (periodic,
/// reducible, or minorization too weak at searched lags).
#[derive(Debug, Clone, PartialEq)]
pub struct CannotCertify {
    pub reason: String,
    /// Best Doeblin ε seen across searched lags (0 for periodic /
    /// reducible chains).
    pub best_doeblin_epsilon: f64,
    pub dobrushin: f64,
}

impl fmt::Display for CannotCertify {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "cannot certify mixing: {}", self.reason)
    }
}
impl std::error::Error for CannotCertify {}

/// Certify `t_mix(eps)`, searching Doeblin lags `1..=max_lag` and
/// the Dobrushin bound, returning the tightest certificate.
///
/// Bounds used (Levin–Peres–Wilmer, *Markov Chains and Mixing
/// Times*, §4–5):
///
/// * Doeblin: `d(t) ≤ (1−ε)^{⌊t/m⌋}`, so
///   `t = m·⌈ln ε_target / ln(1−ε)⌉` suffices.
/// * Dobrushin: `d(t) ≤ δ^t`, so `t = ⌈ln ε_target / ln δ⌉`.
pub fn certify(
    chain: &Chain,
    eps: f64,
    max_lag: usize,
) -> Result<MixingCertificate, CannotCertify> {
    assert!(eps > 0.0 && eps < 1.0, "eps in (0,1)");
    let mut best: Option<MixingCertificate> = None;
    let mut best_eps = 0.0f64;
    let consider = |best: &mut Option<MixingCertificate>, cert: MixingCertificate| {
        if best
            .as_ref()
            .map_or(true, |b| cert.t_mix_bound < b.t_mix_bound)
        {
            *best = Some(cert);
        }
    };

    let delta = chain.dobrushin();
    if delta < 1.0 {
        let t = if delta == 0.0 {
            1
        } else {
            (eps.ln() / delta.ln()).ceil().max(1.0) as usize
        };
        consider(
            &mut best,
            MixingCertificate {
                eps,
                t_mix_bound: t,
                method: Method::Dobrushin,
                constant: delta,
            },
        );
    }
    for m in 1..=max_lag {
        let e = chain.doeblin_epsilon(m);
        best_eps = best_eps.max(e);
        if e > 0.0 {
            let blocks = if e >= 1.0 {
                1
            } else {
                (eps.ln() / (1.0 - e).ln()).ceil().max(1.0) as usize
            };
            consider(
                &mut best,
                MixingCertificate {
                    eps,
                    t_mix_bound: m * blocks,
                    method: Method::Doeblin { m },
                    constant: e,
                },
            );
        }
    }

    best.ok_or_else(|| CannotCertify {
        reason: format!(
            "no minorization at lags 1..={max_lag} (best Doeblin eps {best_eps:.3e}) \
             and Dobrushin delta {delta:.4}; chain may be periodic or reducible — \
             consider certifying the lazy chain, which is a different chain"
        ),
        best_doeblin_epsilon: best_eps,
        dobrushin: delta,
    })
}

/// Independently verify a certificate against a chain: recompute
/// the constant and check the bound arithmetic. This is the
/// checker a sceptic runs; it trusts nothing in the certificate.
pub fn verify(chain: &Chain, cert: &MixingCertificate) -> bool {
    match cert.method {
        Method::Dobrushin => {
            let d = chain.dobrushin();
            (d - cert.constant).abs() < 1e-9
                && (d == 0.0 || d.powi(cert.t_mix_bound as i32) <= cert.eps * (1.0 + 1e-9))
        }
        Method::Doeblin { m } => {
            let e = chain.doeblin_epsilon(m);
            (e - cert.constant).abs() < 1e-9
                && e > 0.0
                && (1.0 - e).powi((cert.t_mix_bound / m) as i32) <= cert.eps * (1.0 + 1e-9)
        }
    }
}

fn identity(n: usize) -> Vec<Vec<f64>> {
    (0..n)
        .map(|i| (0..n).map(|j| if i == j { 1.0 } else { 0.0 }).collect())
        .collect()
}

fn matmul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = a.len();
    let mut c = vec![vec![0.0; n]; n];
    for i in 0..n {
        for k in 0..n {
            if a[i][k] != 0.0 {
                for j in 0..n {
                    c[i][j] += a[i][k] * b[k][j];
                }
            }
        }
    }
    c
}

/// Gaussian elimination with partial pivoting. `None` if singular
/// to working precision.
fn solve(a: &[Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut m: Vec<Vec<f64>> = a
        .iter()
        .zip(b)
        .map(|(row, &bi)| {
            let mut r = row.clone();
            r.push(bi);
            r
        })
        .collect();
    for col in 0..n {
        let piv =
            (col..n).max_by(|&x, &y| m[x][col].abs().partial_cmp(&m[y][col].abs()).unwrap())?;
        if m[piv][col].abs() < 1e-12 {
            return None;
        }
        m.swap(col, piv);
        let d = m[col][col];
        for j in col..=n {
            m[col][j] /= d;
        }
        for i in 0..n {
            if i != col && m[i][col] != 0.0 {
                let f = m[i][col];
                for j in col..=n {
                    m[i][j] -= f * m[col][j];
                }
            }
        }
    }
    Some((0..n).map(|i| m[i][n]).collect())
}
