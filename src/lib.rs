//! Inner rank of matrices over a free algebra, certified by evaluation —
//! the computable shadow of operator-valued free probability / free
//! analysis (inner rank & linearisation, arXiv:2308.03667 line; Cohn's
//! free ideal ring theory underneath).
//!
//! For a matrix `A` over the free algebra `k<x1..xg>`, the **inner rank**
//! is the smallest `r` with `A = B C`, `B` `m x r`, `C` `r x n` over the
//! algebra. Cohn's theorem: inner rank equals the maximum, over matrix
//! evaluations `xi |-> Xi in M_k`, of `rank(A(X)) / k`. So a single
//! evaluation giving rank `R` at size `k` **certifies** `inner_rank >=
//! ceil(R/k)`, and generic evaluations attain the bound with high
//! probability (Schwartz–Zippel flavour). This crate computes that
//! certificate deterministically (seeded integer evaluations, exact
//! rank modulo a prime (a valid lower bound for rational rank) — no floats
//! in the rank decision), plus explicit factorisation upper bounds when the
//! caller supplies one. It does not decide inner rank in general and
//! says so: output is a certified interval `[lower, upper]`.
#![allow(clippy::needless_range_loop)] // index loops mirror the maths

use std::collections::BTreeMap;

/// A word in generators `0..g` (empty word = constant term).
pub type Word = Vec<u8>;
/// Noncommutative polynomial: word -> integer coefficient.
pub type Poly = BTreeMap<Word, i64>;

pub fn constant(c: i64) -> Poly {
    let mut p = Poly::new();
    if c != 0 {
        p.insert(vec![], c);
    }
    p
}
pub fn var(i: u8) -> Poly {
    let mut p = Poly::new();
    p.insert(vec![i], 1);
    p
}
pub fn add(a: &Poly, b: &Poly) -> Poly {
    let mut p = a.clone();
    for (w, c) in b {
        let e = p.entry(w.clone()).or_insert(0);
        *e += c;
        if *e == 0 {
            p.remove(w);
        }
    }
    p
}
pub fn mul(a: &Poly, b: &Poly) -> Poly {
    let mut p = Poly::new();
    for (wa, ca) in a {
        for (wb, cb) in b {
            let mut w = wa.clone();
            w.extend(wb);
            let e = p.entry(w.clone()).or_insert(0);
            *e += ca * cb;
            if *e == 0 {
                p.remove(&w);
            }
        }
    }
    p
}
pub fn neg(a: &Poly) -> Poly {
    a.iter().map(|(w, c)| (w.clone(), -c)).collect()
}
pub fn sub(a: &Poly, b: &Poly) -> Poly {
    add(a, &neg(b))
}

/// Matrix over the free algebra.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeMatrix {
    pub rows: usize,
    pub cols: usize,
    pub entries: Vec<Poly>,
}
impl FreeMatrix {
    pub fn new(rows: usize, cols: usize, entries: Vec<Poly>) -> Result<Self, Error> {
        if entries.len() != rows * cols {
            return Err(Error::BadShape);
        }
        Ok(FreeMatrix {
            rows,
            cols,
            entries,
        })
    }
    pub fn mul(&self, other: &FreeMatrix) -> Result<FreeMatrix, Error> {
        if self.cols != other.rows {
            return Err(Error::BadShape);
        }
        let mut entries = Vec::with_capacity(self.rows * other.cols);
        for i in 0..self.rows {
            for j in 0..other.cols {
                let mut acc = Poly::new();
                for k in 0..self.cols {
                    acc = add(
                        &acc,
                        &mul(
                            &self.entries[i * self.cols + k],
                            &other.entries[k * other.cols + j],
                        ),
                    );
                }
                entries.push(acc);
            }
        }
        Ok(FreeMatrix {
            rows: self.rows,
            cols: other.cols,
            entries,
        })
    }
    pub fn is_zero(&self) -> bool {
        self.entries.iter().all(|p| p.is_empty())
    }
    fn max_var(&self) -> Option<u8> {
        self.entries
            .iter()
            .flat_map(|p| p.keys())
            .flat_map(|w| w.iter())
            .max()
            .copied()
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Error {
    BadShape,
    BadFactorisation,
}
impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}
impl std::error::Error for Error {}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        let mut x = self.0 | 1;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn small_int(&mut self) -> i128 {
        (self.next() % 7) as i128 - 3
    }
}

/// Evaluate at `k x k` integer matrices (one per generator), returning the
/// `(rows*k) x (cols*k)` integer block matrix.
pub fn evaluate(a: &FreeMatrix, xs: &[Vec<Vec<i128>>]) -> Vec<Vec<i128>> {
    let k = xs.first().map_or(1, |m| m.len());
    let (r, c) = (a.rows * k, a.cols * k);
    let mut out = vec![vec![0i128; c]; r];
    for i in 0..a.rows {
        for j in 0..a.cols {
            for (w, coeff) in &a.entries[i * a.cols + j] {
                // word value = product of generator matrices (identity if empty)
                let mut m: Vec<Vec<i128>> = (0..k)
                    .map(|x| (0..k).map(|y| if x == y { 1 } else { 0 }).collect())
                    .collect();
                for &g in w {
                    let xg = &xs[g as usize];
                    m = (0..k)
                        .map(|x| {
                            (0..k)
                                .map(|y| (0..k).map(|t| m[x][t] * xg[t][y]).sum())
                                .collect()
                        })
                        .collect();
                }
                for x in 0..k {
                    for y in 0..k {
                        out[i * k + x][j * k + y] += *coeff as i128 * m[x][y];
                    }
                }
            }
        }
    }
    out
}

/// Rank over the field F_p, p = 1_000_003 (prime). For an integer matrix
/// rank mod p <= rank over Q, so this is a *valid lower bound* for the
/// evaluation rank — exactly what the certificate needs — and equals it
/// unless p divides every maximal minor. Exact integer arithmetic, no floats.
pub fn rank_exact(m: &[Vec<i128>]) -> usize {
    const P: i128 = 1_000_003;
    if m.is_empty() || m[0].is_empty() {
        return 0;
    }
    let (rows, cols) = (m.len(), m[0].len());
    let mut a: Vec<Vec<i128>> = m
        .iter()
        .map(|r| r.iter().map(|v| v.rem_euclid(P)).collect())
        .collect();
    let mut rank = 0;
    for col in 0..cols {
        if rank >= rows {
            break;
        }
        let Some(piv) = (rank..rows).find(|&r| a[r][col] != 0) else {
            continue;
        };
        a.swap(rank, piv);
        // modular inverse of pivot (Fermat)
        let mut inv = 1i128;
        let mut base = a[rank][col];
        let mut e = P - 2;
        while e > 0 {
            if e & 1 == 1 {
                inv = inv * base % P;
            }
            base = base * base % P;
            e >>= 1;
        }
        for i in 0..rows {
            if i != rank && a[i][col] != 0 {
                let factor = a[i][col] * inv % P;
                for j in col..cols {
                    a[i][j] = (a[i][j] - factor * a[rank][j]).rem_euclid(P);
                }
            }
        }
        rank += 1;
    }
    rank
}

#[derive(Clone, Debug, PartialEq)]
pub struct RankCertificate {
    /// Certified: inner rank >= lower (Cohn evaluation bound).
    pub lower: usize,
    /// Certified: inner rank <= upper (min(rows, cols), or a verified
    /// factorisation if supplied).
    pub upper: usize,
    /// Evaluation size and rank attaining the lower bound.
    pub eval_size: usize,
    pub eval_rank: usize,
    /// True when lower == upper: inner rank decided.
    pub decided: bool,
}

/// Certify an inner-rank interval by seeded generic evaluations at sizes
/// `1..=max_k` (several seeds each) plus the trivial upper bound.
pub fn certify(a: &FreeMatrix, max_k: usize, seeds: u64) -> RankCertificate {
    let g = a.max_var().map_or(0, |v| v as usize + 1);
    let mut best = (0usize, 1usize, 0usize); // lower, k, eval_rank
    for k in 1..=max_k.max(1) {
        for s in 0..seeds.max(1) {
            let mut rng = Rng(0x9E37_79B9_7F4A_7C15 ^ (s << 8) ^ k as u64);
            let xs: Vec<Vec<Vec<i128>>> = (0..g)
                .map(|_| {
                    (0..k)
                        .map(|_| (0..k).map(|_| rng.small_int()).collect())
                        .collect()
                })
                .collect();
            let r = rank_exact(&evaluate(a, &xs));
            let lower = (r + k - 1) / k;
            if lower > best.0 {
                best = (lower, k, r);
            }
        }
    }
    let upper = a.rows.min(a.cols);
    RankCertificate {
        lower: best.0,
        upper,
        eval_size: best.1,
        eval_rank: best.2,
        decided: best.0 == upper,
    }
}

/// Verify a claimed factorisation `A = B C` (exact polynomial arithmetic);
/// on success the inner rank is at most `B.cols`.
pub fn verify_factorisation(
    a: &FreeMatrix,
    b: &FreeMatrix,
    c: &FreeMatrix,
) -> Result<usize, Error> {
    let bc = b.mul(c)?;
    if bc.rows != a.rows || bc.cols != a.cols || bc.entries != a.entries {
        return Err(Error::BadFactorisation);
    }
    Ok(b.cols)
}

pub fn proving_checksum() -> u64 {
    // [[x, 1], [1, y]] and diag(x, y): both inner rank 2.
    let a = FreeMatrix::new(2, 2, vec![var(0), constant(1), constant(1), var(1)]).unwrap();
    let cert = certify(&a, 3, 8);
    (cert.lower as u64) * 1000 + cert.eval_rank as u64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_exact_known() {
        assert_eq!(rank_exact(&[vec![1, 2], vec![2, 4]]), 1);
        assert_eq!(rank_exact(&[vec![1, 0], vec![0, 1]]), 2);
        assert_eq!(rank_exact(&[vec![0, 0], vec![0, 0]]), 0);
    }

    #[test]
    fn diag_xy_inner_rank_two() {
        let a = FreeMatrix::new(2, 2, vec![var(0), constant(0), constant(0), var(1)]).unwrap();
        let cert = certify(&a, 3, 8);
        assert_eq!(cert.lower, 2);
        assert!(cert.decided);
    }

    #[test]
    fn commutator_matrix_full_inner_rank() {
        // [[x,1],[1,y]]: over a field this can drop rank; over the free
        // algebra inner rank is 2 (evaluation at generic 2x2 matrices: rank 4).
        let a = FreeMatrix::new(2, 2, vec![var(0), constant(1), constant(1), var(1)]).unwrap();
        let cert = certify(&a, 3, 8);
        assert_eq!(cert.lower, 2, "{cert:?}");
        assert!(cert.decided);
    }

    #[test]
    fn rank_one_factorisation_verified_and_tamper_rejected() {
        // A = [x; y] [1, x]  (inner rank 1, though entries look independent)
        let b = FreeMatrix::new(2, 1, vec![var(0), var(1)]).unwrap();
        let c = FreeMatrix::new(1, 2, vec![constant(1), var(0)]).unwrap();
        let a = b.mul(&c).unwrap();
        assert_eq!(verify_factorisation(&a, &b, &c).unwrap(), 1);
        let cert = certify(&a, 3, 8);
        assert_eq!(cert.lower, 1, "{cert:?}"); // evaluation never exceeds k
        let bad = FreeMatrix::new(1, 2, vec![constant(1), var(1)]).unwrap();
        assert!(verify_factorisation(&a, &b, &bad).is_err());
    }

    #[test]
    fn noncommutativity_matters() {
        // xy - yx is nonzero in the free algebra, zero under scalar evaluation,
        // nonzero under matrix evaluation: 1x1 matrix, inner rank 1.
        let a = FreeMatrix::new(
            1,
            1,
            vec![sub(&mul(&var(0), &var(1)), &mul(&var(1), &var(0)))],
        )
        .unwrap();
        assert!(!a.is_zero());
        let cert = certify(&a, 2, 8);
        assert_eq!(cert.lower, 1);
        assert!(
            cert.eval_size >= 2,
            "scalar eval cannot see commutator: {cert:?}"
        );
    }
}
