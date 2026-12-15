//! Topological overlap matrix (TOM).
//!
//! Faithful port of WGCNA's C `tomSimilarity` + `tomSimilarityFromAdj`
//! (src/networkFunctions.c). The entry point takes a *correlation* matrix and
//! reproduces the exact adjacency-type mapping that happens inside
//! `tomSimilarity`, including the `UnsignedKeepSign` adjustment used when
//! `TOMType = "signed"` and `networkType = "unsigned"`.

use faer::linalg::matmul::matmul;
use faer::{Accum, Mat, Par};
use rayon::prelude::*;

use crate::network::{NetworkType, Power, TomDenom, TomType};
use crate::progress::{Counter, Reporter, Silent};
use std::sync::Arc;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum AdjType {
    Unsigned,
    UnsignedKeepSign,
    Signed,
    Hybrid,
}

/// A flat f64 buffer writable from multiple threads via disjoint indices.
/// Callers must guarantee no two writes target the same index.
struct SyncBuf(Vec<f64>);
unsafe impl Sync for SyncBuf {}
impl SyncBuf {
    fn new(n: usize) -> Self {
        SyncBuf(vec![0.0f64; n])
    }
    #[inline(always)]
    fn set(&self, idx: usize, v: f64) {
        unsafe {
            *((self.0.as_ptr() as *mut f64).add(idx)) = v;
        }
    }
}

#[inline]
fn adj_transform(c: f64, p: Power, t: AdjType) -> f64 {
    match t {
        AdjType::Unsigned => p.apply(c.abs()),
        AdjType::UnsignedKeepSign => {
            let s = if c < 0.0 { -1.0 } else { 1.0 };
            s * p.apply(c.abs())
        }
        AdjType::Signed => p.apply((1.0 + c) / 2.0),
        AdjType::Hybrid => {
            if c > 0.0 {
                p.apply(c)
            } else {
                0.0
            }
        }
    }
}

/// Compute TOM from a correlation matrix.
///
/// `tom_type = TomType::None` returns the adjacency matrix directly (as in WGCNA).
pub fn tom_from_cor(
    cor: &Mat<f64>,
    power: f64,
    network_type: NetworkType,
    tom_type: TomType,
    denom: TomDenom,
    threads: usize,
) -> Mat<f64> {
    tom_from_cor_with_progress(cor, power, network_type, tom_type, denom, threads, Arc::new(Silent))
}

/// Same computation as [`tom_from_cor`]; `reporter` only observes progress.
#[allow(clippy::too_many_arguments)]
pub fn tom_from_cor_with_progress(
    cor: &Mat<f64>,
    power: f64,
    network_type: NetworkType,
    tom_type: TomType,
    denom: TomDenom,
    threads: usize,
    reporter: Arc<dyn Reporter>,
) -> Mat<f64> {
    let g = cor.nrows();
    reporter.stage(0.00, "adjacency");

    // Map network type to adjacency type.
    let mut adj_type = match network_type {
        NetworkType::Unsigned => AdjType::Unsigned,
        NetworkType::Signed => AdjType::Signed,
        NetworkType::SignedHybrid => AdjType::Hybrid,
    };

    // The adjType adjustments from WGCNA tomSimilarity().
    match tom_type {
        TomType::Signed => {
            if adj_type == AdjType::Unsigned {
                adj_type = AdjType::UnsignedKeepSign;
            }
        }
        // WGCNA only overrides adjacency for the original Nowick form.
        // The "2" form retains the selected network adjacency mapping.
        TomType::SignedNowick => {
            adj_type = AdjType::UnsignedKeepSign;
        }
        TomType::Unsigned | TomType::Unsigned2 => {
            if adj_type == AdjType::UnsignedKeepSign {
                adj_type = AdjType::Unsigned;
            }
        }
        _ => {}
    }

    // Build adjacency.
    let exponent = Power::new(power);
    let mut flat_a = vec![0.0f64; g * g];
    flat_a.par_chunks_mut(g).enumerate().for_each(|(j, col)| {
        for i in 0..g {
            col[i] = adj_transform(cor[(i, j)], exponent, adj_type);
        }
    });
    let a = Mat::from_fn(g, g, |i, j| flat_a[j * g + i]);

    // `TomType::None` returns the adjacency directly.
    if tom_type == TomType::None {
        return a;
    }

    reporter.stage(0.20, "connectivity");

    // Compute connectivity (sum of |A| over the row), in parallel over rows.
    let mut conn = vec![0.0f64; g];
    conn.par_iter_mut().enumerate().for_each(|(i, c)| {
        *c = flat_a.iter().skip(i).step_by(g).map(|v| v.abs()).sum();
    });

    reporter.stage(0.35, "A x A");

    // B = A * A (symmetric A, so B is symmetric; see `symmetric_square`).
    let rows = Counter::new(g, 0.35, 0.25, (g / 20).max(1), "A x A", reporter.clone());
    let b = symmetric_square(&a, threads, |n| {
        for _ in 0..n {
            rows.bump();
        }
    });

    // The "2" variants use the corrected normalization.
    let form = matches!(
        tom_type,
        TomType::Unsigned2 | TomType::Signed2 | TomType::SignedNowick2
    );

    let tom_buf = SyncBuf::new(g * g);
    reporter.stage(0.60, "TOM");
    // One unit per row; reporting every ~2% keeps the progress file small.
    let rows = Counter::new(g, 0.60, 0.40, (g / 50).max(1), "TOM", reporter.clone());
    (0..g).into_par_iter().for_each(|j| {
        for i in (j + 1)..g {
            let aij = a[(i, j)];
            let bij = b[(i, j)];
            let den1 = match denom {
                TomDenom::Min => conn[i].min(conn[j]),
                TomDenom::Mean => (conn[i] + conn[j]) / 2.0,
            };
            let v = match tom_type {
                TomType::Unsigned | TomType::Unsigned2 => {
                    let den = den1 - aij;
                    if den == 0.0 {
                        0.0
                    } else if form {
                        let r = if den <= 1.0 {
                            0.0
                        } else {
                            (bij - 2.0 * aij) / (den - 1.0)
                        };
                        (aij + r) / 2.0
                    } else {
                        (bij - aij) / den
                    }
                }
                TomType::Signed | TomType::Signed2 => {
                    let den = den1 - aij.abs();
                    if den == 0.0 {
                        0.0
                    } else if form {
                        let r = if den <= 1.0 {
                            0.0
                        } else {
                            (bij - 2.0 * aij) / (den - 1.0)
                        };
                        (aij + r).abs() / 2.0
                    } else {
                        (bij - aij).abs() / den
                    }
                }
                TomType::SignedNowick | TomType::SignedNowick2 => {
                    let den = den1 - aij.abs();
                    if den == 0.0 {
                        0.0
                    } else if form {
                        let r = if den <= 1.0 {
                            0.0
                        } else {
                            (bij - 2.0 * aij) / (den - 1.0)
                        };
                        (aij + r) / 2.0
                    } else {
                        (bij - aij) / den
                    }
                }
                TomType::None => aij, // unreachable
            };
            tom_buf.set(j * g + i, v);
            tom_buf.set(i * g + j, v);
        }
        rows.bump();
    });

    (0..g).into_par_iter().for_each(|i| {
        tom_buf.set(i * g + i, 1.0);
    });

    Mat::from_fn(g, g, |i, j| tom_buf.0[j * g + i])
}

/// `a * a` for a symmetric `a`, computed block by block.
///
/// Each row chunk multiplies only the columns at or right of its diagonal block,
/// then mirrors the block below the diagonal. `on_rows(n)` is called after each
/// chunk with the number of rows it finished, for progress reporting only.
/// The result is bitwise identical to one full `matmul` (see the tests below).
fn symmetric_square(a: &Mat<f64>, threads: usize, mut on_rows: impl FnMut(usize)) -> Mat<f64> {
    let g = a.nrows();
    let mut b = Mat::<f64>::zeros(g, g);
    let par = Par::rayon(threads);
    let chunk = (g / 20).max(1);
    let mut r0 = 0;
    while r0 < g {
        let r1 = (r0 + chunk).min(g);
        matmul(
            b.submatrix_mut(r0, r0, r1 - r0, g - r0),
            Accum::Replace,
            a.submatrix(r0, 0, r1 - r0, g),
            a.submatrix(0, r0, g, g - r0),
            1.0,
            par,
        );
        // Mirror the block below the diagonal: B[j][i] = B[i][j] for j >= r1 > i.
        for j in r1..g {
            for i in r0..r1 {
                b[(j, i)] = b[(i, j)];
            }
        }
        on_rows(r1 - r0);
        r0 = r1;
    }
    b
}

#[cfg(test)]
mod symmetric_square_tests {
    use super::*;

    fn symmetric(g: usize, seed: u64) -> Mat<f64> {
        // Small deterministic generator; values are symmetric by construction.
        let mut state = seed;
        let mut next = move || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((state >> 11) as f64) / ((1u64 << 53) as f64)
        };
        let mut m = Mat::<f64>::zeros(g, g);
        for i in 0..g {
            for j in i..g {
                let v = next();
                m[(i, j)] = v;
                m[(j, i)] = v;
            }
        }
        m
    }

    fn assert_bitwise_equal(x: &Mat<f64>, y: &Mat<f64>) {
        assert_eq!(x.nrows(), y.nrows());
        for i in 0..x.nrows() {
            for j in 0..x.ncols() {
                assert_eq!(x[(i, j)].to_bits(), y[(i, j)].to_bits(), "entry ({i},{j})");
            }
        }
    }

    /// Real-data check, not run by default: compares the block-symmetric product with
    /// one full matmul on an adjacency matrix built from a real expression file.
    /// Run with: RSW_REAL_EXPR=<step1_filtered.tsv> cargo test --release -- --ignored real_data_bitwise
    #[test]
    #[ignore]
    fn real_data_bitwise() {
        let path = std::env::var("RSW_REAL_EXPR").expect("set RSW_REAL_EXPR");
        let exp = crate::io::read_expression(&path).expect("read expression");
        let g = exp.data.nrows();
        let a = {
            let cor = crate::correlation::pearson(&exp.data, 8).expect("pearson");
            drop(exp);
            Mat::from_fn(g, g, |i, j| cor[(i, j)].abs().powf(8.0))
        };
        let mut full = Mat::<f64>::zeros(g, g);
        matmul(&mut full, Accum::Replace, &a, &a, 1.0, Par::rayon(8));
        let sym = symmetric_square(&a, 8, |_| {});
        let mut diff = 0usize;
        for i in 0..g {
            for j in 0..g {
                if full[(i, j)].to_bits() != sym[(i, j)].to_bits() {
                    diff += 1;
                }
            }
        }
        println!("g={g} bitwise_different={diff} of {}", g * g);
        assert_eq!(diff, 0);
    }

    #[test]
    fn reports_every_row_once() {
        let g = 103;
        let a = symmetric(g, 7);
        let mut total = 0usize;
        let _ = symmetric_square(&a, 2, |n| total += n);
        assert_eq!(total, g);
    }
}

