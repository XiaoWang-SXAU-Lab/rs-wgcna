//! Full-module kWithin (intramodular connectivity): the sum of adjacency (not
//! TOM) over the whole module, excluding the diagonal. Shared by `run_hub`
//! (original metric) and `hub_priority` (original + resampled metric).

use faer::Mat;

use crate::adjacency::adjacency;
use crate::correlation::pearson;
use crate::error::{Result, WgcnaError};
use crate::network::NetworkType;

/// kWithin for each gene (row) of `mod_expr` (genes × samples).
/// `kWithin_i = Σ_{j≠i} adjacency(cor(i,j))`. O(g²) correlation + O(g²) adjacency
/// (no full TOM).
///
/// Error contract: returns `Err` (never `Ok` with NaN/Inf) on degenerate genes,
/// a non-positive/non-finite power, or any non-finite correlation / adjacency /
/// accumulated sum (e.g. underflow to sd=0 producing NaN correlation).
pub fn full_module_kwithin(mod_expr: &Mat<f64>, power: f64, network_type: NetworkType, threads: usize) -> Result<Vec<f64>> {
    let g = mod_expr.nrows();
    let n = mod_expr.ncols();

    if !power.is_finite() || power <= 0.0 {
        return Err(WgcnaError::InvalidInput(format!(
            "power must be finite and positive, got {power}"
        )));
    }
    if g == 0 {
        return Err(WgcnaError::InvalidInput("empty module (no genes)".into()));
    }

    // Pre-check: a zero-variance / non-finite gene makes its correlation NaN,
    // which then contaminates every other gene's kWithin via the shared sum.
    let mut degenerate: Vec<usize> = Vec::new();
    for i in 0..g {
        let mut finite = true;
        let mut constant = true;
        let mut first: Option<f64> = None;
        for j in 0..n {
            let v = mod_expr[(i, j)];
            if !v.is_finite() {
                finite = false;
                break;
            }
            match first {
                None => first = Some(v),
                Some(f) => {
                    if v != f {
                        constant = false;
                    }
                }
            }
        }
        if !finite || (n >= 2 && constant) {
            degenerate.push(i);
        }
    }
    if !degenerate.is_empty() {
        return Err(WgcnaError::InvalidInput(format!(
            "module has degenerate gene(s) (zero-variance / non-finite): {degenerate:?}"
        )));
    }

    let mut cor = pearson(mod_expr, threads)?;

    // Post-check + clamp: correlation must be finite BEFORE the adjacency transform
    // (otherwise signed-hybrid's `cor > 0` branch would mask NaN as 0). Clamp values
    // within floating-point tolerance of [-1,1] into [-1,1] so a signed transform
    // never raises a slightly-negative base to a (possibly non-integer) power; reject
    // clear outliers.
    for i in 0..g {
        for j in 0..g {
            let c = cor[(i, j)];
            if !c.is_finite() {
                return Err(WgcnaError::InvalidInput(format!(
                    "correlation[{i},{j}] is non-finite: {c}"
                )));
            }
            if c < -1.0 - 1e-9 || c > 1.0 + 1e-9 {
                return Err(WgcnaError::InvalidInput(format!(
                    "correlation[{i},{j}] outside [-1,1]: {c}"
                )));
            }
            if c < -1.0 {
                cor[(i, j)] = -1.0;
            } else if c > 1.0 {
                cor[(i, j)] = 1.0;
            }
        }
    }

    let adj = adjacency(&cor, power, network_type);
    let mut out = Vec::with_capacity(g);
    for i in 0..g {
        let mut s = 0.0;
        for j in 0..g {
            if j != i {
                let a = adj[(i, j)];
                if !a.is_finite() {
                    return Err(WgcnaError::InvalidInput(format!(
                        "adjacency[{i},{j}] is non-finite: {a}"
                    )));
                }
                s += a;
            }
        }
        if !s.is_finite() {
            return Err(WgcnaError::InvalidInput(format!(
                "kWithin[{i}] is non-finite: {s}"
            )));
        }
        out.push(s);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::Mat;

    fn mat(rows: &[Vec<f64>]) -> Mat<f64> {
        let g = rows.len();
        let n = rows[0].len();
        let mut m = Mat::<f64>::zeros(g, n);
        for (i, row) in rows.iter().enumerate() {
            for (j, &v) in row.iter().enumerate() {
                m[(i, j)] = v;
            }
        }
        m
    }

    fn close(a: &[f64], b: &[f64], tol: f64) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b.iter()) {
            assert!((x - y).abs() < tol, "{x} != {y}");
        }
    }

    #[test]
    fn kwithin_matches_explicit_values_all_network_types() {
        // A = [-1,0,1,0], B = [0,1,0,-1], C = -A. power = 2.
        let x = mat(&[
            vec![-1.0, 0.0, 1.0, 0.0],
            vec![0.0, 1.0, 0.0, -1.0],
            vec![1.0, 0.0, -1.0, 0.0],
        ]);

        let unsigned = full_module_kwithin(&x, 2.0, NetworkType::Unsigned, 1).unwrap();
        close(&unsigned, &[1.0, 0.0, 1.0], 1e-12);

        let signed = full_module_kwithin(&x, 2.0, NetworkType::Signed, 1).unwrap();
        close(&signed, &[0.25, 0.5, 0.25], 1e-12);

        let hybrid = full_module_kwithin(&x, 2.0, NetworkType::SignedHybrid, 1).unwrap();
        close(&hybrid, &[0.0, 0.0, 0.0], 1e-12);
    }

    #[test]
    fn kwithin_rejects_constant_gene() {
        let x = mat(&[vec![1.0, 2.0, 3.0, 4.0], vec![5.0, 5.0, 5.0, 5.0]]);
        assert!(full_module_kwithin(&x, 6.0, NetworkType::Unsigned, 1).is_err());
    }

    #[test]
    fn kwithin_rejects_non_finite_input() {
        let x = mat(&[vec![1.0, 2.0, f64::NAN, 4.0], vec![1.0, 2.0, 3.0, 4.0]]);
        assert!(full_module_kwithin(&x, 6.0, NetworkType::Unsigned, 1).is_err());
    }

    #[test]
    fn kwithin_rejects_underflow_to_zero_sd() {
        // Tiny values underflow to sd=0 → NaN correlation; must be Err, not Ok(NaN/0).
        let x = mat(&[
            vec![1e-200, 2e-200, 3e-200, 4e-200],
            vec![1e-200, 2e-200, 3e-200, 4e-200],
        ]);
        assert!(full_module_kwithin(&x, 6.0, NetworkType::Unsigned, 1).is_err());
        assert!(full_module_kwithin(&x, 6.0, NetworkType::SignedHybrid, 1).is_err());
    }

    #[test]
    fn kwithin_rejects_non_positive_power() {
        let x = mat(&[vec![1.0, 2.0, 3.0, 4.0], vec![2.0, 3.0, 5.0, 7.0]]);
        assert!(full_module_kwithin(&x, 0.0, NetworkType::Unsigned, 1).is_err());
        assert!(full_module_kwithin(&x, f64::NAN, NetworkType::Unsigned, 1).is_err());
        assert!(full_module_kwithin(&x, -1.0, NetworkType::Unsigned, 1).is_err());
    }

    #[test]
    fn kwithin_is_permutation_equivariant() {
        let rows = [
            vec![-1.0, 0.0, 1.0, 0.0],
            vec![0.0, 1.0, 0.0, -1.0],
            vec![1.0, 0.0, -1.0, 0.0],
        ];
        let kw = full_module_kwithin(&mat(&rows), 2.0, NetworkType::Signed, 1).unwrap();
        // permute rows 0 <-> 1
        let perm = mat(&[rows[1].clone(), rows[0].clone(), rows[2].clone()]);
        let kwp = full_module_kwithin(&perm, 2.0, NetworkType::Signed, 1).unwrap();
        assert!((kw[0] - kwp[1]).abs() < 1e-12);
        assert!((kw[1] - kwp[0]).abs() < 1e-12);
        assert!((kw[2] - kwp[2]).abs() < 1e-12);
    }

    #[test]
    fn kwithin_handles_perfect_anticorrelation_signed_noninteger_power() {
        // Perfectly anti-correlated genes (cor = -1). Signed adjacency = ((1+cor)/2)^p
        // = 0^6.5 = 0. The clamp guarantees a slightly-below--1 cor never becomes a
        // negative base raised to a non-integer power (which would be NaN).
        let x = mat(&[vec![1.0, 2.0, 3.0, 4.0], vec![4.0, 3.0, 2.0, 1.0]]);
        let kw = full_module_kwithin(&x, 6.5, NetworkType::Signed, 1).unwrap();
        assert!(kw.iter().all(|v| v.is_finite()));
        assert!(kw[0].abs() < 1e-12);
        assert!(kw[1].abs() < 1e-12);
    }
}
