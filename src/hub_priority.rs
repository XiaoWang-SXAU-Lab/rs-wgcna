//! Gene-level ranking stability ("hub priority") for a fixed module.
//!
//! Pure ranking/aggregation primitives, unit-testable in isolation from the
//! worker. The bootstrap loop (per-round `full_module_kwithin` + eigengene/kME)
//! is wired into the `hub_priority` worker step and calls these primitives.

use crate::error::{Result, WgcnaError};

/// Result of ranking one bootstrap round by kWithin.
#[derive(Debug, Clone)]
pub struct RankRound {
    /// The K this round was ranked against (must be consistent across an aggregate).
    pub top_k: usize,
    /// midrank per gene (1 = highest kWithin).
    pub midrank: Vec<f64>,
    /// top-K membership weight per gene in [0, 1] (fractional when a tie straddles K).
    pub top_k_weight: Vec<f64>,
    /// tie group bounds per gene (1-based, inclusive).
    pub rank_lower: Vec<usize>,
    pub rank_upper: Vec<usize>,
}

/// Top-K membership weight for a tie group occupying ranks `[l, u]` (1-based,
/// inclusive): 1 if entirely inside top-K, 0 if entirely outside, otherwise the
/// fraction of the group's members inside the top K.
pub fn membership_weight(l: usize, u: usize, top_k: usize) -> f64 {
    if u <= top_k {
        1.0
    } else if l > top_k {
        0.0
    } else {
        (top_k - l + 1) as f64 / (u - l + 1) as f64
    }
}

/// Rank genes by kWithin (descending) with tie-aware midranks and top-K membership.
///
/// Tie rule (v1): values are sorted descending; a tie group starts at a value and
/// extends while the NEXT value stays within `tol` (an absolute scale) of the
/// GROUP'S FIRST (maximum) value. This is a bounded-span anchor rule, NOT a
/// transitive/consecutive chain: [1, 0.9, 0.8] with tol 0.11 groups 1 and 0.9
/// (span 0.1) but leaves 0.8 alone (span from 1 is 0.2). Ties are never broken by
/// gene id; identical genes therefore get identical midrank / membership.
pub fn rank_round(kwithin: &[f64], top_k: usize, tol: f64) -> Result<RankRound> {
    let g = kwithin.len();
    if g == 0 {
        return Err(WgcnaError::InvalidInput("empty module".into()));
    }
    if top_k == 0 || top_k > g {
        return Err(WgcnaError::InvalidInput(format!(
            "top_k must be in [1, {g}], got {top_k}"
        )));
    }
    if !tol.is_finite() || tol < 0.0 {
        return Err(WgcnaError::InvalidInput(format!(
            "tolerance must be finite and >= 0, got {tol}"
        )));
    }
    if kwithin.iter().any(|v| !v.is_finite()) {
        return Err(WgcnaError::InvalidInput(
            "kWithin contains non-finite values".into(),
        ));
    }

    let mut order: Vec<usize> = (0..g).collect();
    order.sort_by(|&a, &b| kwithin[b].partial_cmp(&kwithin[a]).unwrap_or(std::cmp::Ordering::Equal));

    let mut midrank = vec![0.0f64; g];
    let mut top_k_weight = vec![0.0f64; g];
    let mut rank_lower = vec![0usize; g];
    let mut rank_upper = vec![0usize; g];

    let mut i = 0;
    while i < g {
        let mut j = i;
        while j + 1 < g && (kwithin[order[i]] - kwithin[order[j + 1]]) <= tol {
            j += 1;
        }
        let l = i + 1;
        let u = j + 1;
        let mid = (l + u) as f64 / 2.0;
        let w = membership_weight(l, u, top_k);
        for &idx in &order[i..=j] {
            midrank[idx] = mid;
            rank_lower[idx] = l;
            rank_upper[idx] = u;
            top_k_weight[idx] = w;
        }
        i = j + 1;
    }

    Ok(RankRound {
        top_k,
        midrank,
        top_k_weight,
        rank_lower,
        rank_upper,
    })
}

/// Linear-interpolation percentile of a sorted slice.
pub fn percentile(sorted: &[f64], p: f64) -> Option<f64> {
    if sorted.is_empty() {
        return None;
    }
    if p <= 0.0 {
        return Some(sorted[0]);
    }
    if p >= 100.0 {
        return Some(sorted[sorted.len() - 1]);
    }
    let rank = (p / 100.0) * (sorted.len() - 1) as f64;
    let lo = rank.floor() as usize;
    let hi = rank.ceil() as usize;
    if lo == hi {
        return Some(sorted[lo]);
    }
    Some(sorted[lo] + (sorted[hi] - sorted[lo]) * (rank - lo as f64))
}

fn median(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n % 2 == 1 {
        sorted[n / 2]
    } else {
        (sorted[n / 2 - 1] + sorted[n / 2]) / 2.0
    }
}

/// Aggregated ranking stability over the VALID rounds.
#[derive(Debug, Clone)]
pub struct PrioritySummary {
    /// Expected gene count (explicit, so an all-invalid aggregate still reports
    /// one `None` per gene rather than an empty array).
    pub gene_count: usize,
    /// The K used by the rounds (None when there are no valid rounds).
    pub top_k: Option<usize>,
    pub attempted: usize,
    pub valid: usize,
    pub invalid: usize,
    /// per-gene median midrank (None when no valid round).
    pub midrank_median: Vec<Option<f64>>,
    /// per-gene 5th percentile of midrank.
    pub midrank_p05: Vec<Option<f64>>,
    /// per-gene 95th percentile of midrank.
    pub midrank_p95: Vec<Option<f64>>,
    /// per-gene mean top-K membership weight (None when no valid round).
    pub mean_top_k: Vec<Option<f64>>,
}

/// Aggregate valid rounds into per-gene rank quantiles + top-K membership frequency.
///
/// Input contract (returns `Err` instead of panicking or silently degrading):
/// - `attempted >= valid_rounds.len()`;
/// - every round has `gene_count` genes (all four vectors);
/// - every round uses the same `top_k`;
/// - every value is finite and within its valid range.
pub fn aggregate_priority(valid_rounds: &[RankRound], attempted: usize, gene_count: usize) -> Result<PrioritySummary> {
    let valid = valid_rounds.len();
    if valid > attempted {
        return Err(WgcnaError::InvalidInput(format!(
            "valid rounds ({valid}) exceed attempted ({attempted})"
        )));
    }
    if gene_count == 0 {
        return Err(WgcnaError::InvalidInput("gene_count must be > 0".into()));
    }

    let mut top_k: Option<usize> = None;
    for (ri, r) in valid_rounds.iter().enumerate() {
        if r.midrank.len() != gene_count
            || r.top_k_weight.len() != gene_count
            || r.rank_lower.len() != gene_count
            || r.rank_upper.len() != gene_count
        {
            return Err(WgcnaError::InvalidInput(format!(
                "round {ri} has wrong gene count (expected {gene_count}, got {}/{}/{}/{})",
                r.midrank.len(),
                r.top_k_weight.len(),
                r.rank_lower.len(),
                r.rank_upper.len()
            )));
        }
        if r.top_k == 0 || r.top_k > gene_count {
            return Err(WgcnaError::InvalidInput(format!(
                "round {ri}: top_k {} out of range [1, {gene_count}]",
                r.top_k
            )));
        }
        match top_k {
            None => top_k = Some(r.top_k),
            Some(k) if k != r.top_k => {
                return Err(WgcnaError::InvalidInput(format!(
                    "rounds use inconsistent top_k ({k} vs {})",
                    r.top_k
                )));
            }
            Some(_) => {}
        }
        for gi in 0..gene_count {
            let m = r.midrank[gi];
            if !m.is_finite() || m < 1.0 || m > gene_count as f64 {
                return Err(WgcnaError::InvalidInput(format!(
                    "round {ri} gene {gi}: midrank {m} out of range [1, {gene_count}]"
                )));
            }
            let w = r.top_k_weight[gi];
            if !w.is_finite() || w < 0.0 || w > 1.0 {
                return Err(WgcnaError::InvalidInput(format!(
                    "round {ri} gene {gi}: top_k_weight {w} out of [0,1]"
                )));
            }
            if r.rank_lower[gi] < 1 || r.rank_upper[gi] > gene_count || r.rank_lower[gi] > r.rank_upper[gi] {
                return Err(WgcnaError::InvalidInput(format!(
                    "round {ri} gene {gi}: invalid rank bounds [{}, {}]",
                    r.rank_lower[gi], r.rank_upper[gi]
                )));
            }
            // Seal the structural invariants: midrank == (lower+upper)/2 and
            // membership == membership_weight(lower, upper, top_k).
            let expected_mid = (r.rank_lower[gi] + r.rank_upper[gi]) as f64 / 2.0;
            if (m - expected_mid).abs() > 1e-9 {
                return Err(WgcnaError::InvalidInput(format!(
                    "round {ri} gene {gi}: midrank {m} inconsistent with bounds [{}, {}]",
                    r.rank_lower[gi], r.rank_upper[gi]
                )));
            }
            let expected_w = membership_weight(r.rank_lower[gi], r.rank_upper[gi], r.top_k);
            if (w - expected_w).abs() > 1e-9 {
                return Err(WgcnaError::InvalidInput(format!(
                    "round {ri} gene {gi}: top_k_weight {w} inconsistent with membership {expected_w}"
                )));
            }
        }
    }

    let invalid = attempted - valid;
    let mut midrank_median = vec![None; gene_count];
    let mut midrank_p05 = vec![None; gene_count];
    let mut midrank_p95 = vec![None; gene_count];
    let mut mean_top_k = vec![None; gene_count];

    if valid == 0 {
        return Ok(PrioritySummary {
            gene_count,
            top_k,
            attempted,
            valid,
            invalid,
            midrank_median,
            midrank_p05,
            midrank_p95,
            mean_top_k,
        });
    }

    for gi in 0..gene_count {
        let mut ranks: Vec<f64> = valid_rounds.iter().map(|r| r.midrank[gi]).collect();
        ranks.sort_by(|a, b| a.total_cmp(b));
        midrank_median[gi] = Some(median(&ranks));
        midrank_p05[gi] = percentile(&ranks, 5.0);
        midrank_p95[gi] = percentile(&ranks, 95.0);
        let sum: f64 = valid_rounds.iter().map(|r| r.top_k_weight[gi]).sum();
        mean_top_k[gi] = Some(sum / valid as f64);
    }

    Ok(PrioritySummary {
        gene_count,
        top_k,
        attempted,
        valid,
        invalid,
        midrank_median,
        midrank_p05,
        midrank_p95,
        mean_top_k,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn membership_weight_boundaries() {
        assert!((membership_weight(1, 3, 1) - 1.0 / 3.0).abs() < 1e-12); // straddle
        assert_eq!(membership_weight(1, 2, 3), 1.0); // fully inside
        assert_eq!(membership_weight(3, 4, 2), 0.0); // fully outside
        assert!((membership_weight(2, 3, 2) - 0.5).abs() < 1e-12); // straddle at K=2
    }

    #[test]
    fn rank_round_no_ties() {
        let r = rank_round(&[3.0, 2.0, 1.0], 2, 1e-9).unwrap();
        assert_eq!(r.top_k, 2);
        assert_eq!(r.midrank, vec![1.0, 2.0, 3.0]);
        assert_eq!(r.top_k_weight, vec![1.0, 1.0, 0.0]);
        assert_eq!(r.rank_lower, vec![1, 2, 3]);
        assert_eq!(r.rank_upper, vec![1, 2, 3]);
    }

    #[test]
    fn rank_round_full_tie_gives_identical_metrics() {
        // Identical genes → identical midrank + membership (no id tie-break).
        let r = rank_round(&[1.0, 1.0, 1.0], 1, 1e-9).unwrap();
        assert_eq!(r.midrank, vec![2.0, 2.0, 2.0]);
        assert_eq!(r.top_k_weight, vec![1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]);
        assert_eq!(r.rank_lower, vec![1, 1, 1]);
        assert_eq!(r.rank_upper, vec![3, 3, 3]);
    }

    #[test]
    fn rank_round_boundary_tie() {
        // [5, 3, 3] with K=2: gene0 rank 1 (weight 1); genes 1,2 tie at [2,3] (weight 0.5).
        let r = rank_round(&[5.0, 3.0, 3.0], 2, 1e-9).unwrap();
        assert_eq!(r.midrank, vec![1.0, 2.5, 2.5]);
        assert_eq!(r.top_k_weight, vec![1.0, 0.5, 0.5]);
    }

    #[test]
    fn tie_group_anchors_at_max_value_not_transitive() {
        // Bounded-span anchor rule (v1): [1, 0.9, 0.8], tol 0.11 → 1 & 0.9 tie
        // (span 0.1), 0.8 is alone (span from max 1 is 0.2). NOT a transitive chain.
        let r = rank_round(&[1.0, 0.9, 0.8], 1, 0.11).unwrap();
        assert_eq!(r.midrank, vec![1.5, 1.5, 3.0]);
        assert_eq!(r.rank_lower, vec![1, 1, 3]);
        assert_eq!(r.rank_upper, vec![2, 2, 3]);
        assert_eq!(r.top_k_weight, vec![0.5, 0.5, 0.0]);
    }

    #[test]
    fn rank_round_is_permutation_equivariant() {
        let a = rank_round(&[3.0, 2.0, 1.0], 2, 1e-9).unwrap();
        let b = rank_round(&[1.0, 3.0, 2.0], 2, 1e-9).unwrap();
        assert_eq!(b.midrank[0], a.midrank[2]);
        assert_eq!(b.midrank[1], a.midrank[0]);
        assert_eq!(b.midrank[2], a.midrank[1]);
    }

    #[test]
    fn rank_round_rejects_bad_input() {
        assert!(rank_round(&[], 1, 1e-9).is_err());
        assert!(rank_round(&[1.0, 2.0], 0, 1e-9).is_err());
        assert!(rank_round(&[1.0, 2.0], 3, 1e-9).is_err());
        assert!(rank_round(&[1.0, f64::NAN], 1, 1e-9).is_err());
    }

    #[test]
    fn top_k_weights_sum_to_k() {
        let r = rank_round(&[5.0, 4.0, 3.0, 2.0, 1.0], 3, 1e-9).unwrap();
        let sum: f64 = r.top_k_weight.iter().sum();
        assert!((sum - 3.0).abs() < 1e-12);
        // with a boundary tie
        let r2 = rank_round(&[5.0, 3.0, 3.0, 1.0], 2, 1e-9).unwrap();
        let sum2: f64 = r2.top_k_weight.iter().sum();
        assert!((sum2 - 2.0).abs() < 1e-12);
    }

    #[test]
    fn aggregate_all_invalid_keeps_gene_dimension() {
        // g=3, B=100, all invalid: every stat array must have exactly 3 Nones.
        let s = aggregate_priority(&[], 100, 3).unwrap();
        assert_eq!(s.gene_count, 3);
        assert_eq!(s.top_k, None);
        assert_eq!((s.attempted, s.valid, s.invalid), (100, 0, 100));
        assert_eq!(s.midrank_median.len(), 3);
        assert_eq!(s.midrank_p05.len(), 3);
        assert_eq!(s.midrank_p95.len(), 3);
        assert_eq!(s.mean_top_k.len(), 3);
        assert!(s.midrank_median.iter().all(|v| v.is_none()));
        assert!(s.mean_top_k.iter().all(|v| v.is_none()));
    }

    #[test]
    fn aggregate_rejects_valid_exceeding_attempted() {
        let r = rank_round(&[3.0, 2.0, 1.0], 2, 1e-9).unwrap();
        assert!(aggregate_priority(&[r], 0, 3).is_err());
    }

    #[test]
    fn aggregate_rejects_round_gene_count_mismatch() {
        let r3 = rank_round(&[3.0, 2.0, 1.0], 2, 1e-9).unwrap(); // 3 genes
        let r2 = rank_round(&[3.0, 2.0], 1, 1e-9).unwrap(); // 2 genes
        assert!(aggregate_priority(&[r3, r2], 2, 3).is_err());
    }

    #[test]
    fn aggregate_computes_median_percentile_nonconstant() {
        // gene0 midranks across rounds: [1, 2, 3].
        let r1 = rank_round(&[3.0, 2.0, 1.0], 2, 1e-9).unwrap(); // ranks [1,2,3]
        let r2 = rank_round(&[2.0, 3.0, 1.0], 2, 1e-9).unwrap(); // ranks [2,1,3]
        let r3 = rank_round(&[1.0, 3.0, 2.0], 2, 1e-9).unwrap(); // ranks [3,1,2]
        let s = aggregate_priority(&[r1, r2, r3], 3, 3).unwrap();
        assert_eq!((s.attempted, s.valid, s.invalid), (3, 3, 0));
        assert_eq!(s.top_k, Some(2));
        assert!((s.midrank_median[0].unwrap() - 2.0).abs() < 1e-12);
        assert!((s.midrank_p05[0].unwrap() - 1.1).abs() < 1e-12);
        assert!((s.midrank_p95[0].unwrap() - 2.9).abs() < 1e-12);
        // membership weight: gene0 in top-2 in rounds 1 and 2 (rank 1,2) → mean 2/3.
        assert!((s.mean_top_k[0].unwrap() - 2.0 / 3.0).abs() < 1e-12);
    }

    #[test]
    fn aggregate_rejects_zero_gene_count() {
        assert!(aggregate_priority(&[], 10, 0).is_err());
    }

    #[test]
    fn aggregate_rejects_forged_rank_round() {
        // Publicly constructible RankRound with midrank inconsistent with bounds.
        let forged = RankRound {
            top_k: 1,
            midrank: vec![1.0, 1.0], // gene1 midrank 1.0 but bounds [2,2] → should be 2.0
            top_k_weight: vec![1.0, 0.0],
            rank_lower: vec![1, 2],
            rank_upper: vec![1, 2],
        };
        assert!(aggregate_priority(&[forged], 1, 2).is_err());
    }

    #[test]
    fn aggregate_rejects_bad_top_k() {
        let forged = RankRound {
            top_k: 5, // > gene_count 2
            midrank: vec![1.0, 2.0],
            top_k_weight: vec![1.0, 0.0],
            rank_lower: vec![1, 2],
            rank_upper: vec![1, 2],
        };
        assert!(aggregate_priority(&[forged], 1, 2).is_err());
    }
}
