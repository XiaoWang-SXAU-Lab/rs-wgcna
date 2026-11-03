//! Deterministic sample resampling for bootstrap (iid / stratified).

use std::collections::HashMap;

use crate::error::{Result, WgcnaError};

/// Deterministic SplitMix64 RNG (no external rand dependency).
pub struct SplitMix64(u64);
impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        SplitMix64(seed)
    }
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    }
    /// Uniform index in `[0, n)`. Rejects a zero upper bound (0 is not a valid index).
    pub fn below(&mut self, n: usize) -> Result<usize> {
        if n == 0 {
            return Err(WgcnaError::InvalidInput(
                "random index requires a positive upper bound".into(),
            ));
        }
        Ok((self.next_u64() % n as u64) as usize)
    }
}

/// Resampling design for the bootstrap.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Resampling {
    /// Independent, identically distributed sample bootstrap.
    Iid,
    /// Stratified bootstrap preserving each stratum's sample count.
    Stratified,
}

/// Generate one resample of sample indices under the given design.
///
/// `stratum` gives, for each sample index, its stratum id (used only for
/// `Stratified`). The result is deterministic given `rng`; the SAME index set is
/// reused across every gene/trait so nothing is shuffled independently.
///
/// Errors (instead of silently degrading): zero samples, a `Stratified` design
/// whose `stratum` length does not exactly equal `n_samples`.
pub fn resample_indices(rng: &mut SplitMix64, n_samples: usize, design: &Resampling, stratum: &[usize]) -> Result<Vec<usize>> {
    if n_samples == 0 {
        return Err(WgcnaError::InvalidInput(
            "resampling requires >= 1 sample".into(),
        ));
    }
    match design {
        Resampling::Iid => (0..n_samples).map(|_| rng.below(n_samples)).collect(),
        Resampling::Stratified => {
            if stratum.len() != n_samples {
                return Err(WgcnaError::InvalidInput(format!(
                    "stratified resampling requires stratum.len() == n_samples ({} != {})",
                    stratum.len(),
                    n_samples
                )));
            }
            // Group sample indices by stratum, in first-appearance order (deterministic).
            let mut groups: Vec<Vec<usize>> = Vec::new();
            let mut gid: HashMap<usize, usize> = HashMap::new();
            for i in 0..n_samples {
                let s = stratum[i];
                let id = *gid.entry(s).or_insert_with(|| {
                    groups.push(Vec::new());
                    groups.len() - 1
                });
                groups[id].push(i);
            }
            let mut out = Vec::with_capacity(n_samples);
            for grp in &groups {
                for _ in 0..grp.len() {
                    out.push(grp[rng.below(grp.len())?]);
                }
            }
            Ok(out)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn splitmix64_is_deterministic() {
        let mut a = SplitMix64::new(42);
        let mut b = SplitMix64::new(42);
        let va: Vec<u64> = (0..8).map(|_| a.next_u64()).collect();
        let vb: Vec<u64> = (0..8).map(|_| b.next_u64()).collect();
        assert_eq!(va, vb);
    }

    #[test]
    fn below_rejects_zero_upper_bound() {
        let mut rng = SplitMix64::new(1);
        assert!(rng.below(0).is_err());
    }

    #[test]
    fn iid_resample_has_requested_length_and_valid_indices() {
        let mut rng = SplitMix64::new(7);
        let idx = resample_indices(&mut rng, 10, &Resampling::Iid, &[]).unwrap();
        assert_eq!(idx.len(), 10);
        assert!(idx.iter().all(|&i| i < 10));
    }

    #[test]
    fn stratified_resample_preserves_stratum_counts() {
        let mut rng = SplitMix64::new(3);
        // 6 samples: 4 in stratum 0, 2 in stratum 1.
        let stratum = vec![0usize, 0, 0, 0, 1, 1];
        let idx = resample_indices(&mut rng, 6, &Resampling::Stratified, &stratum).unwrap();
        assert_eq!(idx.len(), 6);
        let c0 = idx.iter().filter(|&&i| stratum[i] == 0).count();
        let c1 = idx.iter().filter(|&&i| stratum[i] == 1).count();
        assert_eq!(c0, 4);
        assert_eq!(c1, 2);
    }

    #[test]
    fn stratified_rejects_wrong_stratum_length() {
        let mut rng = SplitMix64::new(3);
        // stratum too short / too long / empty → Err, not silent fallback.
        assert!(resample_indices(&mut rng, 4, &Resampling::Stratified, &[0, 0, 0]).is_err());
        assert!(resample_indices(&mut rng, 4, &Resampling::Stratified, &[0, 0, 0, 0, 0]).is_err());
        assert!(resample_indices(&mut rng, 4, &Resampling::Stratified, &[]).is_err());
    }

    #[test]
    fn fixed_seed_multi_round_sequence_is_deterministic() {
        let mut a = SplitMix64::new(99);
        let mut b = SplitMix64::new(99);
        for _ in 0..5 {
            let ra = resample_indices(&mut a, 8, &Resampling::Iid, &[]).unwrap();
            let rb = resample_indices(&mut b, 8, &Resampling::Iid, &[]).unwrap();
            assert_eq!(ra, rb);
        }
    }
}
