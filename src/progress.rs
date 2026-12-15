//! Read-only progress reporting for long steps.
//!
//! Reporting is observational: the callbacks never feed values back into a
//! computation, so enabling or disabling them cannot change results.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Receives coarse stage updates. `fraction` is in 0..=1 and is a display hint only.
pub trait Reporter: Send + Sync {
    fn stage(&self, fraction: f64, message: &str);
}

/// A reporter that discards everything, used by the library's default entry points.
pub struct Silent;
impl Reporter for Silent {
    fn stage(&self, _fraction: f64, _message: &str) {}
}

/// Calls `f(stage, fraction, message)` at most every `interval`.
pub struct Throttled<F> {
    interval: Duration,
    last: Mutex<Instant>,
    emit: F,
}

impl<F> Throttled<F>
where
    F: Fn(&str, f64, &str) + Send + Sync,
{
    pub fn new(interval: Duration, emit: F) -> Self {
        // Far enough in the past that the first update is never skipped. checked_sub
        // avoids a panic if the monotonic clock is very young.
        let start = Instant::now()
            .checked_sub(interval + Duration::from_secs(1))
            .unwrap_or_else(Instant::now);
        Throttled {
            interval,
            last: Mutex::new(start),
            emit,
        }
    }
}

impl<F> Reporter for Throttled<F>
where
    F: Fn(&str, f64, &str) + Send + Sync,
{
    fn stage(&self, fraction: f64, message: &str) {
        // Decide and update the timestamp under the lock, but call `emit` after
        // releasing it: `emit` writes a file, and parallel TOM rows must not queue
        // behind that I/O.
        let due = {
            let Ok(mut last) = self.last.lock() else { return };
            if last.elapsed() < self.interval {
                false
            } else {
                *last = Instant::now();
                true
            }
        };
        if due {
            (self.emit)("network", fraction.clamp(0.0, 1.0), message);
        }
    }
}

/// Counts completed units of parallel work and reports the running fraction.
/// `base + span * done / total` is mapped to the reported fraction.
pub struct Counter {
    done: AtomicUsize,
    total: usize,
    base: f64,
    span: f64,
    step: usize,
    label: &'static str,
    reporter: Arc<dyn Reporter>,
}

impl Counter {
    pub fn new(
        total: usize,
        base: f64,
        span: f64,
        step: usize,
        label: &'static str,
        reporter: Arc<dyn Reporter>,
    ) -> Self {
        Counter {
            done: AtomicUsize::new(0),
            total,
            base,
            span,
            step: step.max(1),
            label,
            reporter,
        }
    }

    /// Record one finished unit. Safe to call from several rayon threads.
    pub fn bump(&self) {
        let n = self.done.fetch_add(1, Ordering::Relaxed) + 1;
        if n % self.step != 0 && n != self.total {
            return;
        }
        let frac = if self.total == 0 {
            1.0
        } else {
            n as f64 / self.total as f64
        };
        self.reporter
            .stage(self.base + self.span * frac, self.label);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    struct Recorder(AtomicUsize, Mutex<Vec<(f64, String)>>);
    impl Reporter for Recorder {
        fn stage(&self, fraction: f64, message: &str) {
            self.0.fetch_add(1, Ordering::Relaxed);
            self.1.lock().unwrap().push((fraction, message.to_string()));
        }
    }

    #[test]
    fn counter_reports_only_on_steps_and_at_end() {
        let rec = Arc::new(Recorder(AtomicUsize::new(0), Mutex::new(Vec::new())));
        let c = Counter::new(10, 0.0, 1.0, 5, "tom", rec.clone());
        for _ in 0..10 {
            c.bump();
        }
        let calls = rec.1.lock().unwrap().clone();
        // Reports at 5 and at the final unit, not ten times.
        assert_eq!(calls.len(), 2, "{calls:?}");
        assert!((calls[0].0 - 0.5).abs() < 1e-9);
        assert!((calls[1].0 - 1.0).abs() < 1e-9);
    }

    #[test]
    fn counter_maps_into_its_slice() {
        let rec = Arc::new(Recorder(AtomicUsize::new(0), Mutex::new(Vec::new())));
        let c = Counter::new(2, 0.4, 0.2, 1, "x", rec.clone());
        c.bump();
        c.bump();
        let calls = rec.1.lock().unwrap().clone();
        assert!((calls[0].0 - 0.5).abs() < 1e-9);
        assert!((calls[1].0 - 0.6).abs() < 1e-9);
    }

    #[test]
    fn throttled_never_exceeds_interval() {
        let calls = Arc::new(AtomicUsize::new(0));
        let c2 = calls.clone();
        let t = Throttled::new(Duration::from_secs(60), move |_, _, _| {
            c2.fetch_add(1, Ordering::Relaxed);
        });
        for _ in 0..100 {
            t.stage(0.5, "same second");
        }
        // First call passes, the rest fall inside the interval.
        assert_eq!(calls.load(Ordering::Relaxed), 1);
    }
}
