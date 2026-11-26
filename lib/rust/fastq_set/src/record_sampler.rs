//! Bernoulli subsampling helper shared by FASTQ and BAM read iterators.

use rand::SeedableRng;
use rand::distr::{Distribution, Uniform};
use rand::rngs::SmallRng;

/// Decides, whether a read should be kept or skipped based
/// on a configured retention rate.
pub struct RecordSampler {
    rate: f64,
    rand: SmallRng,
    uniform: Uniform<f64>,
}

impl RecordSampler {
    /// Create a new `RecordSampler` with the given retention `rate` and `rand` source.
    pub fn new(rate: f64, rand: SmallRng) -> Self {
        Self {
            rate,
            rand,
            uniform: Uniform::new(0.0_f64, 1.0_f64).unwrap(),
        }
    }

    /// Return a new `RecordSampler` with a different RNG seed, keeping the current rate.
    pub fn with_seed(self, seed: u64) -> Self {
        Self::new(self.rate, SmallRng::seed_from_u64(seed))
    }

    /// Return a new `RecordSampler` with a different retention rate, keeping the current RNG state.
    pub fn with_rate(self, rate: f64) -> Self {
        Self::new(rate, self.rand)
    }

    /// Returns `true` if the record should be kept, `false` if it should be skipped.
    pub fn should_keep(&mut self) -> bool {
        self.rate >= 1.0 || self.uniform.sample(&mut self.rand) < self.rate
    }
}

impl Default for RecordSampler {
    fn default() -> Self {
        Self::new(1.0, SmallRng::seed_from_u64(0))
    }
}
