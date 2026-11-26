//! stats
#![deny(missing_docs)]

mod median;
mod nx;
mod reservoir_sampling;

pub use self::median::{
    calculate_median_of_sorted, calculate_median_of_unsorted, calculate_median_of_unsorted_vec,
};
pub use self::nx::{compute_nx, n50, n90};
pub use self::reservoir_sampling::ReservoirSampler;

/// Compute the effective diversity (inverse Simpson index) of a distribution of numbers.
pub fn effective_diversity(members: impl Iterator<Item = f64>) -> f64 {
    // inverse Simpson index
    let mut s = 0_f64;
    let mut s2 = 0_f64;
    for count in members {
        s += count;
        s2 += count.powi(2);
    }
    s.powi(2) / s2
}
