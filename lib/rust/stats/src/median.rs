//! Median calculations.

/// A numeric type with an overflow-safe midpoint of two values.
pub trait Midpoint: Copy {
    /// Return the midpoint of `self` and `other`.
    /// Integer types round towards zero, and floating-point types return the exact mean.
    /// The calculation does not overflow.
    fn midpoint(self, other: Self) -> Self;
}

macro_rules! impl_midpoint {
    ($($t:ty),*) => {
        $(
            impl Midpoint for $t {
                fn midpoint(self, other: Self) -> Self {
                    <$t>::midpoint(self, other)
                }
            }
        )*
    };
}

impl_midpoint!(usize, i32, i64, f64);

/// Calculate the median of a sorted slice.
/// Returns the midpoint of the two middle values if the slice has an even length. The midpoint
/// of integers rounds towards zero, and the midpoint of floating-point values is the exact mean.
/// Returns None if the slice is empty.
pub fn calculate_median_of_sorted<T: Midpoint + PartialOrd>(xs: &[T]) -> Option<T> {
    let n = xs.len();
    if n == 0 {
        None
    } else if n.is_multiple_of(2) {
        let i = n / 2 - 1;
        let (x0, x1) = (xs[i], xs[i + 1]);
        assert!(x0 <= x1);
        Some(x0.midpoint(x1))
    } else {
        Some(xs[n / 2])
    }
}

/// Calculate the median of an unsorted vector.
pub fn calculate_median_of_unsorted_vec<T: Midpoint + PartialOrd>(mut xs: Vec<T>) -> Option<T> {
    let n = xs.len();
    if n == 0 {
        None
    } else if n.is_multiple_of(2) {
        let (_, &mut x0, rest) =
            xs.select_nth_unstable_by(n / 2 - 1, |a, b| a.partial_cmp(b).unwrap());
        let &x1 = rest
            .iter()
            .min_by(|a, b| a.partial_cmp(b).unwrap())
            .unwrap();
        assert!(x0 <= x1);
        Some(x0.midpoint(x1))
    } else {
        let (_, &mut median, _) =
            xs.select_nth_unstable_by(n / 2, |a, b| a.partial_cmp(b).unwrap());
        Some(median)
    }
}

/// Calculate the median of an unsorted iterator.
/// Returns the midpoint of the two middle values if there are an even number of values.
/// The midpoint of integers rounds towards zero, and the midpoint of floating-point values is the
/// exact mean.
/// Returns None if the iterator is empty.
///
/// # Panics
/// Panics if two values are not comparable, for example NaN.
pub fn calculate_median_of_unsorted<T: Midpoint + PartialOrd>(
    xs: impl IntoIterator<Item = T>,
) -> Option<T> {
    calculate_median_of_unsorted_vec(xs.into_iter().collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_calculate_median_of_sorted() {
        assert_eq!(calculate_median_of_sorted(&[] as &[usize]), None);
        assert_eq!(calculate_median_of_sorted(&[1]), Some(1));
        assert_eq!(calculate_median_of_sorted(&[1, 2]), Some(1));
        assert_eq!(calculate_median_of_sorted(&[2, 2]), Some(2));
        assert_eq!(calculate_median_of_sorted(&[1, 2, 3]), Some(2));
        assert_eq!(calculate_median_of_sorted(&[1.0, 2.0]), Some(1.5));
    }

    #[test]
    fn test_calculate_median_of_sorted_signed_rounds_towards_zero() {
        assert_eq!(calculate_median_of_sorted(&[-3, -2]), Some(-2));
        assert_eq!(calculate_median_of_sorted(&[-2, -1]), Some(-1));
        assert_eq!(calculate_median_of_sorted(&[-1, 2]), Some(0));
    }

    #[test]
    fn test_calculate_median_of_sorted_does_not_overflow() {
        assert_eq!(
            calculate_median_of_sorted(&[usize::MAX, usize::MAX]),
            Some(usize::MAX)
        );
        assert_eq!(
            calculate_median_of_sorted(&[i64::MAX, i64::MAX]),
            Some(i64::MAX)
        );
        assert_eq!(
            calculate_median_of_sorted(&[f64::MAX, f64::MAX]),
            Some(f64::MAX)
        );
        assert_eq!(
            calculate_median_of_sorted(&[-f64::MAX, f64::MAX]),
            Some(0.0)
        );
    }

    #[test]
    fn test_calculate_median_of_unsorted() {
        assert_eq!(calculate_median_of_unsorted([] as [usize; 0]), None);
        assert_eq!(calculate_median_of_unsorted([3]), Some(3));
        assert_eq!(calculate_median_of_unsorted([3, 1, 2]), Some(2));
        assert_eq!(calculate_median_of_unsorted([4, 1, 3, 2]), Some(2));
        assert_eq!(
            calculate_median_of_unsorted([4.0, 1.0, 3.0, 2.0]),
            Some(2.5)
        );
    }
}
