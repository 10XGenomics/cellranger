use anyhow::{Context, Result};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::str::FromStr;

/// Read a text file with one record per line into a vector of records.
pub fn load_txt<T: FromStr>(path: &Path) -> Result<Vec<T>>
where
    <T as FromStr>::Err: Sync + Send + std::error::Error + 'static,
{
    BufReader::new(File::open(path).with_context(|| path.display().to_string())?)
        .lines()
        .map(|line| Ok(line?.parse::<T>()?))
        .collect()
}

/// Bisection direction
#[derive(Eq, PartialEq, Debug, Clone, Copy)]
pub enum BisectDirection {
    /// Bisect left
    Left,
    /// Bisect right
    Right,
}

/// Below this length, a linear scan outperforms `binary_search_by_key`: binary search always
/// pays for a fixed ~log2(len) rounds of pointer-chasing regardless of how small `haystack` is,
/// while a linear scan over a handful of elements stays sequential and cache-resident.
const LINEAR_SCAN_THRESHOLD: usize = 16;

/// Perform binary search/bisect on a sorted slice using a key extraction function.
pub fn bisect<T, U, F>(haystack: &[T], needle: U, key_func: &F, direction: BisectDirection) -> usize
where
    U: Ord,
    F: Fn(&T) -> U,
{
    // NOTE: assumes that input is sorted by key_func
    if haystack.len() <= LINEAR_SCAN_THRESHOLD {
        return match direction {
            BisectDirection::Left => haystack.iter().position(|x| key_func(x) >= needle),
            BisectDirection::Right => haystack.iter().position(|x| key_func(x) > needle),
        }
        .unwrap_or(haystack.len());
    }
    // `partition_point` returns the boundary between the elements satisfying the predicate and
    // those that do not, which is exactly the insertion point on the requested side of any run
    // of elements equal to `needle`.
    match direction {
        BisectDirection::Left => haystack.partition_point(|x| key_func(x) < needle),
        BisectDirection::Right => haystack.partition_point(|x| key_func(x) <= needle),
    }
}

/// Find intersection of two sorted, deduped vectors
pub fn intersect_vecs<T: PartialOrd + Eq + Clone>(x: &[T], y: &[T]) -> Vec<T> {
    let mut i = 0;
    let mut j = 0;
    let mut result = Vec::new();

    while i < x.len() && j < y.len() {
        if x[i] < y[j] {
            i += 1;
        } else if y[j] < x[i] {
            j += 1;
        } else {
            result.push(x[i].clone());
            i += 1;
            j += 1;
        }
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bisect_against_brute_force() {
        // `Left` is the number of keys strictly less than the needle; `Right` is the number
        // less than or equal to it.
        fn brute_force(v: &[i64], needle: i64, direction: BisectDirection) -> usize {
            v.iter()
                .filter(|&&x| match direction {
                    BisectDirection::Left => x < needle,
                    BisectDirection::Right => x <= needle,
                })
                .count()
        }

        let id = |x: &i64| *x;
        for len in [0_usize, 1, 2, 15, 16, 17, 40, 200, 1000] {
            for run_len in [1_usize, 2, 3, 7] {
                // Each distinct value is repeated `run_len` times, so a needle that ties does
                // so against a whole run rather than a single element. Values step by two, so
                // sweeping consecutive needles lands alternately on a value and in the gap
                // between two runs. For run_len = 2 and len = 7 this is:
                //     [0, 0, 2, 2, 4, 4, 6]
                let v: Vec<i64> = (0..len).map(|i| 2 * (i / run_len) as i64).collect();
                let last = v.last().copied().unwrap_or(0);
                // One needle below the first value and one above the last, so the empty and
                // full answers are covered too.
                for needle in -1..=last + 1 {
                    for direction in [BisectDirection::Left, BisectDirection::Right] {
                        assert_eq!(
                            bisect(&v, needle, &id, direction),
                            brute_force(&v, needle, direction),
                            "len={len} run_len={run_len} needle={needle} direction={direction:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn test_bisect() {
        let v = [-1, -1, 0, 2, 4];
        let id = |x: &i32| *x;
        assert_eq!(bisect(&v, -2, &id, BisectDirection::Left), 0);
        assert_eq!(bisect(&v, -2, &id, BisectDirection::Right), 0);
        assert_eq!(bisect(&v, -1, &id, BisectDirection::Left), 0);
        assert_eq!(bisect(&v, -1, &id, BisectDirection::Right), 2);
        assert_eq!(bisect(&v, 0, &id, BisectDirection::Left), 2);
        assert_eq!(bisect(&v, 0, &id, BisectDirection::Right), 3);
        assert_eq!(bisect(&v, 3, &id, BisectDirection::Left), 4);
        assert_eq!(bisect(&v, 3, &id, BisectDirection::Right), 4);
        assert_eq!(bisect(&v, 5, &id, BisectDirection::Left), 5);
        assert_eq!(bisect(&v, 5, &id, BisectDirection::Right), 5);
        // NOTE: input is assumed to be sorted by key_func, so only apply functions that maintain sort
        let minus = |x: &i32| (*x) - 1;
        assert_eq!(bisect(&v, 0, &minus, BisectDirection::Left), 3);
        assert_eq!(bisect(&v, 0, &minus, BisectDirection::Right), 3);
    }

    #[test]
    fn test_bisect_linear_vs_binary_search() {
        // `v` is short enough to take the linear-scan path.
        let v = [-1, -1, 0, 2, 4];
        assert!(v.len() <= LINEAR_SCAN_THRESHOLD);
        let id = |x: &i32| *x;

        // Pad `v` with a run of sentinel values on each side so the whole slice is longer
        // than LINEAR_SCAN_THRESHOLD (forcing the binary_search_by_key path), while every
        // core needle below is still ordered strictly between the sentinels. Bisecting on
        // any core needle should then land at the same relative position, offset by the
        // length of the prefix.
        let prefix_len = 6;
        let suffix_len = 6;
        let padded: Vec<i32> = std::iter::repeat_n(-100, prefix_len)
            .chain(v)
            .chain(std::iter::repeat_n(100, suffix_len))
            .collect();
        assert!(padded.len() > LINEAR_SCAN_THRESHOLD);

        for (needle, direction, expected_in_v) in [
            (-2, BisectDirection::Left, 0),
            (-2, BisectDirection::Right, 0),
            (-1, BisectDirection::Left, 0),
            (-1, BisectDirection::Right, 2),
            (0, BisectDirection::Left, 2),
            (0, BisectDirection::Right, 3),
            (3, BisectDirection::Left, 4),
            (3, BisectDirection::Right, 4),
            (5, BisectDirection::Left, 5),
            (5, BisectDirection::Right, 5),
        ] {
            assert_eq!(bisect(&v, needle, &id, direction), expected_in_v);
            assert_eq!(
                bisect(&padded, needle, &id, direction),
                expected_in_v + prefix_len
            );
        }

        // Also exercise ties that span a long run of identical elements on the binary-search
        // path (the prefix/suffix sentinels themselves).
        assert_eq!(bisect(&padded, -100, &id, BisectDirection::Left), 0);
        assert_eq!(
            bisect(&padded, -100, &id, BisectDirection::Right),
            prefix_len
        );
        assert_eq!(
            bisect(&padded, 100, &id, BisectDirection::Left),
            prefix_len + v.len()
        );
        assert_eq!(
            bisect(&padded, 100, &id, BisectDirection::Right),
            padded.len()
        );
    }

    #[test]
    fn test_intersect() {
        assert_eq!(intersect_vecs(&[0u64, 1], &[2, 3]), Vec::<u64>::new());
        assert_eq!(intersect_vecs(&[0, 2, 4], &[1, 2, 5]), vec![2]);
    }
}
