use bio::alignment::Alignment;
use bio::alignment::pairwise::Aligner;
use debruijn::dna_string::DnaString;

/// Return a "standard" affine alignment of x to y.  This is intended to be
/// applied to the case where x is to be fully aligned to part of y.
pub fn affine_align(x: &DnaString, y: &DnaString) -> Alignment {
    let score = |a: u8, b: u8| if a == b { 1i32 } else { -1i32 };
    let mut aligner = Aligner::new(-7, -1, &score);
    aligner.semiglobal(&x.to_ascii_vec(), &y.to_ascii_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_affine_align_gap_penalty() {
        // bio 4.0 changed gap cost to gap_open + gap_extend*(n-1) for a gap of length n.
        // gap_open was adjusted from -6 to -7 so the total cost is unchanged.
        //
        // x = A^9 + T^9, y = A^9 + C^10 + T^9: optimal semiglobal alignment skips the 10 C's.
        // Expected score = 9 matches + gap(10) + 9 matches = 18 + (-7 + -1*9) = 2.
        // With wrong gap_open=-6 the score would be 3.
        let x = DnaString::from_dna_string(&("A".repeat(9) + &"T".repeat(9)));
        let y = DnaString::from_dna_string(&("A".repeat(9) + &"C".repeat(10) + &"T".repeat(9)));
        let al = affine_align(&x, &y);
        assert_eq!(al.score, 2);
    }
}
