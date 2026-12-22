//! Sequence alphabets and detection.

/// Residue alphabet of a sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Alphabet {
    Dna,
    Rna,
    Protein,
}

/// Detect the alphabet: DNA if at least 90 % of the letters are `ACGTN`, RNA if
/// the same holds with `U` replacing `T`, otherwise Protein. Non-letters are
/// ignored; an input without letters is Protein.
pub fn detect_alphabet(seq: &[u8]) -> Alphabet {
    let (mut letters, mut dna, mut rna) = (0usize, 0usize, 0usize);
    for &c in seq {
        if !c.is_ascii_alphabetic() {
            continue;
        }
        letters += 1;
        match c.to_ascii_uppercase() {
            b'A' | b'C' | b'G' | b'N' => {
                dna += 1;
                rna += 1;
            }
            b'T' => dna += 1,
            b'U' => rna += 1,
            _ => {}
        }
    }
    if letters == 0 {
        return Alphabet::Protein;
    }
    if dna * 10 >= letters * 9 {
        Alphabet::Dna
    } else if rna * 10 >= letters * 9 {
        Alphabet::Rna
    } else {
        Alphabet::Protein
    }
}
