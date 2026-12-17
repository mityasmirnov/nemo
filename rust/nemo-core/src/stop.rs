//! Mis-spliced mRNA and new stops (mirror of nemo.features.after_removal / mutant_stop / stop_status).
use crate::features::Structure;

/// Structure of the mis-spliced mRNA that lacks transcript interval a..b (1-based, inclusive): exon lengths lose the removed
/// bases (an emptied exon disappears), the CDS loses its removed coding bases, a removed 5'UTR part moves the CDS start.
pub fn after_removal(s: &Structure, a: i64, b: i64) -> Structure {
    let mut lens = Vec::with_capacity(s.exon_lens.len());
    let mut acc = 0i64;
    for n in &s.exon_lens {
        let (st, en) = (acc + 1, acc + n);
        acc += n;
        let overlap = (b.min(en) - a.max(st) + 1).max(0);
        let m = n - overlap;
        if m > 0 {
            lens.push(m);
        }
    }
    let c1 = s.cds_start_tx;
    let c2 = c1 + s.cds_len - 1;
    let removed_cds = (b.min(c2) - a.max(c1) + 1).max(0);
    let removed_5utr = if a < c1 { (b.min(c1 - 1) - a + 1).max(0) } else { 0 };
    Structure { exon_lens: lens, cds_start_tx: c1 - removed_5utr, cds_len: s.cds_len - removed_cds }
}

/// First in-frame stop (1-based CDS position of its first nt) of the mutant CDS, searched from the codon holding the variant.
/// `cs`, `ce`: VEP cds_start / cds_end (an insertion has cs = ce + 1); `alt`: allele on the transcript strand ("" when deleted).
pub fn mutant_stop(cds: &[u8], cs: i64, ce: i64, alt: &str) -> Option<i64> {
    if cs < 1 || (cs - 1) as usize > cds.len() {
        return None;
    }
    let mut m: Vec<u8> = cds[..(cs - 1) as usize].to_vec();
    m.extend_from_slice(alt.as_bytes());
    m.extend_from_slice(&cds[(ce.max(0) as usize).min(cds.len())..]);
    let mut i = (3 * ((cs - 1) / 3)) as usize;
    while i + 3 <= m.len() {
        let c = [m[i].to_ascii_uppercase(), m[i + 1].to_ascii_uppercase(), m[i + 2].to_ascii_uppercase()];
        if c == *b"TAA" || c == *b"TAG" || c == *b"TGA" {
            return Some(i as i64 + 1);
        }
        i += 3;
    }
    None
}

/// Where the new stop lies relative to the original CDS.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StopStatus {
    /// a premature stop inside the CDS: scored
    Premature,
    /// the new stop is the normal stop codon or lies beyond it. A defensive branch: not produced on VEP rows (a stop_gained stop is
    /// always before the normal stop; a net +1 / +2 frameshift never makes a stop at cds_len - 2; net -1 / -2 leaves an incomplete codon;
    /// insertions inside the stop codon are called stop_retained_variant), reachable only from direct calls of `mutant_stop`.
    AtNormalStop,
    /// no stop in the mutant CDS (the reading frame runs on into the 3' UTR)
    NoStop,
}

impl StopStatus {
    pub fn as_str(&self) -> &'static str {
        match self {
            StopStatus::Premature => "premature",
            StopStatus::AtNormalStop => "at_normal_stop",
            StopStatus::NoStop => "no_stop",
        }
    }
}

pub fn stop_status(p: Option<i64>, cds_len: i64) -> StopStatus {
    match p {
        None => StopStatus::NoStop,
        Some(p) if p >= 1 && p <= cds_len - 3 => StopStatus::Premature,
        Some(_) => StopStatus::AtNormalStop,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn removal_matches_the_python_reference() {
        let s = Structure { exon_lens: vec![200, 100, 300], cds_start_tx: 21, cds_len: 500 };
        let m = after_removal(&s, 201, 300); // the whole second exon
        assert_eq!((m.exon_lens, m.cds_start_tx, m.cds_len), (vec![200, 300], 21, 400));
        let m = after_removal(&s, 5, 14); // part of the 5'UTR
        assert_eq!((m.exon_lens, m.cds_start_tx, m.cds_len), (vec![190, 100, 300], 11, 500));
        let m = after_removal(&s, 190, 230); // across the first junction, into the CDS
        assert_eq!((m.exon_lens, m.cds_start_tx, m.cds_len), (vec![189, 70, 300], 21, 500 - 41));
    }

    #[test]
    fn stops_and_status() {
        let cds = b"ATGAAACAGTTTGGGTAA";
        assert_eq!(mutant_stop(cds, 7, 7, "T"), Some(7));
        assert_eq!(mutant_stop(cds, 4, 4, ""), None);
        assert_eq!(mutant_stop(cds, 7, 6, "TAA"), Some(7));
        assert_eq!(stop_status(Some(7), 18), StopStatus::Premature);
        assert_eq!(stop_status(Some(16), 18), StopStatus::AtNormalStop);
        assert_eq!(stop_status(None, 18), StopStatus::NoStop);
    }

    #[test]
    fn status_fixtures_for_vep_rows() {
        // ATG AAA TTT GGG CAG TAA (18 nt, normal stop codon at 16-18)
        let cds = b"ATGAAATTTGGGCAGTAA";
        let n = cds.len() as i64;
        // stop_gained at the last sense codon: CAG -> TAG (C>T at 13): the new stop starts at 13 = cds_len - 5, a premature stop
        let p = mutant_stop(cds, 13, 13, "T");
        assert_eq!((p, stop_status(p, n)), (Some(13), StopStatus::Premature));
        // 1-nt insertion of A inside the normal stop codon (TAA -> TAAA): the frame meets the normal stop at 16 and no earlier one
        let p = mutant_stop(cds, 17, 16, "A");
        assert_eq!((p, stop_status(p, n)), (Some(16), StopStatus::AtNormalStop));
        // the same with G (TAA -> TGAA: TGA is a stop codon starting at 16): also the normal stop codon position
        let p = mutant_stop(cds, 17, 16, "G");
        assert_eq!((p, stop_status(p, n)), (Some(16), StopStatus::AtNormalStop));
        // 1-nt deletion in the middle: the shifted frame never meets a stop in the CDS (the stop lies in the 3' UTR)
        let p = mutant_stop(cds, 7, 7, "");
        assert_eq!((p, stop_status(p, n)), (None, StopStatus::NoStop));
        // a stop exactly at cds_len - 3 is still premature (it is the last base position a mutant stop may start on)
        assert_eq!(stop_status(Some(n - 3), n), StopStatus::Premature);
        assert_eq!(stop_status(Some(n - 2), n), StopStatus::AtNormalStop);
    }
}
