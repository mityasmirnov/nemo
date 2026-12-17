//! Transcript features of a premature stop (mirror of nemo/features.py `ptc_features`).

#[derive(Debug, Clone)]
pub struct Structure {
    /// exon lengths 5' -> 3' (nt), whole transcript including UTRs
    pub exon_lens: Vec<i64>,
    /// 1-based transcript position of the first CDS nt
    pub cds_start_tx: i64,
    /// CDS length including the stop codon (nt)
    pub cds_len: i64,
}

#[derive(Debug, Clone)]
pub struct Ptc {
    pub stop_cds_nt: f64,
    pub n_exons: usize,
    pub ptc_exon: usize,
    pub ptc_exon_len: i64,
    pub n_junctions_downstream: i64,
    pub d_last_junction: f64,
    pub cds_len: i64,
    pub frac_cds: f64,
    pub nt_to_normal_stop: f64,
    pub utr3_len: i64,
    pub utr5_len: i64,
    pub single_exon: bool,
    pub last_exon: bool,
    pub within_50nt: bool,
    pub long_exon: bool,
    pub start_proximal: bool,
}

pub const LONG_EXON_NT: i64 = 407;

/// Features for one premature stop; None when the stop lies outside the CDS (a stop in the last codon is the normal stop).
pub fn ptc_features(s: &Structure, stop_cds_nt: i64) -> Option<Ptc> {
    if !(1 <= stop_cds_nt && stop_cds_nt <= s.cds_len - 3) {
        return None;
    }
    let ptc_tx = s.cds_start_tx + stop_cds_nt - 1;
    let n = s.exon_lens.len();
    let mut ends: Vec<i64> = Vec::with_capacity(n);
    let mut acc = 0i64;
    for l in &s.exon_lens {
        acc += *l;
        ends.push(acc);
    }
    // numpy searchsorted(side = left): first index with ends[idx] >= ptc_tx
    let mut ex = ends.partition_point(|e| *e < ptc_tx);
    if ex >= n {
        ex = n; // beyond the transcript: mirrors numpy (index n); callers never get here for valid structures
    }
    let last_junction: i64 = if n > 1 { ends[n - 2] } else { 0 };
    let d_last = last_junction - ptc_tx;
    let exon_len = if ex < n { s.exon_lens[ex] } else { return None };
    let single_exon = n == 1;
    let last_exon = n > 1 && ex == n - 1;
    let within_50nt = n > 1 && ex < n - 1 && d_last > 0 && d_last <= 50;
    let long_exon = exon_len > LONG_EXON_NT && !last_exon && !single_exon;
    Some(Ptc {
        stop_cds_nt: stop_cds_nt as f64,
        n_exons: n,
        ptc_exon: ex + 1,
        ptc_exon_len: exon_len,
        n_junctions_downstream: (n as i64) - 1 - (ex as i64),
        d_last_junction: d_last as f64,
        cds_len: s.cds_len,
        frac_cds: stop_cds_nt as f64 / s.cds_len as f64,
        nt_to_normal_stop: (s.cds_len - stop_cds_nt) as f64,
        utr3_len: ends[n - 1] - (s.cds_start_tx + s.cds_len - 1),
        utr5_len: s.cds_start_tx - 1,
        single_exon,
        last_exon,
        within_50nt,
        long_exon,
        start_proximal: stop_cds_nt < 150,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(lens: &[i64], cds_start: i64, cds_len: i64) -> Structure {
        Structure { exon_lens: lens.to_vec(), cds_start_tx: cds_start, cds_len }
    }

    #[test]
    fn stop_outside_cds_or_in_last_codon_is_none() {
        let t = s(&[180, 120, 150, 140, 200, 410], 60, 900);
        assert!(ptc_features(&t, 0).is_none());
        assert!(ptc_features(&t, 898).is_none()); // inside the stop codon region (cds_len - 3 = 897 is the last premature position)
        assert!(ptc_features(&t, 897).is_some());
        assert!(ptc_features(&t, 1).is_some());
    }

    #[test]
    fn rules_follow_the_python_reference() {
        // exon ends: 180 300 450 590 790 1200; coding starts at transcript position 60, 900 nt long
        let t = s(&[180, 120, 150, 140, 200, 410], 60, 900);
        let p = ptc_features(&t, 400).unwrap(); // transcript position 459: exon 4 (451-590)
        assert_eq!((p.ptc_exon, p.n_junctions_downstream, p.last_exon, p.within_50nt, p.start_proximal), (4, 2, false, false, false));
        assert_eq!(p.d_last_junction, 790.0 - 459.0);
        let p = ptc_features(&t, 700).unwrap(); // transcript position 759: 31 nt before the last junction
        assert!(p.within_50nt && !p.last_exon && p.d_last_junction == 31.0);
        let p = ptc_features(&t, 860).unwrap(); // transcript position 919: last exon
        assert!(p.last_exon && !p.within_50nt && p.d_last_junction < 0.0);
        assert!(ptc_features(&t, 100).unwrap().start_proximal && !ptc_features(&t, 150).unwrap().start_proximal);
    }

    #[test]
    fn single_exon_transcript() {
        let t = s(&[1000], 101, 600);
        let p = ptc_features(&t, 300).unwrap();
        assert!(p.single_exon && !p.last_exon && !p.within_50nt && p.n_junctions_downstream == 0 && p.d_last_junction == -(101.0 + 299.0));
        assert_eq!(p.utr3_len, 1000 - (101 + 600 - 1));
    }
}
