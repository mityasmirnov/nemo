//! GENCODE GTF -> transcript structures (mirror of nemo/features.py `load_structures`). Plain-text GTF only (pipe `zcat file.gtf.gz` for gz).
use crate::features::Structure;
use std::collections::{HashMap, HashSet};
use std::io::BufRead;

#[derive(Debug, Clone)]
pub struct TxInfo {
    pub gene_id: String,
    pub gene_name: String,
    pub structure: Structure,
}

struct Build {
    gene_id: String,
    gene_name: String,
    plus: bool,
    first_strand_seen: bool,
    exons: Vec<(i64, i64)>,
    cds: Vec<(i64, i64)>,
    stop: bool,
}

fn attr<'a>(s: &'a str, key: &str) -> Option<&'a str> {
    let pat = format!("{} \"", key);
    let i = s.find(&pat)? + pat.len();
    let j = s[i..].find('"')?;
    Some(&s[i..i + j])
}

/// "ENST00000456328.2" -> "ENST00000456328" (letters after ENST: only 'R' and digits, like the Python regex)
fn enst(id: &str) -> Option<String> {
    let rest = id.strip_prefix("ENST")?;
    let n = rest.chars().take_while(|c| *c == 'R' || c.is_ascii_digit()).count();
    if n == 0 {
        return None;
    }
    Some(format!("ENST{}", &rest[..n]))
}

pub fn load_structures<R: BufRead>(reader: R, want: Option<&HashSet<String>>) -> HashMap<String, TxInfo> {
    let mut b: HashMap<String, Build> = HashMap::new();
    for line in reader.lines() {
        let line = match line {
            Ok(l) => l,
            Err(_) => continue,
        };
        if line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.splitn(9, '\t').collect();
        if f.len() < 9 || !(f[2] == "exon" || f[2] == "CDS" || f[2] == "stop_codon") {
            continue;
        }
        let tid = match attr(f[8], "transcript_id").and_then(enst) {
            Some(t) => t,
            None => continue,
        };
        if let Some(w) = want {
            if !w.contains(&tid) {
                continue;
            }
        }
        let e = b.entry(tid).or_insert_with(|| Build {
            gene_id: attr(f[8], "gene_id").unwrap_or("").to_string(),
            gene_name: attr(f[8], "gene_name").unwrap_or("").to_string(),
            plus: true,
            first_strand_seen: false,
            exons: Vec::new(),
            cds: Vec::new(),
            stop: false,
        });
        let (s, en) = match (f[3].parse::<i64>(), f[4].parse::<i64>()) {
            (Ok(s), Ok(en)) => (s, en),
            _ => continue,
        };
        match f[2] {
            "exon" => {
                if !e.first_strand_seen {
                    e.plus = f[6] == "+";
                    e.first_strand_seen = true;
                }
                e.exons.push((s, en));
            }
            "CDS" => e.cds.push((s, en)),
            _ => e.stop = true,
        }
    }
    let mut out = HashMap::new();
    for (tx, mut v) in b {
        if v.cds.is_empty() || v.exons.is_empty() {
            continue;
        }
        if v.plus {
            v.exons.sort();
        } else {
            v.exons.sort();
            v.exons.reverse();
        }
        let g0 = if v.plus { v.cds.iter().map(|c| c.0).min().unwrap() } else { v.cds.iter().map(|c| c.1).max().unwrap() };
        let mut t = 0i64;
        let mut tcds: Option<i64> = None;
        for (s, en) in &v.exons {
            if *s <= g0 && g0 <= *en {
                tcds = Some(t + if v.plus { g0 - s } else { en - g0 } + 1);
            }
            t += en - s + 1;
        }
        let tcds = match tcds {
            Some(x) => x,
            None => continue,
        };
        let cds_len: i64 = v.cds.iter().map(|(a, bb)| bb - a + 1).sum::<i64>() + if v.stop { 3 } else { 0 };
        let exon_lens: Vec<i64> = v.exons.iter().map(|(s, en)| en - s + 1).collect();
        out.insert(tx, TxInfo { gene_id: v.gene_id, gene_name: v.gene_name, structure: Structure { exon_lens, cds_start_tx: tcds, cds_len } });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    fn line(f: &str, a: i64, b: i64, strand: &str, tx: &str) -> String {
        format!("chr1\tH\t{f}\t{a}\t{b}\t.\t{strand}\t0\tgene_id \"ENSG1.1\"; transcript_id \"{tx}\"; gene_name \"G\";\n")
    }

    #[test]
    fn plus_and_minus_strand_structures() {
        let mut g = String::from("#comment\n");
        // plus strand: exons 100-200, 300-400; CDS 150-200, 300-349; stop codon 350-352 (inside exon 2)
        for (a, b) in [(100, 200), (300, 400)] { g += &line("exon", a, b, "+", "ENST00000000001.2"); }
        g += &line("CDS", 150, 200, "+", "ENST00000000001.2"); g += &line("CDS", 300, 349, "+", "ENST00000000001.2"); g += &line("stop_codon", 350, 352, "+", "ENST00000000001.2");
        // minus strand: same coordinates read from the right
        for (a, b) in [(100, 200), (300, 400)] { g += &line("exon", a, b, "-", "ENST00000000002.1"); }
        g += &line("CDS", 350, 400, "-", "ENST00000000002.1"); g += &line("CDS", 100, 149, "-", "ENST00000000002.1"); g += &line("stop_codon", 98, 100, "-", "ENST00000000002.1");
        let m = load_structures(Cursor::new(g), None);
        let p = &m["ENST00000000001"].structure;
        assert_eq!(p.exon_lens, vec![101, 101]);
        assert_eq!(p.cds_start_tx, 51); // 150 - 100 + 1
        assert_eq!(p.cds_len, 51 + 50 + 3);
        let n = &m["ENST00000000002"].structure;
        assert_eq!(n.exon_lens, vec![101, 101]); // minus strand: exon 300-400 first
        assert_eq!(n.cds_start_tx, 1); // coding starts at 400 = first base of the transcript
        assert_eq!(n.cds_len, 51 + 50 + 3);
        let only = load_structures(Cursor::new(line("exon", 1, 5, "+", "ENST00000000003.1")), None);
        assert!(only.is_empty()); // no CDS: skipped
    }
}
