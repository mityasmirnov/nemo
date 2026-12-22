//! nemo: score / scan / compare. Plain-text GTF (use `zcat x.gtf.gz | nemo ... --gtf -`).
use nemo_core::gtf::{load_structures, TxInfo};
use nemo_core::{ptc_features, Model};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::process::exit;

fn arg(args: &[String], key: &str) -> Option<String> {
    args.iter().position(|a| a == key).and_then(|i| args.get(i + 1)).cloned()
}

fn open(path: &str) -> Box<dyn BufRead> {
    if path == "-" {
        Box::new(BufReader::new(io::stdin()))
    } else {
        Box::new(BufReader::new(File::open(path).unwrap_or_else(|e| {
            eprintln!("{}: {}", path, e);
            exit(2)
        })))
    }
}

/// gene table: gene_id (as in the GTF, with version) -> (loeuf, log2tpm); columns found by header name (loeuf optional)
fn gene_inputs(path: &str) -> HashMap<String, (f64, f64)> {
    let mut m = HashMap::new();
    let mut ig = 0usize;
    let mut il: Option<usize> = None;
    let mut it = 0usize;
    for (i, line) in open(path).lines().enumerate() {
        let line = line.unwrap();
        let f: Vec<&str> = line.split('\t').collect();
        if i == 0 {
            ig = f.iter().position(|h| *h == "gene_id").unwrap_or(0);
            il = f.iter().position(|h| *h == "loeuf");
            it = f.iter().position(|h| *h == "log2tpm").unwrap_or(f.len() - 1);
            continue;
        }
        if f.len() <= it {
            continue;
        }
        let p = |s: &str| s.parse::<f64>().unwrap_or(f64::NAN);
        m.insert(f[ig].to_string(), (il.map(|c| p(f[c])).unwrap_or(f64::NAN), p(f[it])));
    }
    m
}

fn gene_vals(g: &HashMap<String, (f64, f64)>, gene_id: &str) -> (f64, f64) {
    *g.get(gene_id).unwrap_or(&(f64::NAN, f64::NAN))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: nemo <compare|scan|score|quality> --model M.json --gtf G.gtf|- --gene-inputs T.tsv [options] (compare: --vector V.tsv [--score-col nmdnemo_score_v03] [--tol 1e-9])");
        exit(2);
    }
    let cmd = args[1].as_str();
    if cmd == "quality" {
        // transcript_id, structure quality (ok or reasons), one row per transcript with a CDS
        let gtf = arg(&args, "--gtf").unwrap_or_else(|| {
            eprintln!("--gtf required");
            exit(2)
        });
        let tx = load_structures(open(&gtf), None);
        let mut ids: Vec<&String> = tx.keys().collect();
        ids.sort();
        let out = io::stdout();
        let mut w = BufWriter::new(out.lock());
        for id in ids {
            writeln!(w, "{}\t{}", id, tx[id].quality).unwrap();
        }
        return;
    }
    let model = Model::from_file(&arg(&args, "--model").unwrap_or_else(|| {
        eprintln!("--model required");
        exit(2)
    }))
    .unwrap_or_else(|e| {
        eprintln!("model: {}", e);
        exit(2)
    });
    eprintln!("nemo model {} ({} numbers, {} kind)", model.version, model.features.len(), model.kind());
    let genes = arg(&args, "--gene-inputs").map(|p| gene_inputs(&p)).unwrap_or_default();
    let gtf_path = arg(&args, "--gtf").unwrap_or_else(|| {
        eprintln!("--gtf required");
        exit(2)
    });
    match cmd {
        "compare" => {
            let vec_path = arg(&args, "--vector").unwrap_or_else(|| {
                eprintln!("--vector required");
                exit(2)
            });
            let tol: f64 = arg(&args, "--tol").and_then(|s| s.parse().ok()).unwrap_or(1e-9);
            let score_col = arg(&args, "--score-col").unwrap_or_else(|| "nmdnemo_score".to_string()); // v0.3 vector column: nmdnemo_score_v03
            let rows: Vec<String> = open(&vec_path).lines().map(|l| l.unwrap()).collect();
            let head: Vec<&str> = rows[0].split('\t').collect();
            let col = |n: &str| head.iter().position(|h| *h == n);
            let (ct, cs, cgid, csc) = (col("transcript_id").unwrap(), col("stop_cds_nt").unwrap(), col("gene_id").unwrap(), col(&score_col).unwrap_or_else(|| {
                eprintln!("vector has no column {}", score_col);
                exit(2)
            }));
            let want: HashSet<String> = rows[1..].iter().map(|r| r.split('\t').nth(ct).unwrap().split('.').next().unwrap().to_string()).collect();
            let tx: HashMap<String, TxInfo> = load_structures(open(&gtf_path), Some(&want));
            let (mut n, mut bad, mut maxd) = (0usize, 0usize, 0f64);
            let mut first: Option<String> = None;
            for r in &rows[1..] {
                let f: Vec<&str> = r.split('\t').collect();
                n += 1;
                let t = f[ct].split('.').next().unwrap();
                let stop: i64 = f[cs].parse::<f64>().unwrap() as i64;
                let info = match tx.get(t) {
                    Some(i) => i,
                    None => {
                        bad += 1;
                        first.get_or_insert(format!("row {}: transcript {} not in the GTF", n, t));
                        continue;
                    }
                };
                let p = match ptc_features(&info.structure, stop) {
                    Some(p) => p,
                    None => {
                        bad += 1;
                        first.get_or_insert(format!("row {}: {} stop {} not a premature stop", n, t, stop));
                        continue;
                    }
                };
                let (lo, tp) = gene_vals(&genes, f[cgid]);
                let vals = model.values(&p, lo, tp);
                let mut row_bad = false;
                for (i, name) in model.features.iter().enumerate() {
                    if let Some(c) = col(&format!("x_{}", name)) {
                        let exp = f[c].parse::<f64>().unwrap_or(f64::NAN);
                        let got = vals[i];
                        let d = if exp.is_nan() && got.is_nan() { 0.0 } else if exp.is_nan() != got.is_nan() { f64::INFINITY } else { (exp - got).abs() };
                        if d > maxd {
                            maxd = d;
                        }
                        if d > tol {
                            row_bad = true;
                            first.get_or_insert(format!("row {} column x_{}: expected {} got {}", n, name, exp, got));
                        }
                    }
                }
                let sc = model.score(&vals);
                let exp = f[csc].parse::<f64>().unwrap();
                let d = (exp - sc).abs();
                if d > maxd {
                    maxd = d;
                }
                if d > tol {
                    row_bad = true;
                    first.get_or_insert(format!("row {} column {}: expected {} got {}", n, score_col, exp, sc));
                }
                if row_bad {
                    bad += 1;
                }
            }
            println!("rows {} mismatching {} max abs diff {:e} (tolerance {:e})", n, bad, maxd, tol);
            if let Some(m) = first {
                println!("first mismatch: {}", m);
                exit(1);
            }
        }
        "scan" => {
            let every: i64 = arg(&args, "--every").and_then(|s| s.parse().ok()).unwrap_or(7);
            let want: Option<HashSet<String>> = arg(&args, "--ids").map(|p| open(&p).lines().map(|l| l.unwrap().trim().split('.').next().unwrap().to_string()).filter(|l| !l.is_empty()).collect());
            let t0 = std::time::Instant::now();
            let tx = load_structures(open(&gtf_path), want.as_ref());
            let t_parse = t0.elapsed().as_secs_f64();
            let t1 = std::time::Instant::now();
            let mut ids: Vec<&String> = tx.keys().collect();
            ids.sort();
            let out = io::stdout();
            let mut w = BufWriter::new(out.lock());
            let mut n = 0u64;
            for id in ids {
                let info = &tx[id];
                let (lo, tp) = gene_vals(&genes, &info.gene_id);
                let mut stop = 1i64;
                while stop <= info.structure.cds_len - 3 {
                    if let Some(p) = ptc_features(&info.structure, stop) {
                        let s = model.score(&model.values(&p, lo, tp));
                        writeln!(w, "{}\t{}\t{}", id, stop, s).unwrap();
                        n += 1;
                    }
                    stop += every;
                }
            }
            eprintln!("scored {} stops; gtf parse {:.2} s, features + score + write {:.2} s", n, t_parse, t1.elapsed().as_secs_f64());
        }
        "score" => {
            let inp = arg(&args, "--in").unwrap_or_else(|| {
                eprintln!("--in required (TSV: transcript_id stop_cds_nt)");
                exit(2)
            });
            let tx = load_structures(open(&gtf_path), None);
            println!("transcript_id\tstop_cds_nt\tnmdnemo");
            for (i, line) in open(&inp).lines().enumerate() {
                let line = line.unwrap();
                if i == 0 {
                    continue;
                }
                let f: Vec<&str> = line.split('\t').collect();
                let t = f[0].split('.').next().unwrap();
                let stop: i64 = f[1].parse::<f64>().unwrap() as i64;
                match tx.get(t).and_then(|info| ptc_features(&info.structure, stop).map(|p| (info, p))) {
                    Some((info, p)) => {
                        let (lo, tp) = gene_vals(&genes, &info.gene_id);
                        println!("{}\t{}\t{}", f[0], stop, model.score(&model.values(&p, lo, tp)));
                    }
                    None => println!("{}\t{}\tNA", f[0], stop),
                }
            }
        }
        _ => {
            eprintln!("unknown command {}", cmd);
            exit(2)
        }
    }
}
