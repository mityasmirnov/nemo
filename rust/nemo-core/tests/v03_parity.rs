//! Parity with the Python reference on tests/fixtures/v03_parity.tsv (200 rows of the nine numbers, nan = missing; scores of v0.3 and v0.2 from
//! `rust/tools/make_v03_fixture.py`). Reads the shipped models from ../../nemo/data. Tolerance 1e-12.
use nemo_core::Model;

const TOL: f64 = 1e-12;

fn check(model_file: &str, score_col: &str) -> (usize, f64) {
    let dir = env!("CARGO_MANIFEST_DIR");
    let model = Model::from_file(&format!("{}/../../nemo/data/{}", dir, model_file)).unwrap_or_else(|e| panic!("{}: {}", model_file, e));
    let text = std::fs::read_to_string(format!("{}/tests/fixtures/v03_parity.tsv", dir)).expect("fixture");
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| head.iter().position(|h| *h == n).unwrap_or_else(|| panic!("fixture column {}", n));
    let idx: Vec<usize> = model.features.iter().map(|f| col(f)).collect();
    let sc = col(score_col);
    let (mut n, mut maxd) = (0usize, 0f64);
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        let values: Vec<f64> = idx.iter().map(|i| f[*i].parse::<f64>().unwrap()).collect();
        let want: f64 = f[sc].parse().unwrap();
        let d = (model.score(&values) - want).abs();
        assert!(d <= TOL, "{} row {}: rust {} python {} (diff {:e}) values {:?}", model_file, n + 1, model.score(&values), want, d, values);
        maxd = maxd.max(d);
        n += 1;
    }
    (n, maxd)
}

#[test]
fn v03_spline_matches_python() {
    let (n, maxd) = check("nemo_open_v0.3.json", "score_v0.3");
    println!("v0.3: {} rows, max abs diff {:e}", n, maxd);
    assert_eq!(n, 200);
}

#[test]
fn v02_linear_still_matches_python() {
    let (n, maxd) = check("nemo_open_v0.2.json", "score_v0.2");
    println!("v0.2: {} rows, max abs diff {:e}", n, maxd);
    assert_eq!(n, 200);
}

#[test]
fn model_kind_follows_the_spline_key() {
    let dir = env!("CARGO_MANIFEST_DIR");
    let v3 = Model::from_file(&format!("{}/../../nemo/data/nemo_open_v0.3.json", dir)).unwrap();
    let v2 = Model::from_file(&format!("{}/../../nemo/data/nemo_open_v0.2.json", dir)).unwrap();
    assert_eq!((v3.kind(), v3.coef.len(), v3.version.as_str()), ("spline", 29, "nemo-spline-0.3"));
    assert_eq!((v2.kind(), v2.coef.len(), v2.version.as_str()), ("linear", 9, "nemo-sparse-0.2"));
}
