//! The NMDNemo model: a versioned JSON file with the feature list, coefficients, intercept and medians. Two kinds, picked by the presence of the
//! "spline" key: linear (v0.1 / v0.2: score = intercept + sum coef x value) and spline (v0.3: continuous numbers through a cubic B-spline basis).
use crate::features::Ptc;
use crate::json::{self, Json};
use crate::spline::{Spline, SplineBlock, MAX_KNOTS};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Model {
    pub version: String,
    pub features: Vec<String>,
    pub coef: Vec<f64>,
    pub intercept: f64,
    pub medians: HashMap<String, f64>,
    /// Some for a v0.3 spline model; `coef` is then ordered continuous blocks first, then flags (see `Spline`)
    pub spline: Option<Spline>,
}

impl Model {
    pub fn from_json_str(text: &str) -> Result<Model, String> {
        let j = json::parse(text)?;
        let version = j.get("version").and_then(Json::as_str).unwrap_or("").to_string();
        let features: Vec<String> = j
            .get("features")
            .and_then(Json::as_arr)
            .ok_or("missing features")?
            .iter()
            .map(|x| x.as_str().map(|s| s.to_string()).ok_or("feature name".to_string()))
            .collect::<Result<_, _>>()?;
        let coef: Vec<f64> = j
            .get("coef")
            .and_then(Json::as_arr)
            .ok_or("missing coef")?
            .iter()
            .map(|x| x.as_f64().ok_or("coef value".to_string()))
            .collect::<Result<_, _>>()?;
        let intercept = j.get("intercept").and_then(Json::as_f64).ok_or("missing intercept")?;
        let mut medians = HashMap::new();
        if let Some(Json::Obj(m)) = j.get("medians") {
            for (k, v) in m {
                medians.insert(k.clone(), v.as_f64().ok_or("median value")?);
            }
        }
        for f in &features {
            if !medians.contains_key(f) {
                return Err(format!("no median for {}", f));
            }
        }
        let spline = match j.get("spline") {
            None => {
                if coef.len() != features.len() {
                    return Err("coef and features differ in length".to_string());
                }
                None
            }
            Some(s) => {
                let sp = parse_spline(s, &features)?;
                if coef.len() != sp.n_coef() {
                    return Err(format!("coef has {} values, the spline design has {} columns", coef.len(), sp.n_coef()));
                }
                Some(sp)
            }
        };
        Ok(Model { version, features, coef, intercept, medians, spline })
    }

    pub fn from_file(path: &str) -> Result<Model, String> {
        let t = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
        Model::from_json_str(&t)
    }

    /// The numbers of this model for one stop, in model order; NaN where missing (gene numbers may be NaN).
    pub fn values(&self, p: &Ptc, loeuf: f64, log2tpm: f64) -> Vec<f64> {
        self.features.iter().map(|f| feature_value(f, p, loeuf, log2tpm)).collect()
    }

    /// "linear" or "spline"
    pub fn kind(&self) -> &'static str {
        if self.spline.is_some() {
            "spline"
        } else {
            "linear"
        }
    }

    /// Linear: intercept + sum(coef x value), NaN replaced by the stored median, summed left to right.
    /// Spline (v0.3): intercept + sum(coef x design column); missing (NaN, +-inf) numbers are replaced by the median BEFORE the basis (as `NemoSpline.score`).
    pub fn score(&self, values: &[f64]) -> f64 {
        if let Some(sp) = &self.spline {
            return self.intercept + sp.dot(&self.coef, |i| if values[i].is_finite() { values[i] } else { self.medians[&self.features[i]] });
        }
        let mut s = self.intercept;
        for (i, f) in self.features.iter().enumerate() {
            let v = if values[i].is_nan() { self.medians[f] } else { values[i] };
            s += self.coef[i] * v;
        }
        s
    }
}

fn parse_spline(j: &Json, features: &[String]) -> Result<Spline, String> {
    let degree = j.get("degree").and_then(Json::as_f64).ok_or("spline: missing degree")?;
    if !(1.0..=5.0).contains(&degree) || degree.fract() != 0.0 {
        return Err(format!("spline: degree {} not supported (1..5)", degree));
    }
    let degree = degree as usize;
    let names = |key: &str| -> Result<Vec<String>, String> {
        j.get(key)
            .and_then(Json::as_arr)
            .ok_or(format!("spline: missing {}", key))?
            .iter()
            .map(|x| x.as_str().map(|s| s.to_string()).ok_or(format!("spline: {} name", key)))
            .collect()
    };
    let position = |name: &str| features.iter().position(|f| f == name).ok_or(format!("spline: {} is not a model feature", name));
    let (cont, bin) = (names("continuous")?, names("binary")?);
    let knots = j.get("knots").ok_or("spline: missing knots")?;
    let mut continuous = Vec::new();
    for name in &cont {
        let t: Vec<f64> = knots
            .get(name)
            .and_then(Json::as_arr)
            .ok_or(format!("spline: no knots for {}", name))?
            .iter()
            .map(|x| x.as_f64().ok_or(format!("spline: knot value of {}", name)))
            .collect::<Result<_, _>>()?;
        let n = t.len();
        if n < 2 * degree + 2 || n > MAX_KNOTS || t.windows(2).any(|w| w[0] > w[1]) || !(t[degree] < t[n - degree - 1]) {
            return Err(format!("spline: bad knot vector for {} (length {}, degree {})", name, n, degree));
        }
        continuous.push(SplineBlock { name: name.clone(), idx: position(name)?, knots: t });
    }
    let mut binary = Vec::new();
    for name in &bin {
        binary.push((name.clone(), position(name)?));
    }
    let mut all: Vec<&String> = cont.iter().chain(bin.iter()).collect();
    all.sort();
    if all.windows(2).any(|w| w[0] == w[1]) {
        return Err("spline: a feature is listed twice".to_string());
    }
    Ok(Spline { degree, continuous, binary })
}

/// Mirror of nemo.model.design(): the named numbers computed from the transcript features.
pub fn feature_value(name: &str, p: &Ptc, loeuf: f64, log2tpm: f64) -> f64 {
    let b = |x: bool| if x { 1.0 } else { 0.0 };
    match name {
        "log_stop" => p.stop_cds_nt.ln(),
        "last_exon" => b(p.last_exon),
        "within_50" => b(p.within_50nt),
        "single_exon" => b(p.single_exon),
        "start_prox" => b(p.start_proximal),
        "d_last" => {
            let d = p.d_last_junction;
            let sg = if d > 0.0 { 1.0 } else if d < 0.0 { -1.0 } else { 0.0 };
            sg * d.abs().ln_1p()
        }
        "log_exon_len" => (p.ptc_exon_len as f64).ln(),
        "n_junc_down" => (p.n_junctions_downstream.min(30)) as f64,
        "frac_cds" => p.frac_cds,
        "loeuf" => loeuf,
        "log2tpm" => log2tpm,
        _ => f64::NAN,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::features::{ptc_features, Structure};

    const M: &str = r#"{"version": "t", "features": ["last_exon", "log2tpm"], "coef": [-0.5, 0.01], "intercept": 0.7, "medians": {"last_exon": 0.0, "log2tpm": 3.0}, "knots": null}"#;

    #[test]
    fn score_and_median_fill() {
        let m = Model::from_json_str(M).unwrap();
        let t = Structure { exon_lens: vec![200, 300, 500], cds_start_tx: 1, cds_len: 900 };
        let last = ptc_features(&t, 700).unwrap(); // transcript position 700: exon 3 -> last exon
        let v = m.values(&last, f64::NAN, 4.0);
        assert!((m.score(&v) - (0.7 - 0.5 + 0.04)).abs() < 1e-15);
        let v = m.values(&last, f64::NAN, f64::NAN); // missing expression -> median 3.0
        assert!((m.score(&v) - (0.7 - 0.5 + 0.03)).abs() < 1e-15);
    }

    // spline model: one continuous number "a" (uniform knots 0..12, data range [3, 9], 8 columns) and one flag
    const SP: &str = r#"{"version": "s", "features": ["a", "flag"], "coef": [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 2.0], "intercept": 1.0, "medians": {"a": 5.5, "flag": 0.0}, "knots": null,
        "spline": {"degree": 3, "continuous": ["a"], "binary": ["flag"], "knots": {"a": [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]}}}"#;

    #[test]
    fn spline_kind_from_the_spline_key() {
        let m = Model::from_json_str(SP).unwrap();
        assert_eq!((m.kind(), m.coef.len(), m.spline.as_ref().unwrap().n_coef()), ("spline", 9, 9));
        assert_eq!(Model::from_json_str(M).unwrap().kind(), "linear");
        // x = 5.5 is the middle of the interval [5, 6): columns 2..5 weigh 1/48, 23/48, 23/48, 1/48
        let w = |f: f64| 1.0 + (0.3 + 0.6) / 48.0 + (0.4 + 0.5) * 23.0 / 48.0 + 2.0 * f;
        assert!((m.score(&[5.5, 0.0]) - w(0.0)).abs() < 1e-15);
        assert!((m.score(&[5.5, 1.0]) - w(1.0)).abs() < 1e-15);
        assert!((m.score(&[f64::NAN, 1.0]) - w(1.0)).abs() < 1e-15, "missing number -> median before the basis");
        assert!((m.score(&[f64::INFINITY, f64::NAN]) - w(0.0)).abs() < 1e-15, "non-finite number and missing flag -> medians");
        // constant extrapolation: far outside the range = the value at the end of the range
        assert_eq!(m.score(&[-50.0, 0.0]), m.score(&[3.0, 0.0]));
        assert_eq!(m.score(&[50.0, 0.0]), m.score(&[9.0, 0.0]));
    }

    #[test]
    fn bad_spline_models_are_rejected() {
        let bad = |from: &str, to: &str| Model::from_json_str(&SP.replace(from, to)).is_err();
        assert!(bad("0.7, 0.8, 2.0]", "0.7, 2.0]"), "coef length");
        assert!(bad("\"continuous\": [\"a\"]", "\"continuous\": [\"zz\"]"), "unknown feature");
        assert!(bad("\"binary\": [\"flag\"]", "\"binary\": [\"a\"]"), "feature twice");
        assert!(bad("\"degree\": 3", "\"degree\": 2.5"), "fractional degree");
        assert!(bad("[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]", "[0, 1, 2, 3, 4, 5, 6, 8, 7, 9, 10, 11, 12]"), "unsorted knots");
        assert!(bad("[0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]", "[0, 1, 2, 3, 4, 5, 6]"), "too few knots");
        assert!(bad("\"spline\": {", "\"spline\": 1, \"x\": {"), "spline not an object");
    }

    #[test]
    fn bad_models_are_rejected() {
        assert!(Model::from_json_str(r#"{"features": ["a"], "coef": [1, 2], "intercept": 0, "medians": {"a": 0}}"#).is_err());
        assert!(Model::from_json_str(r#"{"features": ["a"], "coef": [1], "intercept": 0, "medians": {}}"#).is_err());
    }
}
