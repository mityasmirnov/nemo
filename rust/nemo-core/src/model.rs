//! The linear NMDNemo model: a versioned JSON file with the feature list, coefficients, intercept and medians.
use crate::features::Ptc;
use crate::json::{self, Json};
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Model {
    pub version: String,
    pub features: Vec<String>,
    pub coef: Vec<f64>,
    pub intercept: f64,
    pub medians: HashMap<String, f64>,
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
        if coef.len() != features.len() {
            return Err("coef and features differ in length".to_string());
        }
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
        Ok(Model { version, features, coef, intercept, medians })
    }

    pub fn from_file(path: &str) -> Result<Model, String> {
        let t = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
        Model::from_json_str(&t)
    }

    /// The numbers of this model for one stop, in model order; NaN where missing (gene numbers may be NaN).
    pub fn values(&self, p: &Ptc, loeuf: f64, log2tpm: f64) -> Vec<f64> {
        self.features.iter().map(|f| feature_value(f, p, loeuf, log2tpm)).collect()
    }

    /// intercept + sum(coef x value), NaN replaced by the stored median, summed left to right.
    pub fn score(&self, values: &[f64]) -> f64 {
        let mut s = self.intercept;
        for (i, f) in self.features.iter().enumerate() {
            let v = if values[i].is_nan() { self.medians[f] } else { values[i] };
            s += self.coef[i] * v;
        }
        s
    }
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

    #[test]
    fn bad_models_are_rejected() {
        assert!(Model::from_json_str(r#"{"features": ["a"], "coef": [1, 2], "intercept": 0, "medians": {"a": 0}}"#).is_err());
        assert!(Model::from_json_str(r#"{"features": ["a"], "coef": [1], "intercept": 0, "medians": {}}"#).is_err());
    }
}
