//! Python bindings: `import nemo_rs`. Same arithmetic as the Rust core and the Python reference (tolerance 1e-9). Models: linear (v0.1 / v0.2) and spline (v0.3), chosen by the JSON.
use nemo_core::gtf::load_structures;
use nemo_core::{after_removal, mutant_stop, ptc_features, stop_status, Model, Structure};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashSet;
use std::io::BufReader;

#[pyclass]
struct Nemo {
    model: Model,
}

#[pymethods]
impl Nemo {
    /// Model from the JSON text of a weights file.
    #[staticmethod]
    fn from_json(text: &str) -> PyResult<Nemo> {
        Model::from_json_str(text).map(|model| Nemo { model }).map_err(PyValueError::new_err)
    }

    #[staticmethod]
    fn from_file(path: &str) -> PyResult<Nemo> {
        Model::from_file(path).map(|model| Nemo { model }).map_err(PyValueError::new_err)
    }

    #[getter]
    fn version(&self) -> String {
        self.model.version.clone()
    }

    /// "linear" (v0.1 / v0.2) or "spline" (v0.3)
    #[getter]
    fn kind(&self) -> &'static str {
        self.model.kind()
    }

    #[getter]
    fn features(&self) -> Vec<String> {
        self.model.features.clone()
    }

    /// Score of one stop; None when the stop is not premature (outside the CDS or in the last codon).
    #[pyo3(signature = (exon_lens, cds_start_tx, cds_len, stop_cds_nt, loeuf=f64::NAN, log2tpm=f64::NAN))]
    fn score(&self, exon_lens: Vec<i64>, cds_start_tx: i64, cds_len: i64, stop_cds_nt: i64, loeuf: f64, log2tpm: f64) -> Option<f64> {
        let s = Structure { exon_lens, cds_start_tx, cds_len };
        ptc_features(&s, stop_cds_nt).map(|p| self.model.score(&self.model.values(&p, loeuf, log2tpm)))
    }

    /// Score of a stop in the mis-spliced mRNA that lacks transcript interval a..b (1-based inclusive); `stop_cds_nt` counts on the mutant CDS.
    #[pyo3(signature = (exon_lens, cds_start_tx, cds_len, a, b, stop_cds_nt, loeuf=f64::NAN, log2tpm=f64::NAN))]
    #[allow(clippy::too_many_arguments)]
    fn score_after_removal(&self, exon_lens: Vec<i64>, cds_start_tx: i64, cds_len: i64, a: i64, b: i64, stop_cds_nt: i64, loeuf: f64, log2tpm: f64) -> Option<f64> {
        let s = after_removal(&Structure { exon_lens, cds_start_tx, cds_len }, a, b);
        ptc_features(&s, stop_cds_nt).map(|p| self.model.score(&self.model.values(&p, loeuf, log2tpm)))
    }

    /// Scores for many stops on ONE structure (e.g. every position of a transcript); NaN where not premature.
    #[pyo3(signature = (exon_lens, cds_start_tx, cds_len, stops, loeuf=f64::NAN, log2tpm=f64::NAN))]
    fn score_stops(&self, exon_lens: Vec<i64>, cds_start_tx: i64, cds_len: i64, stops: Vec<i64>, loeuf: f64, log2tpm: f64) -> Vec<f64> {
        let s = Structure { exon_lens, cds_start_tx, cds_len };
        stops
            .iter()
            .map(|st| ptc_features(&s, *st).map(|p| self.model.score(&self.model.values(&p, loeuf, log2tpm))).unwrap_or(f64::NAN))
            .collect()
    }
}

/// First in-frame stop of the mutant CDS (1-based CDS position) or None; `alt` = allele on the transcript strand ("" when deleted).
#[pyfunction]
fn new_stop(cds: &str, cs: i64, ce: i64, alt: &str) -> Option<i64> {
    mutant_stop(cds.as_bytes(), cs, ce, alt)
}

/// "premature", "at_normal_stop" or "no_stop"
#[pyfunction]
#[pyo3(signature = (p, cds_len))]
fn status_of_stop(p: Option<i64>, cds_len: i64) -> &'static str {
    stop_status(p, cds_len).as_str()
}

/// (exon_lens, cds_start_tx, cds_len) of the mis-spliced mRNA lacking transcript interval a..b
#[pyfunction]
fn structure_after_removal(exon_lens: Vec<i64>, cds_start_tx: i64, cds_len: i64, a: i64, b: i64) -> (Vec<i64>, i64, i64) {
    let m = after_removal(&Structure { exon_lens, cds_start_tx, cds_len }, a, b);
    (m.exon_lens, m.cds_start_tx, m.cds_len)
}

/// [(ENST (no version), gene_id, gene_name, exon_lens, cds_start_tx, cds_len, quality)] from a plain-text GTF; ids optionally restrict the set.
#[pyfunction]
#[pyo3(signature = (path, ids=None))]
fn load_gtf_structures(path: &str, ids: Option<Vec<String>>) -> PyResult<Vec<(String, String, String, Vec<i64>, i64, i64, String)>> {
    let f = std::fs::File::open(path).map_err(|e| PyValueError::new_err(format!("{}: {}", path, e)))?;
    let want: Option<HashSet<String>> = ids.map(|v| v.into_iter().map(|s| s.split('.').next().unwrap_or("").to_string()).collect());
    let m = load_structures(BufReader::new(f), want.as_ref());
    let mut out: Vec<_> = m.into_iter().map(|(t, i)| (t, i.gene_id, i.gene_name, i.structure.exon_lens, i.structure.cds_start_tx, i.structure.cds_len, i.quality)).collect();
    out.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(out)
}

#[pymodule]
fn nemo_rs(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Nemo>()?;
    m.add_function(wrap_pyfunction!(load_gtf_structures, m)?)?;
    m.add_function(wrap_pyfunction!(new_stop, m)?)?;
    m.add_function(wrap_pyfunction!(status_of_stop, m)?)?;
    m.add_function(wrap_pyfunction!(structure_after_removal, m)?)?;
    Ok(())
}
