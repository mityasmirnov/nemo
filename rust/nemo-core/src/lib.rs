//! NEMO core: transcript structure -> premature-stop features -> score (linear v0.2 or additive spline v0.3). std only.
//! The Python package `nemo` is the reference implementation; this crate must reproduce it (tolerance 1e-9).
pub mod features;
pub mod gtf;
pub mod json;
pub mod model;
pub mod spline;
pub mod stop;

pub use features::{ptc_features, Ptc, Structure};
pub use model::Model;
pub use stop::{after_removal, mutant_stop, stop_status, StopStatus};
