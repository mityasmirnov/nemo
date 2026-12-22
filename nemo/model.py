"""NEMO sparse scorer: an 11-number linear model of the RNA decayed share of a premature stop.

Features (all from the transcript, see nemo.features): log stop position, last exon, 50-nt rule, single exon, start-proximal (< 150 nt),
signed log distance to the last junction, log PTC exon length, junctions downstream (cap 30), fraction of the CDS, LOEUF, log2 expression.
Fit: ridge on pooled sources with one intercept per source (averaged out at prediction, so the score sits on the pooled scale). The shipped object is
a dict of numbers; scoring needs numpy only (`Nemo.from_dict(d).score(frame)`). An optional monotone map (knots) calibrates the score to a probability."""
import numpy as np
import pandas as pd

FEATURES = ["log_stop", "last_exon", "within_50", "single_exon", "start_prox", "d_last", "log_exon_len", "n_junc_down", "frac_cds", "loeuf", "log2tpm"]


def design(d):
    """Feature frame from a units frame with the f_* transcript columns (nemo.features.feature_frame) and g_loeuf / g_log2tpm."""
    X = pd.DataFrame(index=d.index)
    X["log_stop"] = np.log(d.f_stop_cds_nt.astype(float))
    X["last_exon"] = d.f_last_exon.astype(float); X["within_50"] = d.f_within_50nt.astype(float)
    X["single_exon"] = d.f_single_exon.astype(float); X["start_prox"] = d.f_start_proximal.astype(float)
    X["d_last"] = np.sign(d.f_d_last_junction) * np.log1p(d.f_d_last_junction.abs())
    X["log_exon_len"] = np.log(d.f_ptc_exon_len.astype(float)); X["n_junc_down"] = d.f_n_junctions_downstream.clip(upper=30).astype(float)
    X["frac_cds"] = d.f_frac_cds.astype(float); X["loeuf"] = d.g_loeuf.astype(float); X["log2tpm"] = d.g_log2tpm.astype(float)
    return X.replace([np.inf, -np.inf], np.nan)


class Nemo:
    version = "nemo-sparse-0.1"

    def __init__(self, coef=None, intercept=0.0, medians=None, knots=None, features=None, version=None):
        if version: self.version = version
        self.features = list(features or FEATURES); assert set(self.features) <= set(FEATURES), "unknown number in the model"
        self.coef = np.asarray(coef if coef is not None else np.zeros(len(self.features)), float); self.intercept = float(intercept)
        self.medians = dict(medians or {c: 0.0 for c in FEATURES}); self.knots = knots  # knots = {"x": [...], "p": [...]} monotone map or None

    def fit(self, d, src, y, w, alpha=1.0):
        from sklearn.linear_model import Ridge
        X = design(d); self.medians = X.median().to_dict(); A = X.fillna(self.medians).to_numpy(float); src = np.asarray(src); names = sorted(set(src))
        S = np.stack([(src == s).astype(float) for s in names], 1)
        m = Ridge(alpha=alpha).fit(np.hstack([A, S]), np.asarray(y, float), sample_weight=np.asarray(w, float))
        self.coef = m.coef_[:len(FEATURES)]; self.intercept = float(m.intercept_ + m.coef_[len(FEATURES):].mean()); return self

    def score(self, d):
        A = design(d).fillna(self.medians)[self.features].to_numpy(float)
        return self.intercept + A @ self.coef

    def probability(self, d):
        s = self.score(d)
        return np.interp(s, self.knots["x"], self.knots["p"]) if self.knots else s

    def to_dict(self):
        return {"version": self.version, "features": self.features, "coef": self.coef.tolist(), "intercept": self.intercept, "medians": self.medians, "knots": self.knots}

    @classmethod
    def from_dict(cls, d):
        if cls is Nemo and "spline" in d:
            return NemoSpline.from_dict(d)
        return cls(d["coef"], d["intercept"], d["medians"], d.get("knots"), d["features"], d.get("version"))


# ----------------------------------------------------------------------------------------------------------------------------------------
# v0.3: additive spline ridge. The same nine numbers; every continuous number goes through a cubic B-spline basis (knot vector stored in the
# JSON, constant extrapolation outside the training range), the four flags stay linear. score = intercept + basis(x) . coef. numpy only.
def bspline_basis(x, t, k=3):
    """Cubic (degree k) B-spline basis of x on the full knot vector t, clipped to the data range [t[k], t[-k-1]] (constant extrapolation); the last basis
    function is dropped (no bias term), like sklearn SplineTransformer(include_bias=False). Returns an array (len(x), len(t) - k - 2)."""
    t = np.asarray(t, float); x = np.clip(np.asarray(x, float), t[k], t[-k - 1]); m = len(t) - 1
    B = np.zeros((len(x), m)); last = len(t) - k - 2
    for i in range(m): B[:, i] = (x >= t[i]) & (x < t[i + 1])
    at_end = x == t[-k - 1]; B[at_end] = 0.0; B[at_end, last] = 1.0                      # right end of the range belongs to the last interval
    for d in range(1, k + 1):
        Bn = np.zeros((len(x), m - d))
        for i in range(m - d):
            a = 0.0 if t[i + d] == t[i] else (x - t[i]) / (t[i + d] - t[i]) * B[:, i]
            c = 0.0 if t[i + d + 1] == t[i + 1] else (t[i + d + 1] - x) / (t[i + d + 1] - t[i + 1]) * B[:, i + 1]
            Bn[:, i] = a + c
        B = Bn
    return B[:, :-1]


class NemoSpline(Nemo):
    """NEMO v0.3 (nemo-spline-0.3): same nine numbers as v0.2, spline basis for the continuous ones. JSON keys: features, medians, intercept, coef,
    spline = {degree, continuous: [names], binary: [names], knots: {name: [full knot vector]}}; coef order = continuous features (each with its basis columns), then flags."""
    version = "nemo-spline-0.3"

    def __init__(self, coef, intercept, medians, spline, features, version=None, knots=None):
        super().__init__(coef, intercept, medians, knots, features, version); self.spline = spline

    def basis(self, A):
        """A: array (n, len(features)) in self.features order, no missing values."""
        sp = self.spline; idx = {f: i for i, f in enumerate(self.features)}; k = int(sp["degree"])
        cols = [bspline_basis(A[:, idx[f]], sp["knots"][f], k) for f in sp["continuous"]] + [A[:, [idx[f]]] for f in sp["binary"]]
        return np.hstack(cols)

    def score(self, d):
        A = design(d).fillna(self.medians)[self.features].to_numpy(float)
        return self.intercept + self.basis(A) @ self.coef

    def to_dict(self):
        return {"version": self.version, "features": self.features, "coef": self.coef.tolist(), "intercept": self.intercept, "medians": self.medians, "knots": self.knots, "spline": self.spline}

    @classmethod
    def from_dict(cls, d):
        return cls(d["coef"], d["intercept"], d["medians"], d["spline"], d["features"], d.get("version"), d.get("knots"))


def load_open(version="0.3"):
    """The shipped open-data model (weights fitted on TCGA + CPTAC only). "0.3" = additive spline ridge (default), "0.2" = the nine-number linear model,
    "0.1" = the superseded first release (11 numbers incl. LOEUF)."""
    import json
    from importlib import resources
    name = {"0.3": "nemo_open_v0.3.json", "0.2": "nemo_open_v0.2.json"}.get(version, "nemo_open_v0.1_superseded.json")
    return Nemo.from_dict(json.loads(resources.files("nemo").joinpath("data/" + name).read_text()))


def nmdnemo(structure, stop_cds_nt, loeuf=np.nan, log2tpm=np.nan, model=None):
    """NMDNemo score of one premature stop: `structure` is a nemo.features.Structure, `stop_cds_nt` the 1-based CDS position of the first
    nucleotide of the stop codon (frameshift: the new stop). Returns None for a stop outside the CDS. Missing gene numbers use the model medians."""
    from .features import ptc_features
    f = ptc_features(structure, stop_cds_nt)
    if f is None:
        return None
    row = pd.DataFrame([{"f_" + k: v for k, v in f.items()} | {"g_loeuf": loeuf, "g_log2tpm": log2tpm}])
    return float((model or load_open()).score(row)[0])
