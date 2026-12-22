//! Cubic B-spline basis (Cox-de Boor), line by line the same arithmetic as `bspline_basis` in nemo/model.py. std only.
//! `t` is the FULL knot vector (as stored in the v0.3 JSON). x is clipped to [t[k], t[len-k-1]] (constant extrapolation); the right end of
//! the range belongs to the last interval.

/// Longest knot vector the stack buffer holds (the shipped v0.3 vectors have 10 knots).
pub const MAX_KNOTS: usize = 64;

/// The FULL basis: `t.len() - k - 1` values written to `out[..]`; they sum to 1 inside the range.
pub fn bspline_full(x: f64, t: &[f64], k: usize, out: &mut [f64]) {
    let n = t.len();
    let m = n - 1;
    let x = if x < t[k] {
        t[k]
    } else if x > t[n - k - 1] {
        t[n - k - 1]
    } else {
        x
    };
    let mut b = [0.0f64; MAX_KNOTS];
    for i in 0..m {
        b[i] = if x >= t[i] && x < t[i + 1] { 1.0 } else { 0.0 };
    }
    if x == t[n - k - 1] {
        b[..m].iter_mut().for_each(|v| *v = 0.0);
        b[n - k - 2] = 1.0;
    }
    for d in 1..=k {
        for i in 0..m - d {
            let a = if t[i + d] == t[i] { 0.0 } else { (x - t[i]) / (t[i + d] - t[i]) * b[i] };
            let c = if t[i + d + 1] == t[i + 1] { 0.0 } else { (t[i + d + 1] - x) / (t[i + d + 1] - t[i + 1]) * b[i + 1] };
            b[i] = a + c; // in place: b[i + 1] is still the previous degree when b[i] is written
        }
    }
    out[..m - k].copy_from_slice(&b[..m - k]);
}

/// The model basis: the full basis without its last column (no bias term, like sklearn SplineTransformer(include_bias=False)):
/// `t.len() - k - 2` values in `out[..]`.
pub fn bspline_basis(x: f64, t: &[f64], k: usize, out: &mut [f64]) {
    let mut full = [0.0f64; MAX_KNOTS];
    bspline_full(x, t, k, &mut full);
    let n = t.len() - k - 2;
    out[..n].copy_from_slice(&full[..n]);
}

/// One continuous feature of a spline model.
#[derive(Debug, Clone)]
pub struct SplineBlock {
    pub name: String,
    /// position of the feature in `Model::features`
    pub idx: usize,
    pub knots: Vec<f64>,
}

/// The spline part of a v0.3 model: `coef` order = every continuous block (`knots.len() - degree - 2` columns each), then the flags.
#[derive(Debug, Clone)]
pub struct Spline {
    pub degree: usize,
    pub continuous: Vec<SplineBlock>,
    /// (name, position in `Model::features`)
    pub binary: Vec<(String, usize)>,
}

impl Spline {
    pub fn n_coef(&self) -> usize {
        self.continuous.iter().map(|b| b.knots.len() - self.degree - 2).sum::<usize>() + self.binary.len()
    }

    /// sum over the design columns of coef x column, left to right; `value(i)` is the finished (median-filled) number of feature i.
    pub fn dot(&self, coef: &[f64], value: impl Fn(usize) -> f64) -> f64 {
        let mut buf = [0.0f64; MAX_KNOTS];
        let (mut s, mut c) = (0.0f64, 0usize);
        for b in &self.continuous {
            let n = b.knots.len() - self.degree - 2;
            bspline_basis(value(b.idx), &b.knots, self.degree, &mut buf);
            for j in 0..n {
                s += buf[j] * coef[c + j];
            }
            c += n;
        }
        for (_, idx) in &self.binary {
            s += value(*idx) * coef[c];
            c += 1;
        }
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// uniform knots 0..12: data range [3, 9], 8 model columns (9 in the full basis)
    fn uniform() -> Vec<f64> {
        (0..13).map(|i| i as f64).collect()
    }

    /// closed form of the uniform cubic B-spline: x in interval i (t_i = i) with u = x - i, columns i-3 .. i
    fn closed_form(x: f64, ncol: usize) -> Vec<f64> {
        let i = (x.floor() as usize).min(8);
        let u = x - i as f64;
        let w = [(1.0 - u).powi(3) / 6.0, (3.0 * u.powi(3) - 6.0 * u * u + 4.0) / 6.0, (-3.0 * u.powi(3) + 3.0 * u * u + 3.0 * u + 1.0) / 6.0, u.powi(3) / 6.0];
        let mut v = vec![0.0; ncol];
        for (j, wj) in w.iter().enumerate() {
            v[i - 3 + j] = *wj;
        }
        v
    }

    fn full(x: f64, t: &[f64]) -> Vec<f64> {
        let mut o = vec![0.0; t.len() - 4];
        bspline_full(x, t, 3, &mut o);
        o
    }

    fn basis(x: f64, t: &[f64]) -> Vec<f64> {
        let mut o = vec![0.0; t.len() - 5];
        bspline_basis(x, t, 3, &mut o);
        o
    }

    #[test]
    fn interior_points_match_the_closed_form() {
        let t = uniform();
        for x in [3.5, 4.0, 5.25, 6.999, 7.0, 8.9] {
            let want = closed_form(x, 9);
            let got = full(x, &t);
            assert_eq!(got.len(), 9);
            for (g, w) in got.iter().zip(&want) {
                assert!((g - w).abs() < 1e-15, "x {} got {} want {}", x, g, w);
            }
            assert_eq!(basis(x, &t), got[..8].to_vec()); // the model basis is the full basis without the last column
        }
        // the textbook values at the middle of an interval
        let g = full(5.5, &t);
        assert!((g[2] - 1.0 / 48.0).abs() < 1e-15 && (g[3] - 23.0 / 48.0).abs() < 1e-15 && (g[4] - 23.0 / 48.0).abs() < 1e-15 && (g[5] - 1.0 / 48.0).abs() < 1e-15);
    }

    #[test]
    fn exactly_at_both_ends() {
        let t = uniform();
        let l = full(3.0, &t); // left end: u = 0 of the first interval
        let want_l = [1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
        let r = full(9.0, &t); // right end belongs to the last interval with u = 1
        let want_r = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0];
        for j in 0..9 {
            assert!((l[j] - want_l[j]).abs() < 1e-15, "left col {}: {}", j, l[j]);
            assert!((r[j] - want_r[j]).abs() < 1e-15, "right col {}: {}", j, r[j]);
        }
        // continuous from inside the range
        let near = full(9.0 - 1e-12, &t);
        for j in 0..9 {
            assert!((near[j] - r[j]).abs() < 1e-9);
        }
        // the model basis drops the last column of the full one
        assert_eq!(basis(9.0, &t).len(), 8);
        assert!((basis(9.0, &t)[7] - 4.0 / 6.0).abs() < 1e-15);
    }

    #[test]
    fn constant_extrapolation_outside_the_range() {
        let t = uniform();
        assert_eq!(basis(-100.0, &t), basis(3.0, &t));
        assert_eq!(basis(2.999999, &t), basis(3.0, &t));
        assert_eq!(basis(9.000001, &t), basis(9.0, &t));
        assert_eq!(basis(1e9, &t), basis(9.0, &t));
        assert_eq!(basis(f64::INFINITY, &t), basis(9.0, &t));
    }

    #[test]
    fn partition_of_unity_of_the_full_basis() {
        let t = uniform();
        let mut x = -2.0;
        while x < 12.0 {
            let s: f64 = full(x, &t).iter().sum();
            assert!((s - 1.0).abs() < 1e-14, "x {} sum {}", x, s);
            x += 0.173;
        }
        for k in 3..=9 {
            let s: f64 = full(k as f64, &t).iter().sum(); // every knot inside the range
            assert!((s - 1.0).abs() < 1e-14, "knot {} sum {}", k, s);
        }
        // non-uniform knots, sklearn style (extended by the end spacing)
        let t2 = [-1.5, -0.7, 0.0, 0.4, 1.0, 2.5, 6.0, 7.5, 9.0, 11.0];
        let mut x = 0.4; // data range [t[3], t[6]] = [0.4, 6.0]
        while x < 6.0 {
            let f = full(x, &t2);
            assert_eq!(f.len(), 6);
            assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-14 && f.iter().all(|v| *v >= 0.0), "x {}", x);
            x += 0.0731;
        }
        let f = full(6.0, &t2); // right end of the non-uniform range
        assert!((f.iter().sum::<f64>() - 1.0).abs() < 1e-14);
    }
}
