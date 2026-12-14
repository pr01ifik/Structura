//! Deterministic simulation: adaptive Dormand-Prince RK45 with an implicit (backward Euler,
//! Newton + numeric Jacobian) fallback for stiff systems.

use super::expr::CExpr;
use super::model::{NetError, ReactionNetwork};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Simulation result: `values[sample][species]` in mM.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Trajectory {
    pub times: Vec<f64>,
    pub species: Vec<String>,
    pub values: Vec<Vec<f64>>,
}

impl Trajectory {
    pub fn column(&self, id: &str) -> Option<Vec<f64>> {
        let i = self.species.iter().position(|s| s == id)?;
        Some(self.values.iter().map(|r| r[i]).collect())
    }
    pub fn to_csv(&self) -> String {
        let mut s = format!("time,{}\n", self.species.join(","));
        for (t, row) in self.times.iter().zip(&self.values) {
            s.push_str(&t.to_string());
            for v in row {
                s.push(',');
                s.push_str(&v.to_string());
            }
            s.push('\n');
        }
        s
    }
}

/// A network with resolved identifiers. Value vector layout:
/// `[species conc..., parameters..., compartment sizes..., time]`.
pub(crate) struct Compiled {
    pub ns: usize,
    pub ids: Vec<String>,
    pub base: Vec<f64>,
    pub boundary: Vec<bool>,
    /// Compartment size of each species.
    pub size: Vec<f64>,
    pub rates: Vec<CExpr>,
    /// Net stoichiometry per reaction: (species index, coefficient).
    pub stoich: Vec<Vec<(usize, f64)>>,
    pub names: HashMap<String, usize>,
}

impl Compiled {
    pub fn new(net: &ReactionNetwork) -> Result<Compiled, String> {
        let ns = net.species.len();
        let mut names = HashMap::new();
        let mut base = vec![];
        for (i, s) in net.species.iter().enumerate() {
            names.insert(s.id.clone(), i);
            base.push(s.initial_concentration);
        }
        for p in &net.parameters {
            names.insert(p.id.clone(), base.len());
            base.push(p.value);
        }
        for c in &net.compartments {
            names.insert(c.id.clone(), base.len());
            base.push(c.size);
        }
        names.insert("time".to_string(), base.len());
        base.push(0.0);
        let mut rates = vec![];
        let mut stoich = vec![];
        for r in &net.reactions {
            rates.push(CExpr::compile(&r.rate, &names).map_err(|e| format!("reaction '{}': {}", r.id, e))?);
            let mut st: Vec<(usize, f64)> = vec![];
            let mut add = |id: &str, c: f64| -> Result<(), String> {
                let i = *names.get(id).filter(|&&i| i < ns).ok_or_else(|| format!("reaction '{}': unknown species '{}'", r.id, id))?;
                if let Some(e) = st.iter_mut().find(|e| e.0 == i) {
                    e.1 += c;
                } else {
                    st.push((i, c));
                }
                Ok(())
            };
            for (s, n) in &r.reactants {
                add(s, -n)?;
            }
            for (s, n) in &r.products {
                add(s, *n)?;
            }
            stoich.push(st);
        }
        let size = net.species.iter().map(|s| net.compartment_size(&s.compartment)).collect();
        Ok(Compiled {
            ns,
            ids: net.species.iter().map(|s| s.id.clone()).collect(),
            boundary: net.species.iter().map(|s| s.boundary).collect(),
            size,
            base,
            rates,
            stoich,
            names,
        })
    }

    /// d(conc)/dt into `out`.
    pub fn deriv(&self, t: f64, y: &[f64], vals: &mut Vec<f64>, out: &mut [f64]) {
        vals[..self.ns].copy_from_slice(y);
        let last = vals.len() - 1;
        vals[last] = t;
        out.iter_mut().for_each(|o| *o = 0.0);
        for (r, st) in self.rates.iter().zip(&self.stoich) {
            let v = r.eval(vals);
            for &(i, c) in st {
                if !self.boundary[i] {
                    out[i] += c * v / self.size[i];
                }
            }
        }
    }
}

const RTOL: f64 = 1e-6;
const ATOL: f64 = 1e-9;
const MAX_RK_STEPS: usize = 100_000;
const MAX_IMPLICIT_STEPS: usize = 200_000;

fn sample_times(t_end: f64, n: usize) -> Vec<f64> {
    let n = n.max(2);
    (0..n).map(|k| t_end * k as f64 / (n - 1) as f64).collect()
}

/// Simulate with Dormand-Prince RK45 (rtol 1e-6, atol 1e-9); falls back to backward Euler when
/// the step count explodes or the step size collapses (stiff systems).
/// `n_samples` uniformly spaced samples (>= 2) over `[0, t_end]`, endpoints included.
pub fn simulate_ode(net: &ReactionNetwork, t_end: f64, n_samples: usize) -> Result<Trajectory, NetError> {
    if !(t_end.is_finite() && t_end >= 0.0) {
        return Err(NetError::new(0, tr!("invalid end time", "temps final invalide", "tiempo final inválido")));
    }
    let c = Compiled::new(net).map_err(|e| NetError::new(0, e))?;
    let times = sample_times(t_end, n_samples);
    let mut y: Vec<f64> = c.base[..c.ns].to_vec();
    let mut vals = c.base.clone();
    let mut values = vec![y.clone()];
    let mut t = 0.0;
    let mut h = 1e-6f64.max(t_end * 1e-9);
    let mut steps = 0usize;
    let mut implicit = false;
    let mut isteps = 0usize;
    let mut ih = (t_end / 1000.0).max(1e-12);
    for &ts in &times[1..] {
        while t < ts {
            if !implicit {
                match rk_step(&c, &mut vals, t, &y, h.min(ts - t)) {
                    Some((ynew, err, hh)) => {
                        steps += 1;
                        let fac = (0.9 * err.max(1e-10).powf(-0.2)).clamp(0.2, 5.0);
                        if err <= 1.0 {
                            t = if (ts - t) - hh < 1e-14 * ts.max(1.0) { ts } else { t + hh };
                            y = ynew;
                            h = if hh < h { h.max(hh * fac) } else { hh * fac };
                        } else {
                            h = hh * fac.min(0.9);
                        }
                        if steps > MAX_RK_STEPS || h < 1e-14 * t.max(1e-3) {
                            implicit = true;
                        }
                    }
                    None => {
                        h *= 0.25;
                        steps += 1;
                        if h < 1e-14 * t.max(1e-3) || steps > MAX_RK_STEPS {
                            implicit = true;
                        }
                    }
                }
            } else {
                isteps += 1;
                if isteps > MAX_IMPLICIT_STEPS {
                    return Err(NetError::new(0, tr!("simulation did not converge (too many steps)", "la simulation ne converge pas (trop de pas)", "la simulación no converge (demasiados pasos)")));
                }
                let hh = ih.min(ts - t);
                match be_adaptive_step(&c, &mut vals, t, &y, hh) {
                    Some((ynew, ok, fac)) => {
                        if ok {
                            t = if ts - (t + hh) < 1e-14 * ts.max(1.0) { ts } else { t + hh };
                            y = ynew;
                        }
                        ih = (hh * fac).max(1e-15);
                    }
                    None => {
                        ih = hh * 0.25;
                        if ih < 1e-15 {
                            return Err(NetError::new(0, tr!("Newton iteration failed", "échec de l'itération de Newton", "falló la iteración de Newton")));
                        }
                    }
                }
            }
        }
        values.push(y.clone());
    }
    Ok(Trajectory { times, species: c.ids.clone(), values })
}

/// One Dormand-Prince step. Returns (y5, scaled error norm, h) or None if non-finite.
fn rk_step(c: &Compiled, vals: &mut Vec<f64>, t: f64, y: &[f64], h: f64) -> Option<(Vec<f64>, f64, f64)> {
    const A: [&[f64]; 7] = [
        &[],
        &[1.0 / 5.0],
        &[3.0 / 40.0, 9.0 / 40.0],
        &[44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0],
        &[19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0],
        &[9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0],
        &[35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
    ];
    const CN: [f64; 7] = [0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
    const E: [f64; 7] = [
        35.0 / 384.0 - 5179.0 / 57600.0,
        0.0,
        500.0 / 1113.0 - 7571.0 / 16695.0,
        125.0 / 192.0 - 393.0 / 640.0,
        -2187.0 / 6784.0 + 92097.0 / 339200.0,
        11.0 / 84.0 - 187.0 / 2100.0,
        -1.0 / 40.0,
    ];
    let n = y.len();
    let mut k: Vec<Vec<f64>> = Vec::with_capacity(7);
    let mut yt = vec![0.0; n];
    for s in 0..7 {
        for i in 0..n {
            let mut acc = 0.0;
            for (j, a) in A[s].iter().enumerate() {
                acc += a * k[j][i];
            }
            yt[i] = y[i] + h * acc;
        }
        let mut ks = vec![0.0; n];
        c.deriv(t + CN[s] * h, &yt, vals, &mut ks);
        k.push(ks);
    }
    // yt now holds the 5th-order solution (stage 7 uses the b weights = row A[6]).
    let ynew = yt.clone();
    let mut err = 0.0;
    for i in 0..n {
        let mut e = 0.0;
        for s in 0..7 {
            e += E[s] * k[s][i];
        }
        e *= h;
        let sc = ATOL + RTOL * y[i].abs().max(ynew[i].abs());
        err += (e / sc) * (e / sc);
    }
    let err = (err / n.max(1) as f64).sqrt();
    if !err.is_finite() || ynew.iter().any(|v| !v.is_finite()) {
        return None;
    }
    Some((ynew, err, h))
}

/// Solve dense `A x = b` (Gaussian elimination, partial pivoting). `None` if singular.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Option<Vec<f64>> {
    let n = b.len();
    for col in 0..n {
        let p = (col..n).max_by(|&i, &j| a[i][col].abs().partial_cmp(&a[j][col].abs()).unwrap_or(std::cmp::Ordering::Equal))?;
        if a[p][col].abs() < 1e-300 || !a[p][col].is_finite() {
            return None;
        }
        a.swap(col, p);
        b.swap(col, p);
        for r in col + 1..n {
            let f = a[r][col] / a[col][col];
            if f != 0.0 {
                for cc in col..n {
                    a[r][cc] -= f * a[col][cc];
                }
                b[r] -= f * b[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in i + 1..n {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// One backward Euler step by Newton iteration with a finite-difference Jacobian.
fn be_step(c: &Compiled, vals: &mut Vec<f64>, t: f64, y: &[f64], h: f64) -> Option<Vec<f64>> {
    let n = y.len();
    let tn = t + h;
    let mut x = y.to_vec();
    let mut f = vec![0.0; n];
    for _ in 0..30 {
        c.deriv(tn, &x, vals, &mut f);
        let g: Vec<f64> = (0..n).map(|i| x[i] - y[i] - h * f[i]).collect();
        let gn = g.iter().map(|v| v.abs()).fold(0.0, f64::max);
        if !gn.is_finite() {
            return None;
        }
        // Jacobian of g: I - h * df/dx
        let mut jm = vec![vec![0.0; n]; n];
        let mut xp = x.clone();
        let mut fp = vec![0.0; n];
        for j in 0..n {
            let d = 1e-7 * x[j].abs().max(1e-6);
            xp[j] = x[j] + d;
            c.deriv(tn, &xp, vals, &mut fp);
            xp[j] = x[j];
            for i in 0..n {
                jm[i][j] = -h * (fp[i] - f[i]) / d + if i == j { 1.0 } else { 0.0 };
            }
        }
        let dx = solve(jm, g)?;
        let mut dn = 0.0f64;
        for i in 0..n {
            x[i] -= dx[i];
            let sc = 1e-9 + 1e-6 * x[i].abs();
            dn = dn.max(dx[i].abs() / sc);
        }
        if !x.iter().all(|v| v.is_finite()) {
            return None;
        }
        if dn < 1.0 {
            return Some(x);
        }
    }
    None
}

/// Backward Euler with step doubling for error control (Richardson extrapolated result).
/// Returns (new y, accepted, step-size factor).
fn be_adaptive_step(c: &Compiled, vals: &mut Vec<f64>, t: f64, y: &[f64], h: f64) -> Option<(Vec<f64>, bool, f64)> {
    let big = be_step(c, vals, t, y, h)?;
    let half = be_step(c, vals, t, y, h / 2.0)?;
    let two = be_step(c, vals, t + h / 2.0, &half, h / 2.0)?;
    let mut err = 0.0f64;
    let mut out = vec![0.0; y.len()];
    for i in 0..y.len() {
        out[i] = 2.0 * two[i] - big[i];
        let sc = 1e-8 + 1e-4 * two[i].abs().max(y[i].abs());
        err = err.max((two[i] - big[i]).abs() / sc);
    }
    let fac = (0.9 / err.max(1e-12).sqrt()).clamp(0.2, 4.0);
    let ok = err <= 1.0;
    Some((out, ok, fac))
}
