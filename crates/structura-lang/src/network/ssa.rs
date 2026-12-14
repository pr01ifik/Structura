//! Gillespie direct-method stochastic simulation driven by the rate laws.

use super::expr::CExpr;
use super::model::{NetError, ReactionNetwork};
use super::ode::{Compiled, Trajectory};
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

pub const AVOGADRO: f64 = 6.022_140_76e23;
const MAX_EVENTS: u64 = 50_000_000;

struct Channel {
    rate: CExpr,
    /// +1 forward, -1 reverse (for a split reversible law); 0 = net signed rate.
    dir: i8,
    rxn: usize,
}

/// Gillespie SSA in a volume of `volume_l` litres. Counts are `round(c[mM] * 1e-3 * N_A * V)`;
/// output is sampled (sample-and-hold) in mM at `n_samples` uniform times in `[0, t_end]`.
/// Reversible reactions whose rate law is a top-level difference `f - r` become two channels;
/// otherwise the net rate is used (sign gives the direction).
pub fn simulate_ssa(net: &ReactionNetwork, volume_l: f64, t_end: f64, n_samples: usize, seed: u64) -> Result<Trajectory, NetError> {
    if !(volume_l.is_finite() && volume_l > 0.0 && t_end.is_finite() && t_end >= 0.0) {
        return Err(NetError::new(0, tr!("invalid volume or end time", "volume ou temps final invalide", "volumen o tiempo final inválido")));
    }
    let c = Compiled::new(net).map_err(|e| NetError::new(0, e))?;
    let ns = c.ns;
    let n_samples = n_samples.max(2);
    let to_count = AVOGADRO * volume_l * 1e-3; // counts per mM
    let mut n: Vec<f64> = c.base[..ns].iter().map(|x| (x * to_count).round()).collect();
    let mut chans = vec![];
    for (j, r) in net.reactions.iter().enumerate() {
        let names = &c.names;
        if r.reversible {
            if let Some((a, b)) = r.rate.split_sub() {
                let (ca, cb) = (CExpr::compile(a, names), CExpr::compile(b, names));
                if let (Ok(ca), Ok(cb)) = (ca, cb) {
                    chans.push(Channel { rate: ca, dir: 1, rxn: j });
                    chans.push(Channel { rate: cb, dir: -1, rxn: j });
                    continue;
                }
            }
        }
        chans.push(Channel { rate: c.rates[j].clone(), dir: 0, rxn: j });
    }
    let rxn_size: Vec<f64> = c.stoich.iter().map(|st| st.first().map(|&(i, _)| c.size[i]).unwrap_or(1.0)).collect();
    let mut rng = StdRng::seed_from_u64(seed);
    let mut vals = c.base.clone();
    let times: Vec<f64> = (0..n_samples).map(|k| t_end * k as f64 / (n_samples - 1) as f64).collect();
    let mut values = Vec::with_capacity(n_samples);
    let mut t = 0.0;
    let mut next = 0usize;
    let mut events = 0u64;
    let mut props = vec![0.0; chans.len()];
    let snapshot = |n: &[f64]| -> Vec<f64> { n.iter().map(|x| x / to_count).collect() };
    loop {
        for i in 0..ns {
            vals[i] = n[i] / to_count;
        }
        let last = vals.len() - 1;
        vals[last] = t;
        let mut total = 0.0;
        for (k, ch) in chans.iter().enumerate() {
            let r = ch.rate.eval(&vals);
            let a = match ch.dir {
                0 => r.abs(),
                _ => r.max(0.0),
            };
            let a = if a.is_finite() { a * to_count / rxn_size[ch.rxn] } else { 0.0 };
            props[k] = a;
            total += a;
        }
        let dt = if total > 0.0 { -(1.0 - rng.random::<f64>()).ln() / total } else { f64::INFINITY };
        let tn = t + dt;
        while next < n_samples && times[next] <= tn {
            values.push(snapshot(&n));
            next += 1;
        }
        if next >= n_samples {
            break;
        }
        t = tn;
        events += 1;
        if events > MAX_EVENTS {
            return Err(NetError::new(0, tr!("too many SSA events (reduce volume or duration)", "trop d'événements SSA (réduire volume ou durée)", "demasiados eventos SSA (reduzca volumen o duración)")));
        }
        // choose channel
        let mut u = rng.random::<f64>() * total;
        let mut k = props.len() - 1;
        for (i, a) in props.iter().enumerate() {
            if u < *a {
                k = i;
                break;
            }
            u -= a;
        }
        let ch = &chans[k];
        let sign = match ch.dir {
            0 => {
                if ch.rate.eval(&vals) >= 0.0 {
                    1.0
                } else {
                    -1.0
                }
            }
            d => d as f64,
        };
        let st = &c.stoich[ch.rxn];
        // a channel cannot fire if it would make a count negative
        if st.iter().any(|&(i, cf)| !c.boundary[i] && n[i] + sign * cf < 0.0) {
            continue;
        }
        for &(i, cf) in st {
            if !c.boundary[i] {
                n[i] += sign * cf;
            }
        }
    }
    Ok(Trajectory { times, species: c.ids.clone(), values })
}
