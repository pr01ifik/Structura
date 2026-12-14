//! 3D structure generation.
//!
//! `embed_3d` builds an all-atom 3D model (hydrogens made explicit) from the
//! molecular graph: the 2D layout is lifted to 3D (hydrogens placed opposite to
//! their parent's other neighbours, random jitter), then a small force field
//! (harmonic bonds, cosine angles, torsions, soft vdW repulsion) is minimised with
//! the FIRE algorithm. Everything is deterministic for a given seed and never panics.

use crate::elements::element;
use crate::molecule::{AtomId, BondOrder, Molecule};
use crate::rings::sssr;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Atom3D {
    pub z: u8,
    pub pos: [f64; 3],
    pub charge: i8,
    /// Index of the source atom in the 2D molecule (`None` for added hydrogens).
    pub source: Option<AtomId>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Bond3D {
    pub a: usize,
    pub b: usize,
    pub order: BondOrder,
}

#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Model3D {
    pub atoms: Vec<Atom3D>,
    pub bonds: Vec<Bond3D>,
    /// Final force-field energy (kcal/mol, arbitrary zero), for display.
    pub energy: f64,
}

impl Model3D {
    /// Geometric centre.
    pub fn center(&self) -> [f64; 3] {
        let n = self.atoms.len().max(1) as f64;
        let mut c = [0.0; 3];
        for a in &self.atoms {
            for k in 0..3 {
                c[k] += a.pos[k] / n;
            }
        }
        c
    }
    /// Radius of the bounding sphere around `center()`.
    pub fn radius(&self) -> f64 {
        let c = self.center();
        self.atoms
            .iter()
            .map(|a| ((a.pos[0] - c[0]).powi(2) + (a.pos[1] - c[1]).powi(2) + (a.pos[2] - c[2]).powi(2)).sqrt())
            .fold(0.0, f64::max)
    }
}

// ------------------------------------------------------------------ vectors

type V3 = [f64; 3];

fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn get(x: &[f64], i: usize) -> V3 {
    [x[3 * i], x[3 * i + 1], x[3 * i + 2]]
}
fn acc(g: &mut [f64], i: usize, v: V3) {
    g[3 * i] += v[0];
    g[3 * i + 1] += v[1];
    g[3 * i + 2] += v[2];
}

/// Tiny deterministic xorshift64* generator.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        let mut s = seed ^ 0x9E37_79B9_7F4A_7C15;
        if s == 0 {
            s = 0x2545_F491_4F6C_DD1D;
        }
        let mut r = Rng(s);
        for _ in 0..4 {
            r.next();
        }
        r
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// Uniform in [-1, 1).
    fn sym(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
    fn unit(&mut self) -> V3 {
        for _ in 0..16 {
            let v = [self.sym(), self.sym(), self.sym()];
            let n = norm(v);
            if n > 0.1 && n <= 1.0 {
                return scale(v, 1.0 / n);
            }
        }
        [1.0, 0.0, 0.0]
    }
}

// ------------------------------------------------------------------ topology

/// Ideal bond length in Å from covalent radii with bond-order corrections.
fn bond_r0(zi: u8, zj: u8, order: BondOrder, conj_single: bool) -> f64 {
    let ei = element(zi);
    let ej = element(zj);
    let mut r = ei.covalent_radius + ej.covalent_radius;
    if zi == 1 || zj == 1 {
        r += 0.02;
    }
    match order {
        BondOrder::Single => {
            if conj_single {
                r -= 0.08;
            }
        }
        BondOrder::Double => {
            let heavy_o = (zi == 8 && ej.period >= 3) || (zj == 8 && ei.period >= 3);
            r -= if heavy_o { 0.26 } else { 0.19 };
        }
        BondOrder::Triple => r -= 0.30,
        BondOrder::Aromatic => r -= 0.13,
    }
    r.max(0.5)
}

struct Angle {
    i: usize,
    j: usize,
    k: usize,
    cos0: f64,
    linear: bool,
}

struct Torsion {
    i: usize,
    j: usize,
    k: usize,
    l: usize,
    v: f64,
    n: f64,
    gamma: f64,
}

struct Ff {
    n: usize,
    bonds: Vec<(usize, usize, f64)>,
    angles: Vec<Angle>,
    torsions: Vec<Torsion>,
    rvdw: Vec<f64>,
    /// per atom: sorted (neighbour, topological distance 1..=3) within 3 bonds.
    near: Vec<Vec<(usize, u8)>>,
}

const K_BOND: f64 = 300.0;
const K_ANGLE: f64 = 120.0;
const K_LINEAR: f64 = 60.0;
const K_VDW: f64 = 10.0;

fn topo_dist(near: &[Vec<(usize, u8)>], i: usize, j: usize) -> u8 {
    match near[i].binary_search_by_key(&j, |e| e.0) {
        Ok(p) => near[i][p].1,
        Err(_) => 255,
    }
}

fn build_ff(em: &Molecule, coords: &[V3]) -> Ff {
    let n = em.atoms.len();
    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n];
    for (bi, b) in em.bonds.iter().enumerate() {
        if b.a < n && b.b < n && b.a != b.b {
            adj[b.a].push((b.b, bi));
            adj[b.b].push((b.a, bi));
        }
    }
    let z: Vec<u8> = em.atoms.iter().map(|a| a.z).collect();
    let deg: Vec<usize> = adj.iter().map(|a| a.len()).collect();
    // effective bond orders: Hueckel-aromatic rings get Aromatic bonds (also from Kekule input)
    let rings = sssr(em);
    let mut eff: Vec<BondOrder> = em.bonds.iter().map(|b| b.order).collect();
    let mut arom_atom: Vec<bool> = em.atoms.iter().map(|a| a.aromatic).collect();
    for ring in &rings {
        if ring.len() <= 7 && crate::rings::is_aromatic_ring(em, ring) {
            let l = ring.len();
            for k in 0..l {
                let (a, b) = (ring[k], ring[(k + 1) % l]);
                if a >= n || b >= n {
                    continue;
                }
                if let Some(&(_, bi)) = adj[a].iter().find(|e| e.0 == b) {
                    if eff[bi] != BondOrder::Triple {
                        eff[bi] = BondOrder::Aromatic;
                    }
                }
                arom_atom[a] = true;
            }
        }
    }
    let order_of = |bi: usize| eff[bi];
    let has_pi: Vec<bool> = (0..n)
        .map(|i| {
            arom_atom[i] || adj[i].iter().any(|&(_, bi)| order_of(bi) != BondOrder::Single)
        })
        .collect();
    // hybridisation: 0 = none/unknown, 1 = sp, 2 = sp2, 3 = sp3
    let mut hyb = vec![0u8; n];
    for i in 0..n {
        let d = element(z[i]);
        if z[i] == 0 || d.valences.is_empty() || (d.group < 13 && z[i] != 1) || z[i] == 1 {
            continue;
        }
        let nd = adj[i].iter().filter(|&&(_, bi)| order_of(bi) == BondOrder::Double).count();
        let nt = adj[i].iter().filter(|&&(_, bi)| order_of(bi) == BondOrder::Triple).count();
        let arom = arom_atom[i] || adj[i].iter().any(|&(_, bi)| order_of(bi) == BondOrder::Aromatic);
        hyb[i] = if deg[i] >= 5 {
            0
        } else if deg[i] == 4 {
            3
        } else if nt > 0 || nd >= 2 {
            if deg[i] > 2 {
                3
            } else {
                1
            }
        } else if nd == 1 || arom {
            if d.period >= 3 && deg[i] == 3 && !arom {
                3
            } else {
                2
            }
        } else {
            3
        };
    }
    let hyb0 = hyb.clone();
    for i in 0..n {
        if z[i] == 7 && hyb0[i] == 3 && deg[i] <= 3 && em.atoms[i].charge <= 0 {
            if adj[i].iter().any(|&(j, _)| z[j] != 1 && has_pi[j] && (hyb0[j] == 2 || hyb0[j] == 1)) {
                hyb[i] = 2;
            }
        }
    }
    // topological distances up to 3
    let mut near: Vec<Vec<(usize, u8)>> = vec![Vec::new(); n];
    for s in 0..n {
        let mut seen: Vec<(usize, u8)> = vec![(s, 0)];
        let mut frontier = vec![s];
        for d in 1..=3u8 {
            let mut nf = Vec::new();
            for &x in &frontier {
                for &(y, _) in &adj[x] {
                    if !seen.iter().any(|e| e.0 == y) {
                        seen.push((y, d));
                        nf.push(y);
                    }
                }
            }
            frontier = nf;
        }
        seen.retain(|e| e.1 > 0);
        seen.sort();
        near[s] = seen;
    }
    let mut rings_of: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (ri, r) in rings.iter().enumerate() {
        for &a in r {
            if a < n {
                rings_of[a].push(ri);
            }
        }
    }
    let share_ring = |a: usize, b: usize| rings_of[a].iter().any(|r| rings_of[b].contains(r));

    // bonds
    let mut bonds = Vec::new();
    for (bi, b) in em.bonds.iter().enumerate() {
        if b.a >= n || b.b >= n || b.a == b.b {
            continue;
        }
        let bo = eff[bi];
        let conj = bo == BondOrder::Single
            && (hyb[b.a] == 2 || hyb[b.a] == 1)
            && (hyb[b.b] == 2 || hyb[b.b] == 1)
            && z[b.a] != 1
            && z[b.b] != 1;
        bonds.push((b.a, b.b, bond_r0(z[b.a], z[b.b], bo, conj)));
    }

    // angles
    let mut angles = Vec::new();
    for j in 0..n {
        let nb: Vec<usize> = adj[j].iter().map(|e| e.0).collect();
        if nb.len() < 2 || hyb[j] == 0 {
            continue;
        }
        let ring_theta = |a: usize, b: usize| -> Option<f64> {
            let mut best: Option<usize> = None;
            for &r in &rings_of[j] {
                let ring = &rings[r];
                if ring.len() <= 5 && ring.contains(&a) && ring.contains(&b) {
                    best = Some(best.map_or(ring.len(), |x| x.min(ring.len())));
                }
            }
            best.map(|s| (s as f64 - 2.0) * 180.0 / s as f64)
        };
        let base = match hyb[j] {
            1 if nb.len() == 2 => 180.0,
            2 => 120.0,
            _ => match (z[j], nb.len()) {
                (7, 2) | (7, 3) => 107.0,
                (15, 3) | (33, 3) => 100.0,
                (8, 2) => {
                    if nb.iter().all(|&x| z[x] == 1) {
                        104.5
                    } else {
                        109.5
                    }
                }
                (16, 2) => 99.0,
                (34, 2) => 97.0,
                _ => 109.47,
            },
        };
        let mut pairs = Vec::new();
        for a in 0..nb.len() {
            for b in a + 1..nb.len() {
                pairs.push((nb[a], nb[b], ring_theta(nb[a], nb[b])));
            }
        }
        if hyb[j] == 2 && nb.len() == 3 {
            let spec: f64 = pairs.iter().filter_map(|p| p.2).sum();
            let u = pairs.iter().filter(|p| p.2.is_none()).count();
            if u > 0 {
                let t = ((360.0 - spec) / u as f64).clamp(90.0, 150.0);
                for p in pairs.iter_mut() {
                    if p.2.is_none() {
                        p.2 = Some(t);
                    }
                }
            }
        }
        for (a, b, t) in pairs {
            let th = t.unwrap_or(base);
            angles.push(Angle { i: a, j, k: b, cos0: th.to_radians().cos(), linear: th > 175.0 });
        }
    }

    // torsions
    let mut torsions = Vec::new();
    for (bi, b) in em.bonds.iter().enumerate() {
        let (j, k) = (b.a, b.b);
        if j >= n || k >= n || j == k || deg[j] < 2 || deg[k] < 2 {
            continue;
        }
        let planar_j = hyb[j] == 2;
        let planar_k = hyb[k] == 2;
        let pi_bond = matches!(eff[bi], BondOrder::Double | BondOrder::Aromatic);
        let in_ring = share_ring(j, k);
        let (v_plan, kind) = if pi_bond && planar_j && planar_k {
            (12.0, 1)
        } else if planar_j && planar_k {
            let amide = |c: usize, nn: usize| {
                z[nn] == 7
                    && z[c] == 6
                    && adj[c].iter().any(|&(x, bi)| order_of(bi) == BondOrder::Double && (z[x] == 8 || z[x] == 16))
            };
            if amide(j, k) || amide(k, j) {
                (8.0, 2)
            } else {
                (2.0, 2)
            }
        } else if hyb[j] == 3 && hyb[k] == 3 {
            (0.0, 3)
        } else {
            continue;
        };
        for &(i, _) in &adj[j] {
            if i == k {
                continue;
            }
            for &(l, _) in &adj[k] {
                if l == j || l == i {
                    continue;
                }
                match kind {
                    3 => {
                        let v = if z[i] == 1 || z[l] == 1 { 0.3 } else { 0.5 };
                        torsions.push(Torsion { i, j, k, l, v, n: 3.0, gamma: 0.0 });
                    }
                    _ => {
                        // cis/trans memory from current coordinates for non-ring pi bonds
                        let mut done = false;
                        if kind == 1 && !in_ring && z[i] != 1 && z[l] != 1 {
                            if let Some((phi, _)) = dihedral([coords[i], coords[j], coords[k], coords[l]]) {
                                let gamma = if phi.cos() > 0.0 { PI } else { 0.0 };
                                torsions.push(Torsion { i, j, k, l, v: v_plan, n: 1.0, gamma });
                                done = true;
                            }
                        }
                        if !done {
                            torsions.push(Torsion { i, j, k, l, v: v_plan, n: 2.0, gamma: PI });
                        }
                    }
                }
            }
        }
    }

    let rvdw = z.iter().map(|&zz| element(zz).vdw_radius).collect();
    Ff { n, bonds, angles, torsions, rvdw, near }
}

// ------------------------------------------------------------------ energy

/// Dihedral angle and its gradient (Blondel-Karplus).
fn dihedral(p: [V3; 4]) -> Option<(f64, [V3; 4])> {
    let f = sub(p[0], p[1]);
    let g = sub(p[1], p[2]);
    let h = sub(p[3], p[2]);
    let a = cross(f, g);
    let b = cross(h, g);
    let a2 = dot(a, a);
    let b2 = dot(b, b);
    let gl = norm(g);
    if a2 < 1e-10 || b2 < 1e-10 || gl < 1e-8 {
        return None;
    }
    let denom = (a2 * b2).sqrt();
    let cosp = dot(a, b) / denom;
    let sinp = dot(cross(b, a), g) / (denom * gl);
    let phi = sinp.atan2(cosp);
    let fg = dot(f, g);
    let hg = dot(h, g);
    let di = scale(a, -gl / a2);
    let dl = scale(b, gl / b2);
    let dj = add(add(scale(a, gl / a2), scale(a, fg / (a2 * gl))), scale(b, -hg / (b2 * gl)));
    let dk = add(add(scale(b, -gl / b2), scale(a, -fg / (a2 * gl))), scale(b, hg / (b2 * gl)));
    Some((phi, [di, dj, dk, dl]))
}

fn pair_factor(d: u8) -> f64 {
    if d == 3 {
        0.65
    } else {
        0.8
    }
}

fn energy_grad(ff: &Ff, x: &[f64], g: &mut [f64], pairs: &[(u32, u32, f64)]) -> f64 {
    for v in g.iter_mut() {
        *v = 0.0;
    }
    let mut e = 0.0;
    for &(i, j, r0) in &ff.bonds {
        let d = sub(get(x, i), get(x, j));
        let r = norm(d).max(1e-9);
        let dr = r - r0;
        e += 0.5 * K_BOND * dr * dr;
        let f = scale(d, K_BOND * dr / r);
        acc(g, i, f);
        acc(g, j, scale(f, -1.0));
    }
    for a in &ff.angles {
        let u = sub(get(x, a.i), get(x, a.j));
        let v = sub(get(x, a.k), get(x, a.j));
        let (lu, lv) = (norm(u).max(1e-9), norm(v).max(1e-9));
        let c = (dot(u, v) / (lu * lv)).clamp(-1.0, 1.0);
        let dci = sub(scale(v, 1.0 / (lu * lv)), scale(u, c / (lu * lu)));
        let dck = sub(scale(u, 1.0 / (lu * lv)), scale(v, c / (lv * lv)));
        let pref = if a.linear {
            e += K_LINEAR * (1.0 + c);
            K_LINEAR
        } else {
            let dc = c - a.cos0;
            e += 0.5 * K_ANGLE * dc * dc;
            K_ANGLE * dc
        };
        acc(g, a.i, scale(dci, pref));
        acc(g, a.k, scale(dck, pref));
        acc(g, a.j, scale(add(dci, dck), -pref));
    }
    for t in &ff.torsions {
        let p = [get(x, t.i), get(x, t.j), get(x, t.k), get(x, t.l)];
        if let Some((phi, d)) = dihedral(p) {
            let arg = t.n * phi - t.gamma;
            e += 0.5 * t.v * (1.0 + arg.cos());
            let de = -0.5 * t.v * t.n * arg.sin();
            acc(g, t.i, scale(d[0], de));
            acc(g, t.j, scale(d[1], de));
            acc(g, t.k, scale(d[2], de));
            acc(g, t.l, scale(d[3], de));
        }
    }
    for &(i, j, d0) in pairs {
        let (i, j) = (i as usize, j as usize);
        let d = sub(get(x, i), get(x, j));
        let r2 = dot(d, d);
        if r2 >= d0 * d0 {
            continue;
        }
        let r = r2.sqrt().max(1e-6);
        let dr = d0 - r;
        e += 0.5 * K_VDW * dr * dr;
        let f = scale(d, -K_VDW * dr / r);
        acc(g, i, f);
        acc(g, j, scale(f, -1.0));
    }
    e
}

const SKIN: f64 = 1.5;

fn build_pairs(ff: &Ff, x: &[f64]) -> Vec<(u32, u32, f64)> {
    let mut out = Vec::new();
    for i in 0..ff.n {
        let pi = get(x, i);
        for j in i + 1..ff.n {
            let pj = get(x, j);
            let (dx, dy, dz) = (pi[0] - pj[0], pi[1] - pj[1], pi[2] - pj[2]);
            if dx.abs() > 4.5 || dy.abs() > 4.5 || dz.abs() > 4.5 {
                continue;
            }
            let td = topo_dist(&ff.near, i, j);
            if td <= 2 {
                continue;
            }
            let d0 = pair_factor(td) * (ff.rvdw[i] + ff.rvdw[j]);
            if dx * dx + dy * dy + dz * dz < (d0 + SKIN) * (d0 + SKIN) {
                out.push((i as u32, j as u32, d0));
            }
        }
    }
    out
}

/// FIRE minimisation. Returns the final energy.
fn fire(ff: &Ff, x: &mut [f64], max_steps: usize) -> f64 {
    let m = x.len();
    let mut g = vec![0.0; m];
    let mut v = vec![0.0; m];
    let mut pairs = build_pairs(ff, x);
    let (dt_max, nmin, finc, fdec, a_start, fa) = (0.25f64, 5, 1.1f64, 0.5f64, 0.1f64, 0.99f64);
    let mut dt = 0.05f64;
    let mut alpha = a_start;
    let mut npos = 0;
    let max_disp = 0.08;
    let mut e = energy_grad(ff, x, &mut g, &pairs);
    for step in 0..max_steps {
        if step % 8 == 7 {
            pairs = build_pairs(ff, x);
        }
        // forces = -g
        let fmax = g.iter().fold(0.0f64, |a, b| a.max(b.abs()));
        if !fmax.is_finite() {
            return f64::NAN;
        }
        if fmax < 0.05 && step > 5 {
            break;
        }
        let p: f64 = -g.iter().zip(&v).map(|(a, b)| a * b).sum::<f64>();
        let vn = v.iter().map(|a| a * a).sum::<f64>().sqrt();
        let fnn = g.iter().map(|a| a * a).sum::<f64>().sqrt().max(1e-12);
        if p > 0.0 {
            for k in 0..m {
                v[k] = (1.0 - alpha) * v[k] - alpha * vn * g[k] / fnn;
            }
            npos += 1;
            if npos > nmin {
                dt = (dt * finc).min(dt_max);
                alpha *= fa;
            }
        } else {
            for a in v.iter_mut() {
                *a = 0.0;
            }
            dt *= fdec;
            alpha = a_start;
            npos = 0;
        }
        for k in 0..m {
            v[k] -= dt * g[k];
        }
        // step with per-atom displacement cap
        let mut vmax = 0.0f64;
        for i in 0..m / 3 {
            let s = (v[3 * i].powi(2) + v[3 * i + 1].powi(2) + v[3 * i + 2].powi(2)).sqrt();
            vmax = vmax.max(s);
        }
        let s = if vmax * dt > max_disp { max_disp / (vmax * dt) } else { 1.0 };
        if s < 1.0 {
            for a in v.iter_mut() {
                *a *= s;
            }
        }
        for k in 0..m {
            x[k] += dt * v[k];
        }
        e = energy_grad(ff, x, &mut g, &pairs);
    }
    // final exact energy with a fresh pair list
    let pairs = build_pairs(ff, x);
    let e2 = energy_grad(ff, x, &mut g, &pairs);
    if e2.is_finite() {
        e2
    } else {
        e
    }
}

// ------------------------------------------------------------------ embedding

fn finite_all(x: &[f64]) -> bool {
    x.iter().all(|v| v.is_finite())
}

/// Generate a 3D model. Deterministic for a given `seed`. Never panics.
pub fn embed_3d(m: &Molecule, seed: u64) -> Model3D {
    if m.atoms.is_empty() {
        return Model3D::default();
    }
    let mut mol = m.clone();
    if mol.atoms.len() > 1 && !mol.has_coords() {
        crate::io::layout::compute_2d_coords(&mut mol);
    }
    let mut rng = Rng::new(seed);
    let nh = mol.atoms.len();
    // explicit-H molecule
    let mut em = Molecule::new(mol.name.clone());
    for a in &mol.atoms {
        let mut a2 = crate::molecule::Atom::new(a.z);
        a2.charge = a.charge;
        a2.aromatic = a.aromatic;
        em.atoms.push(a2);
    }
    for b in &mol.bonds {
        if b.a < nh && b.b < nh && b.a != b.b {
            em.bonds.push(crate::molecule::Bond { a: b.a, b: b.b, order: b.order, stereo: Default::default() });
        }
    }
    let mut n_h_added = vec![0usize; nh];
    for i in 0..nh {
        if mol.atoms[i].z == 0 {
            continue;
        }
        let h = mol.implicit_h(i).min(8) as usize;
        n_h_added[i] = h;
    }
    let mut h_parent = Vec::new();
    for i in 0..nh {
        for _ in 0..n_h_added[i] {
            let id = em.atoms.len();
            em.atoms.push(crate::molecule::Atom::new(1));
            em.bonds.push(crate::molecule::Bond { a: i, b: id, order: BondOrder::Single, stereo: Default::default() });
            h_parent.push(i);
        }
    }
    let n = em.atoms.len();
    let mut adjn: Vec<Vec<usize>> = vec![Vec::new(); n];
    for b in &em.bonds {
        adjn[b.a].push(b.b);
        adjn[b.b].push(b.a);
    }

    let mut best: Option<(f64, f64, Vec<f64>)> = None;
    for attempt in 0..6usize {
    let jit = 1.0 + attempt as f64;
    // initial coordinates
    let mut x = vec![0.0f64; 3 * n];
    let ext = {
        let (lo, hi) = mol.bounds();
        (hi.x - lo.x).max(hi.y - lo.y)
    };
    let degenerate = nh > 1 && (ext < 1e-6 || attempt >= 4);
    let rad = (nh as f64).cbrt() * 1.5;
    for i in 0..nh {
        let p = if degenerate {
            scale(rng.unit(), rad * (0.5 + 0.5 * rng.sym().abs()))
        } else {
            [mol.atoms[i].pos.x + 0.05 * jit * rng.sym(), mol.atoms[i].pos.y + 0.05 * jit * rng.sym(), 0.3 * jit * rng.sym()]
        };
        x[3 * i..3 * i + 3].copy_from_slice(&p);
    }
    for hid in nh..n {
        let p = h_parent[hid - nh];
        let pp = get(&x, p);
        let mut dir = [0.0; 3];
        for &q in &adjn[p] {
            if q < hid {
                let d = sub(get(&x, q), pp);
                let l = norm(d).max(1e-9);
                dir = sub(dir, scale(d, 1.0 / l));
            }
        }
        let dl = norm(dir);
        let mut d = if dl < 0.3 { rng.unit() } else { scale(dir, 1.0 / dl) };
        d = add(d, scale(rng.unit(), 0.5));
        let l = norm(d).max(1e-9);
        let pos = add(pp, scale(d, 1.05 / l));
        x[3 * hid..3 * hid + 3].copy_from_slice(&pos);
    }
    // components side by side
    let mut comp = vec![usize::MAX; n];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for s in 0..n {
        if comp[s] != usize::MAX {
            continue;
        }
        let id = comps.len();
        let mut list = vec![s];
        comp[s] = id;
        let mut qi = 0;
        while qi < list.len() {
            let a = list[qi];
            qi += 1;
            for &b in &adjn[a] {
                if comp[b] == usize::MAX {
                    comp[b] = id;
                    list.push(b);
                }
            }
        }
        comps.push(list);
    }
    let mut cursor = 0.0;
    for list in &comps {
        let mut c = [0.0; 3];
        for &a in list {
            c = add(c, get(&x, a));
        }
        c = scale(c, 1.0 / list.len() as f64);
        let r = list.iter().map(|&a| norm(sub(get(&x, a), c))).fold(0.0, f64::max);
        let target = [cursor + r, 0.0, 0.0];
        for &a in list {
            let p = add(sub(get(&x, a), c), target);
            x[3 * a..3 * a + 3].copy_from_slice(&p);
        }
        cursor += 2.0 * r + 4.0;
    }

    let init = x.clone();
    let ff = build_ff(&em, &(0..n).map(|i| get(&x, i)).collect::<Vec<_>>());
    let steps = (600 + 6 * n.min(1500)) * (1 + attempt / 2);
    let mut energy = fire(&ff, &mut x, steps);
    if !energy.is_finite() || !finite_all(&x) {
        x = init;
        energy = 0.0;
        if best.is_none() && attempt == 5 {
            best = Some((f64::MAX, energy, x.clone()));
        }
        continue;
    }
    let strain = ff
        .bonds
        .iter()
        .map(|&(i, j, r0)| (norm(sub(get(&x, i), get(&x, j))) - r0).abs() / r0)
        .fold(0.0, f64::max);
    let score = if strain > 0.08 { 1e6 * strain + energy } else { energy };
    if best.as_ref().map_or(true, |b| score < b.0) {
        best = Some((score, energy, x.clone()));
    }
    if strain <= 0.08 {
        break;
    }
    }
    let (_, energy, x) = best.unwrap_or((0.0, 0.0, vec![0.0; 3 * n]));
    finish(&em, &mol, x, energy)
}

fn finish(em: &Molecule, mol: &Molecule, mut x: Vec<f64>, energy: f64) -> Model3D {
    let n = em.atoms.len();
    // centre at the origin
    let mut c = [0.0; 3];
    for i in 0..n {
        c = add(c, get(&x, i));
    }
    c = scale(c, 1.0 / n.max(1) as f64);
    for i in 0..n {
        let p = sub(get(&x, i), c);
        x[3 * i..3 * i + 3].copy_from_slice(&p);
    }
    let nh = mol.atoms.len();
    Model3D {
        atoms: (0..n)
            .map(|i| Atom3D {
                z: em.atoms[i].z,
                pos: get(&x, i),
                charge: em.atoms[i].charge,
                source: if i < nh { Some(i) } else { None },
            })
            .collect(),
        bonds: em.bonds.iter().map(|b| Bond3D { a: b.a, b: b.b, order: b.order }).collect(),
        energy,
    }
}

/// Re-minimise an existing model with the built-in force field (at most `steps`
/// FIRE iterations). Updates positions and `energy`; leaves the model untouched if
/// anything goes non-finite.
pub fn minimize(model: &mut Model3D, steps: usize) {
    let n = model.atoms.len();
    if n == 0 {
        return;
    }
    let mut em = Molecule::new("");
    for a in &model.atoms {
        let mut a2 = crate::molecule::Atom::new(a.z);
        a2.charge = a.charge;
        em.atoms.push(a2);
    }
    for b in &model.bonds {
        if b.a < n && b.b < n && b.a != b.b {
            em.bonds.push(crate::molecule::Bond { a: b.a, b: b.b, order: b.order, stereo: Default::default() });
        }
    }
    let mut x: Vec<f64> = model.atoms.iter().flat_map(|a| a.pos).collect();
    if !finite_all(&x) {
        return;
    }
    let ff = build_ff(&em, &(0..n).map(|i| get(&x, i)).collect::<Vec<_>>());
    let e = fire(&ff, &mut x, steps);
    if e.is_finite() && finite_all(&x) {
        for (i, a) in model.atoms.iter_mut().enumerate() {
            a.pos = get(&x, i);
        }
        model.energy = e;
    }
}

/// XYZ file text.
pub fn write_xyz(model: &Model3D) -> String {
    let mut s = format!("{}\nStructura 3D, E = {:.3}\n", model.atoms.len(), model.energy);
    for a in &model.atoms {
        s.push_str(&format!("{:<2} {:12.6} {:12.6} {:12.6}\n", element(a.z).symbol, a.pos[0], a.pos[1], a.pos[2]));
    }
    s
}

/// Minimal PDB text (HETATM + CONECT records).
pub fn write_pdb(model: &Model3D) -> String {
    let mut s = String::from("REMARK   Structura 3D model\n");
    for (i, a) in model.atoms.iter().enumerate() {
        let sym = element(a.z).symbol;
        s.push_str(&format!(
            "HETATM{:5} {:<4} UNL A   1    {:8.3}{:8.3}{:8.3}  1.00  0.00          {:>2}\n",
            i + 1,
            format!("{}{}", sym, i + 1).chars().take(4).collect::<String>(),
            a.pos[0],
            a.pos[1],
            a.pos[2],
            sym
        ));
    }
    for b in &model.bonds {
        let times = match b.order {
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            _ => 1,
        };
        for _ in 0..times {
            s.push_str(&format!("CONECT{:5}{:5}\n", b.a + 1, b.b + 1));
        }
    }
    s.push_str("END\n");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dihedral_gradient_matches_finite_difference() {
        let p = [[0.1, 1.0, 0.2], [0.0, 0.0, 0.0], [1.4, 0.1, -0.1], [1.9, 1.1, 0.9]];
        let (_, d) = dihedral(p).unwrap();
        for a in 0..4 {
            for k in 0..3 {
                let mut hi = p;
                let mut lo = p;
                hi[a][k] += 1e-6;
                lo[a][k] -= 1e-6;
                let num = (dihedral(hi).unwrap().0 - dihedral(lo).unwrap().0) / 2e-6;
                assert!((num - d[a][k]).abs() < 1e-5, "atom {a} comp {k}: {num} vs {}", d[a][k]);
            }
        }
    }
}
