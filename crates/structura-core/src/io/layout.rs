//! 2D coordinate generation: rings as regular polygons (fused rings share edges),
//! chains as 120° zig-zags, substituents pointing away, components side by side.
//! Never panics, whatever the input graph looks like.
use crate::molecule::{BondOrder, Molecule, Vec2};
use crate::rings::{adjacency_list, group_rings, sssr};
use std::collections::VecDeque;
use std::f64::consts::PI;

const BOND: f64 = 1.5;

struct Layout<'a> {
    m: &'a Molecule,
    adj: Vec<Vec<(usize, usize)>>,
    rings: Vec<Vec<usize>>,
    ring_of: Vec<Vec<usize>>,
    ring_placed: Vec<bool>,
    pos: Vec<Vec2>,
    placed: Vec<bool>,
}

fn polar(c: Vec2, r: f64, a: f64) -> Vec2 {
    Vec2::new(c.x + r * a.cos(), c.y + r * a.sin())
}

fn angle_of(v: Vec2) -> f64 {
    v.y.atan2(v.x)
}

fn dot(a: Vec2, b: Vec2) -> f64 {
    a.x * b.x + a.y * b.y
}

fn cross(a: Vec2, b: Vec2) -> f64 {
    a.x * b.y - a.y * b.x
}

fn poly_radius(n: usize) -> f64 {
    BOND / (2.0 * (PI / n as f64).sin())
}

/// Largest angular gap between sorted angles: (start angle, gap size).
fn largest_gap(angles: &mut Vec<f64>) -> (f64, f64) {
    if angles.is_empty() {
        return (0.0, 2.0 * PI);
    }
    angles.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut best = (angles[0], 2.0 * PI);
    let mut best_gap = -1.0;
    for i in 0..angles.len() {
        let next = if i + 1 < angles.len() { angles[i + 1] } else { angles[0] + 2.0 * PI };
        let g = next - angles[i];
        if g > best_gap + 1e-9 {
            best_gap = g;
            best = (angles[i], g);
        }
    }
    best
}

impl<'a> Layout<'a> {
    fn centroid(&self, atoms: impl Iterator<Item = usize>) -> Vec2 {
        let (mut s, mut n) = (Vec2::default(), 0.0);
        for a in atoms {
            s = s.add(self.pos[a]);
            n += 1.0;
        }
        if n > 0.0 {
            s.scale(1.0 / n)
        } else {
            s
        }
    }

    fn place_polygon(&mut self, r: usize, anchor: Option<(usize, Vec2)>) {
        let ring = self.rings[r].clone();
        let n = ring.len();
        let rad = poly_radius(n);
        let (center, s, a0) = match anchor {
            Some((w, dir)) => {
                let c = self.pos[w].add(dir.scale(rad));
                let s = ring.iter().position(|&x| x == w).unwrap_or(0);
                (c, s, angle_of(self.pos[w].sub(c)))
            }
            None => (Vec2::default(), 0, -PI / 2.0 + PI / n as f64),
        };
        for k in 0..n {
            let a = ring[(s + k) % n];
            if !self.placed[a] {
                self.pos[a] = polar(center, rad, a0 + 2.0 * PI * k as f64 / n as f64);
                self.placed[a] = true;
            }
        }
        self.ring_placed[r] = true;
    }

    /// Places one run of unplaced atoms of ring `r` on a circular arc between two placed atoms.
    fn fill_arc(&mut self, r: usize) -> bool {
        let ring = self.rings[r].clone();
        let n = ring.len();
        let Some(i) = (0..n).find(|&i| self.placed[ring[i]] && !self.placed[ring[(i + 1) % n]]) else {
            if ring.iter().all(|&a| self.placed[a]) {
                self.ring_placed[r] = true;
            }
            return false;
        };
        let mut j = (i + 1) % n;
        let mut run = Vec::new();
        while !self.placed[ring[j]] {
            run.push(ring[j]);
            j = (j + 1) % n;
        }
        let (a, b) = (ring[i], ring[j]);
        if a == b {
            return false;
        }
        let (pa, pb) = (self.pos[a], self.pos[b]);
        let steps = run.len() + 1;
        let theta = steps as f64 * 2.0 * PI / n as f64;
        let chord = pb.sub(pa);
        let d = chord.len();
        let step = 2.0 * PI / n as f64;
        let mid = pa.add(pb).scale(0.5);
        // reference point: centre of the placed ring sharing most atoms with r
        let mut refc = None;
        let mut best = 0;
        for (r2, ring2) in self.rings.iter().enumerate() {
            if r2 == r || !self.ring_placed[r2] {
                continue;
            }
            let sh = ring2.iter().filter(|x| ring.contains(x)).count();
            if sh > best {
                best = sh;
                refc = Some(r2);
            }
        }
        let reference = match refc {
            Some(r2) => self.centroid(self.rings[r2].iter().copied()),
            None => self.centroid(ring.iter().copied().filter(|&x| self.placed[x])),
        };
        let (rad, center, perp, alpha_a, sign);
        if d > 1e-6 && (theta / 2.0).sin() > 1e-6 {
            rad = d / (2.0 * (theta / 2.0).sin());
            let c = chord.scale(1.0 / d);
            let mut p = Vec2::new(-c.y, c.x);
            if dot(p, mid.sub(reference)) < 0.0 {
                p = p.scale(-1.0);
            }
            perp = p;
            center = mid.sub(perp.scale(rad * (theta / 2.0).cos()));
            alpha_a = angle_of(pa.sub(center));
            let m1 = polar(center, rad, alpha_a + theta / 2.0);
            let m2 = polar(center, rad, alpha_a - theta / 2.0);
            sign = if dot(m1.sub(mid), perp) >= dot(m2.sub(mid), perp) { 1.0 } else { -1.0 };
        } else {
            // degenerate: put atoms on a small circle next to pa
            rad = poly_radius(n);
            perp = Vec2::new(0.0, 1.0);
            center = pa.add(perp.scale(rad));
            alpha_a = angle_of(pa.sub(center));
            sign = 1.0;
        }
        for (t, &x) in run.iter().enumerate() {
            self.pos[x] = polar(center, rad, alpha_a + sign * step * (t + 1) as f64);
            self.placed[x] = true;
        }
        if ring.iter().all(|&x| self.placed[x]) {
            self.ring_placed[r] = true;
        }
        true
    }

    fn expand_fused(&mut self) {
        loop {
            let mut changed = false;
            for r in 0..self.rings.len() {
                if self.ring_placed[r] {
                    continue;
                }
                let pc = self.rings[r].iter().filter(|&&a| self.placed[a]).count();
                if pc == self.rings[r].len() {
                    self.ring_placed[r] = true;
                } else if pc >= 2 && self.fill_arc(r) {
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
    }

    fn placed_neighbor_angles(&self, v: usize) -> Vec<f64> {
        self.adj[v]
            .iter()
            .filter(|&&(u, _)| self.placed[u])
            .map(|&(u, _)| angle_of(self.pos[u].sub(self.pos[v])))
            .collect()
    }

    fn outward_dir(&self, v: usize) -> Vec2 {
        let mut angles = self.placed_neighbor_angles(v);
        if angles.is_empty() {
            return Vec2::new(1.0, 0.0);
        }
        let (s, g) = largest_gap(&mut angles);
        let a = s + g / 2.0;
        Vec2::new(a.cos(), a.sin())
    }

    fn is_linear(&self, v: usize) -> bool {
        let mut doubles = 0;
        for &(_, b) in &self.adj[v] {
            match self.m.bonds[b].order {
                BondOrder::Triple => return true,
                BondOrder::Double => doubles += 1,
                _ => {}
            }
        }
        doubles >= 2
    }

    fn min_dist(&self, p: Vec2, skip: usize) -> f64 {
        let mut d = f64::INFINITY;
        for (i, q) in self.pos.iter().enumerate() {
            if self.placed[i] && i != skip {
                d = d.min(p.sub(*q).len());
            }
        }
        d
    }

    fn place_new(&mut self, w: usize, v: usize, dir: Vec2) {
        self.pos[w] = self.pos[v].add(dir.scale(BOND));
        self.placed[w] = true;
        // a ring atom reached from outside: lay its whole ring out, pointing away
        let rs: Vec<usize> = self.ring_of[w].iter().copied().filter(|&r| !self.ring_placed[r]).collect();
        if let Some(&r) = rs.first() {
            self.place_polygon(r, Some((w, dir)));
            self.expand_fused();
        }
    }

    fn process(&mut self, v: usize) {
        // rings through v that are not laid out yet (spiro / start)
        self.expand_fused();
        let rs: Vec<usize> = self.ring_of[v].iter().copied().filter(|&r| !self.ring_placed[r]).collect();
        for r in rs {
            if self.ring_placed[r] {
                continue;
            }
            let dir = self.outward_dir(v);
            self.place_polygon(r, Some((v, dir)));
            self.expand_fused();
        }
        let mut un: Vec<usize> = self.adj[v].iter().map(|&(u, _)| u).filter(|&u| !self.placed[u]).collect();
        un.sort_unstable();
        un.dedup();
        if un.is_empty() {
            return;
        }
        let k = un.len();
        let mut angles = self.placed_neighbor_angles(v);
        if angles.len() == 1 && k == 1 {
            let theta_u = angles[0];
            let w = un[0];
            let u = self.adj[v].iter().map(|&(x, _)| x).find(|&x| self.placed[x]).unwrap_or(v);
            let straight = self.is_linear(v);
            let mut s = 1.0;
            if let Some(t) = self.adj[u].iter().map(|&(x, _)| x).find(|&x| x != v && self.placed[x]) {
                let c = cross(self.pos[u].sub(self.pos[t]), self.pos[v].sub(self.pos[u]));
                if c.abs() > 1e-6 {
                    s = c.signum();
                }
            }
            let cand: Vec<f64> = if straight {
                vec![theta_u + PI]
            } else {
                vec![theta_u + s * 2.0 * PI / 3.0, theta_u - s * 2.0 * PI / 3.0]
            };
            let mut best = (cand[0], -1.0);
            for (i, &a) in cand.iter().enumerate() {
                let p = polar(self.pos[v], BOND, a);
                let d = self.min_dist(p, v);
                if i == 0 && d >= 1.1 {
                    best = (a, d);
                    break;
                }
                if d > best.1 {
                    best = (a, d);
                }
            }
            self.place_new(w, v, Vec2::new(best.0.cos(), best.0.sin()));
            return;
        }
        let (start, gap) = if angles.is_empty() {
            (0.0, 0.0)
        } else {
            largest_gap(&mut angles)
        };
        for (j, &w) in un.iter().enumerate() {
            if self.placed[w] {
                continue;
            }
            let a = if self.placed_neighbor_angles(v).is_empty() {
                start + 2.0 * PI * j as f64 / k as f64
            } else {
                start + gap * (j + 1) as f64 / (k + 1) as f64
            };
            self.place_new(w, v, Vec2::new(a.cos(), a.sin()));
        }
    }
}

/// Assign readable 2D coordinates (bond length 1.5): regular polygons for rings,
/// 120° zig-zag chains, components side by side. Y axis up.
pub fn compute_2d_coords(m: &mut Molecule) {
    let n = m.atoms.len();
    if n == 0 {
        return;
    }
    let adj = adjacency_list(m);
    let rings = sssr(m);
    let systems = group_rings(&rings);
    let mut ring_of = vec![Vec::new(); n];
    for (ri, r) in rings.iter().enumerate() {
        for &a in r {
            ring_of[a].push(ri);
        }
    }
    // components via own adjacency (robust to malformed bonds)
    let mut comp_id = vec![usize::MAX; n];
    let mut comps: Vec<Vec<usize>> = Vec::new();
    for s in 0..n {
        if comp_id[s] != usize::MAX {
            continue;
        }
        let c = comps.len();
        let mut list = vec![s];
        comp_id[s] = c;
        let mut i = 0;
        while i < list.len() {
            let x = list[i];
            i += 1;
            for &(y, _) in &adj[x] {
                if comp_id[y] == usize::MAX {
                    comp_id[y] = c;
                    list.push(y);
                }
            }
        }
        list.sort_unstable();
        comps.push(list);
    }
    let ring_placed = vec![false; rings.len()];
    let mut lay = Layout {
        m,
        adj,
        rings,
        ring_of,
        ring_placed,
        pos: vec![Vec2::default(); n],
        placed: vec![false; n],
    };
    for comp in &comps {
        // starting point
        let start_sys = systems
            .iter()
            .filter(|sys| comp_id[lay.rings[sys[0]][0]] == comp_id[comp[0]])
            .max_by_key(|sys| (sys.len(), sys.iter().map(|&r| lay.rings[r].len()).sum::<usize>(), usize::MAX - sys[0]));
        if let Some(sys) = start_sys {
            lay.place_polygon(sys[0], None);
            lay.expand_fused();
        } else {
            let s = comp
                .iter()
                .copied()
                .find(|&a| lay.adj[a].len() == 1)
                .unwrap_or(comp[0]);
            lay.pos[s] = Vec2::default();
            lay.placed[s] = true;
        }
        let mut queued = vec![false; n];
        let mut q: VecDeque<usize> = VecDeque::new();
        loop {
            for &a in comp {
                if lay.placed[a] && !queued[a] {
                    queued[a] = true;
                    q.push_back(a);
                }
            }
            match q.pop_front() {
                Some(v) => lay.process(v),
                None => break,
            }
        }
        // safety net: anything left unplaced goes on a line
        let mut x = 0.0;
        for &a in comp {
            if !lay.placed[a] {
                lay.pos[a] = Vec2::new(x, -3.0);
                lay.placed[a] = true;
                x += BOND;
            }
        }
    }
    // arrange components side by side
    let mut cursor = 0.0;
    for comp in &comps {
        let (mut lo, mut hi) = (Vec2::new(f64::INFINITY, f64::INFINITY), Vec2::new(f64::NEG_INFINITY, f64::NEG_INFINITY));
        for &a in comp {
            if !lay.pos[a].x.is_finite() || !lay.pos[a].y.is_finite() {
                lay.pos[a] = Vec2::default();
            }
            let p = lay.pos[a];
            lo = Vec2::new(lo.x.min(p.x), lo.y.min(p.y));
            hi = Vec2::new(hi.x.max(p.x), hi.y.max(p.y));
        }
        let dx = cursor - lo.x;
        let dy = -(lo.y + hi.y) / 2.0;
        for &a in comp {
            lay.pos[a] = lay.pos[a].add(Vec2::new(dx, dy));
        }
        cursor += (hi.x - lo.x) + 2.5;
    }
    let pos = lay.pos;
    for (a, p) in m.atoms.iter_mut().zip(pos) {
        a.pos = p;
    }
}
