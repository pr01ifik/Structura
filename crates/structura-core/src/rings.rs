//! Ring perception (SSSR), ring systems and a Hückel aromaticity test.
use crate::molecule::{AtomId, BondOrder, Molecule};
use std::collections::{BTreeMap, VecDeque};

/// Adjacency list `(neighbor, bond id)` per atom. Invalid or self-referencing bonds are ignored.
pub fn adjacency_list(m: &Molecule) -> Vec<Vec<(usize, usize)>> {
    let n = m.atoms.len();
    let mut adj = vec![Vec::new(); n];
    for (bi, b) in m.bonds.iter().enumerate() {
        if b.a < n && b.b < n && b.a != b.b {
            adj[b.a].push((b.b, bi));
            adj[b.b].push((b.a, bi));
        }
    }
    adj
}

/// Smallest set of smallest rings, each as an ordered cycle of atom ids.
/// Rings are sorted by size (then by atom ids), deterministic.
pub fn sssr(m: &Molecule) -> Vec<Vec<AtomId>> {
    let n = m.atoms.len();
    if n < 3 {
        return Vec::new();
    }
    let adj = adjacency_list(m);
    // 2-core: repeatedly strip atoms of degree <= 1.
    let mut deg: Vec<usize> = adj.iter().map(|a| a.len()).collect();
    let mut removed = vec![false; n];
    let mut stack: Vec<usize> = (0..n).filter(|&i| deg[i] <= 1).collect();
    for &i in &stack {
        removed[i] = true;
    }
    while let Some(v) = stack.pop() {
        for &(u, _) in &adj[v] {
            if !removed[u] {
                deg[u] -= 1;
                if deg[u] <= 1 {
                    removed[u] = true;
                    stack.push(u);
                }
            }
        }
    }
    let core: Vec<usize> = (0..n).filter(|&i| !removed[i]).collect();
    if core.is_empty() {
        return Vec::new();
    }
    let core_bonds: Vec<usize> = (0..m.bonds.len())
        .filter(|&bi| {
            let b = &m.bonds[bi];
            b.a < n && b.b < n && b.a != b.b && !removed[b.a] && !removed[b.b]
        })
        .collect();
    // components of the core
    let mut comp_count = 0;
    {
        let mut seen = vec![false; n];
        for &s in &core {
            if seen[s] {
                continue;
            }
            comp_count += 1;
            seen[s] = true;
            let mut st = vec![s];
            while let Some(x) = st.pop() {
                for &(y, _) in &adj[x] {
                    if !removed[y] && !seen[y] {
                        seen[y] = true;
                        st.push(y);
                    }
                }
            }
        }
    }
    let rank = (core_bonds.len() + comp_count).saturating_sub(core.len());
    if rank == 0 {
        return Vec::new();
    }

    // Candidate cycles (Horton-like): BFS tree from every core atom.
    let mut candidates: BTreeMap<Vec<usize>, Vec<usize>> = BTreeMap::new();
    for &root in &core {
        let mut dist = vec![usize::MAX; n];
        let mut parent = vec![usize::MAX; n];
        let mut pbond = vec![usize::MAX; n];
        let mut branch = vec![usize::MAX; n];
        let mut q = VecDeque::new();
        dist[root] = 0;
        branch[root] = root;
        q.push_back(root);
        while let Some(x) = q.pop_front() {
            for &(y, bi) in &adj[x] {
                if removed[y] || dist[y] != usize::MAX {
                    continue;
                }
                dist[y] = dist[x] + 1;
                parent[y] = x;
                pbond[y] = bi;
                branch[y] = if x == root { y } else { branch[x] };
                q.push_back(y);
            }
        }
        for &bi in &core_bonds {
            let (x, y) = (m.bonds[bi].a, m.bonds[bi].b);
            if x == root || y == root || dist[x] == usize::MAX || dist[y] == usize::MAX {
                continue;
            }
            if pbond[x] == bi || pbond[y] == bi || branch[x] == branch[y] {
                continue;
            }
            // atoms: root .. x, then y .. (child of root)
            let mut px = vec![x];
            let mut c = x;
            while c != root {
                c = parent[c];
                px.push(c);
            }
            px.reverse(); // root..x
            let mut c = y;
            let mut atoms = px;
            while c != root {
                atoms.push(c);
                c = parent[c];
            }
            let mut key: Vec<usize> = Vec::with_capacity(atoms.len());
            for i in 0..atoms.len() {
                let a = atoms[i];
                let b = atoms[(i + 1) % atoms.len()];
                match m.bond_between(a, b) {
                    Some(id) => key.push(id),
                    None => {
                        key.clear();
                        break;
                    }
                }
            }
            if key.is_empty() {
                continue;
            }
            key.sort_unstable();
            candidates.entry(key).or_insert(atoms);
        }
    }
    let mut cands: Vec<(Vec<usize>, Vec<usize>)> = candidates.into_iter().collect();
    cands.sort_by(|a, b| {
        a.0.len()
            .cmp(&b.0.len())
            .then_with(|| a.0.cmp(&b.0))
    });

    // GF(2) elimination over bond-incidence vectors.
    let words = m.bonds.len().div_ceil(64).max(1);
    let mut basis: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut rings: Vec<Vec<usize>> = Vec::new();
    for (key, atoms) in cands {
        let mut v = vec![0u64; words];
        for &b in &key {
            v[b / 64] |= 1 << (b % 64);
        }
        for (p, bv) in &basis {
            if v[p / 64] >> (p % 64) & 1 == 1 {
                for w in 0..words {
                    v[w] ^= bv[w];
                }
            }
        }
        if let Some(p) = (0..words * 64).find(|&p| v[p / 64] >> (p % 64) & 1 == 1) {
            basis.push((p, v));
            rings.push(atoms);
            if rings.len() == rank {
                break;
            }
        }
    }
    rings.sort_by(|a, b| a.len().cmp(&b.len()).then_with(|| a.cmp(b)));
    rings
}

/// True if the atom belongs to any ring.
pub fn in_ring(m: &Molecule, a: AtomId) -> bool {
    sssr(m).iter().any(|r| r.contains(&a))
}

/// True if the bond (by id) belongs to any ring of the SSSR.
pub fn bond_in_ring(m: &Molecule, bond: usize) -> bool {
    let Some(b) = m.bonds.get(bond) else {
        return false;
    };
    sssr(m).iter().any(|r| {
        let n = r.len();
        (0..n).any(|i| {
            let (x, y) = (r[i], r[(i + 1) % n]);
            (x == b.a && y == b.b) || (x == b.b && y == b.a)
        })
    })
}

/// Groups fused rings (rings sharing at least one bond, i.e. two atoms) into ring systems.
/// Each system is a sorted list of indices into [`sssr`] output.
pub fn ring_systems(m: &Molecule) -> Vec<Vec<usize>> {
    let rings = sssr(m);
    group_rings(&rings)
}

/// Same as [`ring_systems`] for an already computed ring list.
pub fn group_rings(rings: &[Vec<usize>]) -> Vec<Vec<usize>> {
    let n = rings.len();
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut Vec<usize>, x: usize) -> usize {
        let mut r = x;
        while p[r] != r {
            r = p[r];
        }
        let mut c = x;
        while p[c] != r {
            let nx = p[c];
            p[c] = r;
            c = nx;
        }
        r
    }
    for i in 0..n {
        for j in (i + 1)..n {
            let shared = rings[i].iter().filter(|a| rings[j].contains(a)).count();
            if shared >= 2 {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                if a != b {
                    parent[b.max(a)] = a.min(b);
                }
            }
        }
    }
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut idx: BTreeMap<usize, usize> = BTreeMap::new();
    for i in 0..n {
        let r = find(&mut parent, i);
        let g = *idx.entry(r).or_insert_with(|| {
            groups.push(Vec::new());
            groups.len() - 1
        });
        groups[g].push(i);
    }
    groups
}

/// Hückel 4n+2 test on a ring (ordered cycle of atom ids, as returned by [`sssr`]).
/// Works on Kekulé input (Single/Double bonds) as well as on aromatic-flag / Aromatic-bond input.
pub fn is_aromatic_ring(m: &Molecule, ring: &[AtomId]) -> bool {
    let n = ring.len();
    if n < 3 || ring.iter().any(|&a| a >= m.atoms.len()) {
        return false;
    }
    let mut pi = 0u32;
    for k in 0..n {
        let a = ring[k];
        let prev = ring[(k + n - 1) % n];
        let next = ring[(k + 1) % n];
        let at = &m.atoms[a];
        let mut ring_double = false;
        let mut ring_arom = false;
        let mut exo_double = false;
        for (_, b) in m.bonds_of(a) {
            let o = b.other(a);
            let in_ring_nb = o == prev || o == next;
            match b.order {
                BondOrder::Double if in_ring_nb => ring_double = true,
                BondOrder::Aromatic if in_ring_nb => ring_arom = true,
                BondOrder::Double | BondOrder::Triple => exo_double = true,
                _ => {}
            }
        }
        let heavy_deg = m.degree(a);
        let h = m.implicit_h(a) as usize;
        let total_deg = heavy_deg + h;
        if ring_double {
            pi += 1;
        } else if ring_arom {
            pi += match at.z {
                8 | 16 | 34 => 2,
                7 | 15 | 33 => {
                    if at.charge > 0 {
                        1
                    } else if total_deg >= 3 {
                        2
                    } else {
                        1
                    }
                }
                6 => {
                    if at.charge < 0 {
                        2
                    } else if at.charge > 0 || exo_double {
                        0
                    } else {
                        1
                    }
                }
                5 => 0,
                _ => 1,
            };
        } else if exo_double {
            // e.g. carbonyl carbon in a ring: no electrons to the ring
            pi += 0;
        } else {
            match at.z {
                7 | 15 | 33 if at.charge <= 0 => pi += 2,
                8 | 16 | 34 => pi += 2,
                6 if at.charge < 0 => pi += 2,
                6 if at.charge > 0 => pi += 0,
                5 => pi += 0,
                _ => return false,
            }
        }
    }
    pi >= 2 && pi % 4 == 2
}

/// Mark atoms of Hückel-aromatic rings as aromatic (Kekulé input such as
/// PubChem's `C1=CC=CC=C1` becomes recognisably aromatic). Bond orders are
/// left untouched (Kekulé), so implicit hydrogens are unchanged.
pub fn perceive_aromaticity(m: &mut Molecule) {
    let rings = sssr(m);
    let arom: Vec<Vec<AtomId>> = rings.into_iter().filter(|r| is_aromatic_ring(m, r)).collect();
    for r in arom {
        for a in r {
            m.atoms[a].aromatic = true;
        }
    }
}
