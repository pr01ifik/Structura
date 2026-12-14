//! "Lego" bricks: molecular fragments with typed connection ports.
//!
//! A brick is a [`Molecule`] plus a list of [`Port`]s. Two compatible ports snap
//! together like Lego studs. Snapping a nucleophile port (e.g. an -OH oxygen)
//! with an electrophile port (e.g. a carboxyl/anomeric carbon carrying a leaving
//! -OH) is a *condensation*: the leaving atoms are removed and one H2O is released
//! (hydrogens are implicit, so they balance automatically).

use crate::molecule::{Atom, AtomId, BondOrder, Molecule, Vec2};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PortKind {
    /// Donates an electron pair: -OH, -NH2, -SH, phosphate O-. Loses one implicit H.
    Nucleophile,
    /// Accepts: carbon/phosphorus that carries leaving atoms (usually an -OH).
    Electrophile,
    /// Plain bond (C-C, C-H replacement). Loses one implicit H, no leaving group.
    Generic,
}

impl PortKind {
    pub fn compatible(self, other: PortKind) -> bool {
        use PortKind::*;
        matches!(
            (self, other),
            (Nucleophile, Electrophile)
                | (Electrophile, Nucleophile)
                | (Generic, Generic)
                | (Generic, Nucleophile)
                | (Nucleophile, Generic)
        )
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Port {
    /// Human name, e.g. "O6", "anomeric C1", "N-term".
    pub name: String,
    pub kind: PortKind,
    /// Atom that forms the new bond.
    pub attach: AtomId,
    /// Atoms removed when the port is consumed (e.g. the O of a leaving -OH).
    pub leaving: Vec<AtomId>,
}

/// Library entry: a reusable fragment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Brick {
    pub id: String,
    pub name: String,
    /// Palette category, e.g. "Sucres", "Acides aminés", "Groupes fonctionnels".
    pub category: String,
    /// SMILES source (for display / re-parsing).
    pub smiles: String,
    pub molecule: Molecule,
    pub ports: Vec<Port>,
    /// RGB color of the brick in the Lego view.
    pub color: [u8; 3],
}

/// Result of snapping two pieces.
#[derive(Debug, Clone, PartialEq)]
pub struct SnapResult {
    pub assembly: Assembly,
    /// Small molecule released, e.g. H2O for a condensation.
    pub byproduct: Option<Molecule>,
}

/// A molecule under construction, with the ports still free.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct Assembly {
    pub molecule: Molecule,
    pub ports: Vec<Port>,
    /// Ids of the bricks used, in order.
    pub history: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum SnapError {
    #[error("port index out of range")]
    BadPort,
    #[error("ports {0:?} and {1:?} are not compatible")]
    Incompatible(PortKind, PortKind),
    #[error("attach atom has no hydrogen to give up")]
    NoHydrogen,
}

impl From<&Brick> for Assembly {
    fn from(b: &Brick) -> Self {
        Assembly {
            molecule: b.molecule.clone(),
            ports: b.ports.clone(),
            history: vec![b.id.clone()],
        }
    }
}

fn outward(m: &Molecule, a: AtomId) -> Vec2 {
    let p = m.atoms[a].pos;
    let ns = m.neighbors(a);
    if ns.is_empty() {
        return Vec2::new(1.0, 0.0);
    }
    let mut c = Vec2::default();
    for n in &ns {
        c = c.add(m.atoms[*n].pos);
    }
    let c = c.scale(1.0 / ns.len() as f64);
    let d = p.sub(c);
    let l = d.len();
    if l < 1e-6 {
        Vec2::new(1.0, 0.0)
    } else {
        d.scale(1.0 / l)
    }
}

/// Unit vector along which a port forms its new bond.
fn port_direction(m: &Molecule, p: &Port) -> Vec2 {
    if let Some(&l) = p.leaving.first() {
        let d = m.atoms[l].pos.sub(m.atoms[p.attach].pos);
        let n = d.len();
        if n > 1e-6 {
            return d.scale(1.0 / n);
        }
    }
    // outward, ignoring leaving atoms
    let pos = m.atoms[p.attach].pos;
    let ns: Vec<AtomId> = m.neighbors(p.attach).into_iter().filter(|n| !p.leaving.contains(n)).collect();
    if ns.is_empty() {
        return outward(m, p.attach);
    }
    let mut c = Vec2::default();
    for n in &ns {
        c = c.add(m.atoms[*n].pos);
    }
    let d = pos.sub(c.scale(1.0 / ns.len() as f64));
    if d.len() < 1e-6 {
        // linear/symmetric: perpendicular to the first neighbour bond
        let b = m.atoms[ns[0]].pos.sub(pos);
        let n = b.len().max(1e-6);
        Vec2::new(-b.y / n, b.x / n)
    } else {
        d.scale(1.0 / d.len())
    }
}

fn rotate(v: Vec2, ang: f64) -> Vec2 {
    let (s, c) = ang.sin_cos();
    Vec2::new(v.x * c - v.y * s, v.x * s + v.y * c)
}

impl Assembly {
    /// Snap `other` onto `self` using `self.ports[port_a]` and `other.ports[port_b]`.
    pub fn snap(&self, port_a: usize, other: &Assembly, port_b: usize) -> Result<SnapResult, SnapError> {
        let pa = self.ports.get(port_a).ok_or(SnapError::BadPort)?.clone();
        let pb = other.ports.get(port_b).ok_or(SnapError::BadPort)?.clone();
        if !pa.kind.compatible(pb.kind) {
            return Err(SnapError::Incompatible(pa.kind, pb.kind));
        }

        // --- geometry: place `other` so that its attach atom sits one bond away.
        let mut ob = other.molecule.clone();
        // Bond direction: towards the leaving atom (its slot becomes free), else outward.
        let da = port_direction(&self.molecule, &pa);
        let target = self.molecule.atoms[pa.attach].pos.add(da.scale(1.5));
        let db = port_direction(&ob, &pb);
        let want = da.scale(-1.0);
        let ang = want.y.atan2(want.x) - db.y.atan2(db.x);
        let pivot = ob.atoms[pb.attach].pos;
        for at in &mut ob.atoms {
            at.pos = rotate(at.pos.sub(pivot), ang).add(target);
        }

        // --- topology
        let mut m = self.molecule.clone();
        let off = m.merge(&ob);
        let b_attach = pb.attach + off;
        m.add_bond(pa.attach, b_attach, BondOrder::Single);

        // atoms to delete (leaving groups of both ports), highest index first
        let mut leaving: Vec<AtomId> = pa.leaving.clone();
        leaving.extend(pb.leaving.iter().map(|x| x + off));
        let byproduct = if leaving.is_empty() {
            if pa.kind == PortKind::Generic && pb.kind == PortKind::Generic {
                let mut h2 = Molecule::new("H2");
                let h = h2.add_atom(Atom::new(1));
                let h_ = h2.add_atom(Atom::new(1));
                h2.add_bond(h, h_, BondOrder::Single);
                Some(h2)
            } else {
                None
            }
        } else {
            // leaving -OH + H from the nucleophile -> water
            let mut w = Molecule::new("H2O");
            w.add_atom(Atom::new(8));
            Some(w)
        };

        // build remapped port list (minus consumed ports)
        let mut ports: Vec<Port> = Vec::new();
        for (i, p) in self.ports.iter().enumerate() {
            if i != port_a {
                ports.push(p.clone());
            }
        }
        for (i, p) in other.ports.iter().enumerate() {
            if i != port_b {
                ports.push(Port {
                    name: p.name.clone(),
                    kind: p.kind,
                    attach: p.attach + off,
                    leaving: p.leaving.iter().map(|x| x + off).collect(),
                });
            }
        }

        leaving.sort_unstable();
        leaving.dedup();
        for &del in leaving.iter().rev() {
            m.remove_atom(del);
            ports.retain(|p| p.attach != del && !p.leaving.contains(&del));
            for p in &mut ports {
                if p.attach > del {
                    p.attach -= 1;
                }
                for l in &mut p.leaving {
                    if *l > del {
                        *l -= 1;
                    }
                }
            }
        }

        let mut history = self.history.clone();
        history.extend(other.history.iter().cloned());
        m.name = history.join("-");
        Ok(SnapResult {
            assembly: Assembly {
                molecule: m,
                ports,
                history,
            },
            byproduct,
        })
    }

    /// Indices of ports in `other` compatible with `self.ports[port_a]`.
    pub fn compatible_ports(&self, port_a: usize, other: &Assembly) -> Vec<usize> {
        let Some(pa) = self.ports.get(port_a) else {
            return vec![];
        };
        other
            .ports
            .iter()
            .enumerate()
            .filter(|(_, p)| pa.kind.compatible(p.kind))
            .map(|(i, _)| i)
            .collect()
    }
}
