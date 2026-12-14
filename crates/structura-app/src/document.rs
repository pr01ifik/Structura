//! Modèle de document : liste de pièces (molécules / assemblages) sur un canevas infini,
//! avec pile d'annulation / rétablissement par instantanés.

use serde::{Deserialize, Serialize};
use std::hash::{Hash, Hasher};
use structura_core::{Assembly, Brick, Molecule, Port, Vec2};

#[derive(Clone, Serialize, Deserialize)]
pub struct Piece {
    pub id: u64,
    pub name: String,
    pub molecule: Molecule,
    /// Ports encore libres (vide pour les molécules importées / dessinées).
    pub ports: Vec<Port>,
    pub history: Vec<String>,
    /// Couleur de brique (mode Lego).
    pub color: Option<[u8; 3]>,
}

impl Piece {
    pub fn display_name(&self) -> String {
        if !self.name.is_empty() {
            self.name.clone()
        } else if !self.molecule.name.is_empty() {
            self.molecule.name.clone()
        } else {
            self.molecule.formula()
        }
    }

    pub fn assembly(&self) -> Assembly {
        Assembly { molecule: self.molecule.clone(), ports: self.ports.clone(), history: self.history.clone() }
    }

    /// Centre et rectangle englobant (min, max) en coordonnées monde.
    pub fn bounds(&self) -> (Vec2, Vec2) {
        self.molecule.bounds()
    }

    pub fn center(&self) -> Vec2 {
        let (lo, hi) = self.bounds();
        Vec2::new((lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0)
    }

    pub fn translate(&mut self, d: Vec2) {
        self.molecule.translate(d);
    }

    /// Supprime un atome en conservant la cohérence des ports.
    pub fn remove_atom(&mut self, del: usize) {
        if del >= self.molecule.atoms.len() {
            return;
        }
        self.molecule.remove_atom(del);
        self.ports.retain(|p| p.attach != del && !p.leaving.contains(&del));
        for p in &mut self.ports {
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

    /// Sépare en composantes connexes (une pièce par composante). Les ports suivent leur atome.
    pub fn split(&self) -> Vec<Piece> {
        let comps = self.molecule.components();
        if comps.len() <= 1 {
            return vec![self.clone()];
        }
        let mut out = Vec::new();
        for comp in comps {
            let mut map = std::collections::HashMap::new();
            for (new, &old) in comp.iter().enumerate() {
                map.insert(old, new);
            }
            let ports = self
                .ports
                .iter()
                .filter(|p| map.contains_key(&p.attach))
                .map(|p| Port {
                    name: p.name.clone(),
                    kind: p.kind,
                    attach: map[&p.attach],
                    leaving: p.leaving.iter().filter_map(|l| map.get(l).copied()).collect(),
                })
                .collect();
            out.push(Piece {
                id: 0,
                name: String::new(),
                molecule: self.molecule.submolecule(&comp),
                ports,
                history: self.history.clone(),
                color: self.color,
            });
        }
        out
    }
}

#[derive(Clone, Serialize, Deserialize, Default)]
pub struct Doc {
    pub pieces: Vec<Piece>,
    pub next_id: u64,
}

impl Doc {
    pub fn piece(&self, id: u64) -> Option<&Piece> {
        self.pieces.iter().find(|p| p.id == id)
    }
    pub fn piece_mut(&mut self, id: u64) -> Option<&mut Piece> {
        self.pieces.iter_mut().find(|p| p.id == id)
    }
    pub fn index_of(&self, id: u64) -> Option<usize> {
        self.pieces.iter().position(|p| p.id == id)
    }

    fn alloc(&mut self) -> u64 {
        self.next_id += 1;
        self.next_id
    }

    pub fn add_piece(&mut self, mut p: Piece) -> u64 {
        p.id = self.alloc();
        let id = p.id;
        self.pieces.push(p);
        id
    }

    pub fn add_molecule(&mut self, m: Molecule) -> u64 {
        self.add_piece(Piece { id: 0, name: String::new(), molecule: m, ports: vec![], history: vec![], color: None })
    }

    pub fn add_brick(&mut self, b: &Brick) -> u64 {
        let a = Assembly::from(b);
        self.add_piece(Piece {
            id: 0,
            name: b.name.clone(),
            molecule: a.molecule,
            ports: a.ports,
            history: a.history,
            color: Some(b.color),
        })
    }

    /// Abscisse monde à droite de tout le contenu (pour placer un nouvel objet).
    pub fn free_x(&self) -> f64 {
        let mut x = f64::NEG_INFINITY;
        for p in &self.pieces {
            if p.molecule.atoms.is_empty() {
                continue;
            }
            x = x.max(p.bounds().1.x);
        }
        if x.is_finite() {
            x + 3.5
        } else {
            0.0
        }
    }

    /// Centre une pièce sur `at`.
    pub fn center_piece_on(&mut self, id: u64, at: Vec2) {
        if let Some(p) = self.piece_mut(id) {
            let c = p.center();
            p.translate(at.sub(c));
        }
    }

    pub fn remove_piece(&mut self, id: u64) {
        self.pieces.retain(|p| p.id != id);
    }

    /// Remplace la pièce `id` par ses composantes connexes (après une suppression).
    pub fn normalize_piece(&mut self, id: u64) {
        let Some(idx) = self.index_of(id) else { return };
        if self.pieces[idx].molecule.atoms.is_empty() {
            self.pieces.remove(idx);
            return;
        }
        let parts = self.pieces[idx].split();
        if parts.len() <= 1 {
            return;
        }
        let name = self.pieces[idx].name.clone();
        self.pieces.remove(idx);
        for (k, mut p) in parts.into_iter().enumerate() {
            if k == 0 {
                p.name = name.clone();
            }
            let mut p = p;
            p.id = self.alloc();
            self.pieces.insert(idx + k, p);
        }
    }
}

/// Empreinte de la topologie (atomes, liaisons) — invalide les caches de calcul.
pub fn topo_hash(m: &Molecule) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    for a in &m.atoms {
        (a.z, a.charge, a.explicit_h, a.aromatic, a.radical).hash(&mut h);
    }
    for b in &m.bonds {
        (b.a, b.b, b.order as u8, b.stereo as u8).hash(&mut h);
    }
    h.finish()
}

#[derive(Default)]
pub struct History {
    undo: Vec<Doc>,
    redo: Vec<Doc>,
}

impl History {
    /// À appeler AVANT de modifier le document.
    pub fn checkpoint(&mut self, doc: &Doc) {
        self.undo.push(doc.clone());
        if self.undo.len() > 100 {
            self.undo.remove(0);
        }
        self.redo.clear();
    }
    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }
    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }
    pub fn undo(&mut self, doc: &mut Doc) -> bool {
        if let Some(prev) = self.undo.pop() {
            self.redo.push(std::mem::replace(doc, prev));
            true
        } else {
            false
        }
    }
    pub fn redo(&mut self, doc: &mut Doc) -> bool {
        if let Some(next) = self.redo.pop() {
            self.undo.push(std::mem::replace(doc, next));
            true
        } else {
            false
        }
    }
    pub fn clear(&mut self) {
        self.undo.clear();
        self.redo.clear();
    }
}

/// Projet enregistré (.structura).
#[derive(Serialize, Deserialize, Default)]
pub struct Project {
    pub doc: Doc,
    #[serde(default)]
    pub equations: Vec<String>,
    #[serde(default)]
    pub script: String,
}
