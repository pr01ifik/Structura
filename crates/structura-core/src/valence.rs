//! Chemical validity rules: maximum valence per atom.
//!
//! Used by the editors to refuse "illegal" edits (pentavalent carbon, divalent
//! hydrogen, neutral trivalent oxygen...). Second-period elements obey the octet
//! rule strictly; heavier main-group elements may expand it up to their highest
//! listed valence (P 5, S 6, Cl/Br/I 7). Metals, noble gases and dummy atoms are
//! not checked.

use crate::molecule::{AtomId, Molecule};
use crate::Lang;

#[derive(Debug, Clone, PartialEq)]
pub struct ValenceIssue {
    pub atom: AtomId,
    pub symbol: &'static str,
    pub used: u32,
    pub max: u32,
}

impl ValenceIssue {
    pub fn message(&self, lang: Lang) -> String {
        match lang {
            Lang::En => format!(
                "{} atom {} would have valence {} (maximum {}).",
                self.symbol, self.atom + 1, self.used, self.max
            ),
            Lang::Fr => format!(
                "L'atome {} n°{} aurait une valence de {} (maximum {}).",
                self.symbol, self.atom + 1, self.used, self.max
            ),
            Lang::Es => format!(
                "El átomo {} n.º {} tendría valencia {} (máximo {}).",
                self.symbol, self.atom + 1, self.used, self.max
            ),
        }
    }
}

/// Maximum number of bonds (bond orders + explicit H + radicals) for an element
/// with a given formal charge. `None` = not checked.
pub fn max_valence(z: u8, charge: i8) -> Option<u32> {
    let e = crate::elements::element(z);
    if z == 0 || e.valences.is_empty() {
        return None;
    }
    let is_main_group = matches!(e.group, 1 | 2 | 13..=17);
    if !is_main_group {
        return None;
    }
    let q = charge as i32;
    let base: i32 = if e.period <= 2 {
        // octet rule: H 1, B 3, C 4, N 3, O 2, F 1 (Li/Be by group)
        match e.group {
            1 => 1,
            2 => 2,
            13 => 3,
            14 => 4,
            15 => 3,
            16 => 2,
            17 => 1,
            _ => return None,
        }
    } else if e.group == 17 {
        7 // ClO4-, IO4-, BrF5... hypervalent halogens
    } else {
        *e.valences.iter().max().unwrap() as i32
    };
    // charge: for N/O/F-like (groups 15-17) a + charge adds a bond (NH4+, H3O+),
    // a - charge removes one (O-, NH2-). For B/C-like, any charge removes one
    // (carbocation / carbanion), except borate B- which accepts 4.
    let v = match e.group {
        15..=17 => base + q,
        13 if q < 0 => base - q,
        _ => base - q.abs(),
    };
    Some(v.max(0) as u32)
}

impl Molecule {
    /// Valence currently used by an atom: bond orders (aromatic rounded up per
    /// atom), explicit H count and radical electrons. Implicit H are not counted.
    pub fn valence_used(&self, a: AtomId) -> u32 {
        let at = &self.atoms[a];
        let mut bonds = self.bond_valence(a);
        if at.aromatic {
            bonds = bonds.ceil();
        }
        bonds.round() as u32 + at.explicit_h.unwrap_or(0) as u32 + at.radical as u32
    }

    pub fn max_valence(&self, a: AtomId) -> Option<u32> {
        let at = &self.atoms[a];
        max_valence(at.z, at.charge)
    }

    pub fn valence_ok(&self, a: AtomId) -> bool {
        match self.max_valence(a) {
            Some(m) => self.valence_used(a) <= m,
            None => true,
        }
    }

    /// All atoms exceeding their maximum valence.
    pub fn valence_issues(&self) -> Vec<ValenceIssue> {
        (0..self.atoms.len())
            .filter_map(|a| {
                let max = self.max_valence(a)?;
                let used = self.valence_used(a);
                (used > max).then(|| ValenceIssue { atom: a, symbol: self.atoms[a].symbol(), used, max })
            })
            .collect()
    }

    /// Apply an edit only if it does not create new valence violations.
    /// Atoms that were already invalid (e.g. imported as is) are tolerated as
    /// long as the edit does not make them worse. On refusal the molecule is
    /// left untouched and the offending atoms are returned.
    pub fn try_edit(&mut self, edit: impl FnOnce(&mut Molecule)) -> Result<(), Vec<ValenceIssue>> {
        let before: std::collections::HashMap<AtomId, u32> = self
            .valence_issues()
            .into_iter()
            .map(|i| (i.atom, i.used))
            .collect();
        let mut trial = self.clone();
        edit(&mut trial);
        // indices may shift if atoms were removed; only compare when the count is stable
        let same_layout = trial.atoms.len() >= self.atoms.len();
        let new_issues: Vec<ValenceIssue> = trial
            .valence_issues()
            .into_iter()
            .filter(|i| match (same_layout, before.get(&i.atom)) {
                (true, Some(&old)) => i.used > old,
                _ => true,
            })
            .collect();
        if new_issues.is_empty() {
            *self = trial;
            Ok(())
        } else {
            Err(new_issues)
        }
    }
}
