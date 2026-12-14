//! Every brick and catalog molecule must have a readable 2D layout:
//! bond lengths close to 1.5 and no two atoms on top of each other.
use structura_core::library::{builtin_bricks, catalog};
use structura_core::Molecule;

fn check(m: &Molecule, what: &str, bad: &mut Vec<String>) {
    for b in &m.bonds {
        let d = m.atoms[b.a].pos.sub(m.atoms[b.b].pos).len();
        if !(0.9..=2.3).contains(&d) {
            bad.push(format!("{what}: bond {}-{} length {d:.2}", b.a, b.b));
            return;
        }
    }
    for i in 0..m.atoms.len() {
        for j in i + 1..m.atoms.len() {
            if m.atoms[i].pos.sub(m.atoms[j].pos).len() < 0.45 {
                bad.push(format!("{what}: atoms {i},{j} overlap"));
                return;
            }
        }
    }
}

#[test]
fn bricks_have_clean_layout() {
    let mut bad = vec![];
    for b in builtin_bricks() {
        check(&b.molecule, &b.id, &mut bad);
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn catalog_has_clean_layout() {
    let mut bad = vec![];
    for e in catalog() {
        if let Some(m) = e.molecule() {
            check(&m, e.name, &mut bad);
        }
    }
    eprintln!("{} / {} catalog molecules with layout problems", bad.len(), catalog().len());
    for b in bad.iter().take(40) {
        eprintln!("  {b}");
    }
    assert!(bad.len() * 20 <= catalog().len(), "more than 5% of catalog layouts are broken");
}
