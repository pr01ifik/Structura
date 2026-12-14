use structura_core::{io::smiles::parse_smiles, Atom, BondOrder, Molecule};

fn v(s: &str) -> Molecule {
    parse_smiles(s).unwrap()
}

#[test]
fn common_molecules_are_valid() {
    for s in ["C", "CC(=O)O", "c1ccccc1", "C[N+](C)(C)C", "[NH4+]", "[O-]C=O", "OP(=O)(O)O",
              "CS(=O)(=O)O", "OCl(=O)(=O)=O", "C#N", "[CH3+]", "[BH4-]", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
              "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O", "C[S+](C)C", "[Na+].[Cl-]"] {
        let m = v(s);
        assert!(m.valence_issues().is_empty(), "{s}: {:?}", m.valence_issues());
    }
}

#[test]
fn illegal_edits_are_refused() {
    // pentavalent carbon
    let mut m = v("C(C)(C)(C)C");
    let n = m.atoms.len();
    let r = m.try_edit(|m| {
        let x = m.add_atom(Atom::new(6));
        m.add_bond(0, x, BondOrder::Single);
    });
    assert!(r.is_err());
    assert_eq!(m.atoms.len(), n, "molecule untouched");
    // C=O to C#O on a ketone carbon with two neighbours -> C valence 5
    let mut k = v("CC(=O)C");
    let b = k.bond_between(1, 2).unwrap();
    assert!(k.try_edit(|m| m.bonds[b].order = BondOrder::Triple).is_err());
    // divalent hydrogen
    let mut h = v("[H]C");
    assert!(h.try_edit(|m| {
        let x = m.add_atom(Atom::new(6));
        m.add_bond(0, x, BondOrder::Single);
    }).is_err());
    // neutral O with 3 bonds refused, O+ allowed
    let mut e = v("COC");
    assert!(e.try_edit(|m| {
        let x = m.add_atom(Atom::new(6));
        m.add_bond(1, x, BondOrder::Single);
    }).is_err());
    assert!(e.try_edit(|m| {
        m.atoms[1].charge = 1;
        let x = m.add_atom(Atom::new(6));
        m.add_bond(1, x, BondOrder::Single);
    }).is_ok());
}

#[test]
fn legal_edits_pass_and_hypervalent_p_s_allowed() {
    let mut m = v("CC");
    assert!(m.try_edit(|m| { let b = m.bond_between(0, 1).unwrap(); m.bonds[b].order = BondOrder::Triple; }).is_ok());
    assert_eq!(m.formula(), "C2H2");
    let mut p = v("P(O)(O)O");
    assert!(p.try_edit(|m| { let x = m.add_atom(Atom::new(8)); m.add_bond(0, x, BondOrder::Double); }).is_ok());
}
