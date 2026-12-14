use structura_core::{io::smiles::parse_smiles, library::*};

#[test]
fn all_named_molecules_parse() {
    let mut bad = vec![];
    for (name, smi) in named_molecules() {
        match parse_smiles(smi) {
            Ok(m) => println!("{name:32} {}", m.formula()),
            Err(e) => bad.push(format!("{name}: {e}")),
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

#[test]
fn all_bricks_build() {
    let b = builtin_bricks();
    for br in &b {
        println!("{:14} {:22} {:10} ports={}", br.category, br.id, br.molecule.formula(), br.ports.len());
    }
    assert!(b.len() >= 40, "only {} bricks", b.len());
}

#[test]
fn snap_glycine_alanine_peptide() {
    use structura_core::Assembly;
    let g = Assembly::from(&find_brick("glycine").unwrap());
    let a = Assembly::from(&find_brick("alanine").unwrap());
    let pc = g.ports.iter().position(|p| p.name == "C-term").unwrap();
    let pn = a.ports.iter().position(|p| p.name == "N-term").unwrap();
    let r = g.snap(pc, &a, pn).unwrap();
    assert_eq!(r.assembly.molecule.formula(), "C5H10N2O3"); // Gly-Ala
    assert_eq!(r.byproduct.unwrap().formula(), "H2O");
}

#[test]
fn snapped_tripeptide_has_no_overlapping_atoms() {
    use structura_core::Assembly;
    let get = |id: &str| Assembly::from(&find_brick(id).unwrap());
    let port = |a: &Assembly, n: &str| a.ports.iter().position(|p| p.name == n).unwrap();
    let ga = get("glycine");
    let ala = get("alanine");
    let r = ga.snap(port(&ga, "C-term"), &ala, port(&ala, "N-term")).unwrap().assembly;
    let ser = get("serine");
    let r = r.snap(port(&r, "C-term"), &ser, port(&ser, "N-term")).unwrap().assembly;
    let at = &r.molecule.atoms;
    for i in 0..at.len() {
        for j in i + 1..at.len() {
            let d = at[i].pos.sub(at[j].pos).len();
            assert!(d > 0.5, "atoms {i} and {j} overlap ({d:.2})");
        }
    }
}
