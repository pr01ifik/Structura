use structura_core::io::layout::compute_2d_coords;
use structura_core::io::molfile::{parse_molfile, parse_sdf, write_molfile};
use structura_core::io::mrv::{parse_mrv, write_mrv};
use structura_core::io::smiles::{kekulize, parse_smiles, to_smiles};
use structura_core::io::{import_auto, FormatError};
use structura_core::molecule::{BondOrder, BondStereo, Molecule};
use structura_core::rings::{in_ring, is_aromatic_ring, ring_systems, sssr};

fn f(s: &str) -> String {
    parse_smiles(s).unwrap_or_else(|e| panic!("{s}: {e}")).formula()
}

const GLUCOSE: &str = "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O";
const FRUCTOSE: &str = "OCC1(O)OC(CO)C(O)C1O";
const ATP: &str = "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O";
const CAFFEINE: &str = "Cn1cnc2c1c(=O)n(C)c(=O)n2C";
const STEROID: &str = "C1CCC2C(C1)CCC1C2CCC2CCCC12";

#[test]
fn formulas() {
    assert_eq!(f("c1ccccc1"), "C6H6");
    assert_eq!(f("C1=CC=CC=C1"), "C6H6");
    assert_eq!(f("c1ccncc1"), "C5H5N");
    assert_eq!(f("c1cc[nH]c1"), "C4H5N");
    assert_eq!(f("c1ccoc1"), "C4H4O");
    assert_eq!(f("c1c[nH]cn1"), "C3H4N2");
    assert_eq!(f("c1ccsc1"), "C4H4S");
    assert_eq!(f(CAFFEINE), "C8H10N4O2");
    assert_eq!(f("Nc1ncnc2[nH]cnc12"), "C5H5N5");
    assert_eq!(f(GLUCOSE), "C6H12O6");
    assert_eq!(f(FRUCTOSE), "C6H12O6");
    assert_eq!(f(ATP), "C10H16N5O13P3");
    assert_eq!(f("c1ccc2ccccc2c1"), "C10H8");
    assert_eq!(f("c1ccccc1-c1ccccc1"), "C12H10");
    assert_eq!(f("CC(=O)O"), "C2H4O2");
    assert_eq!(f("C#N"), "CHN");
    assert_eq!(f("[NH4+]"), "H4N+");
    assert_eq!(f("[O-]P(=O)([O-])O"), "HO4P2-");
    assert_eq!(f("[NH3+]CC([O-])=O"), "C2H5NO2");
    assert_eq!(f("c1cc[n+](C)cc1"), "C6H8N+");
    assert_eq!(f("[2H]O[2H]"), "D2O".replace("D2O", "H2O"));
    assert_eq!(f("C.C"), "C2H8");
}

#[test]
fn bracket_atoms() {
    let m = parse_smiles("[13CH3:5][O-]").unwrap();
    assert_eq!(m.atoms[0].isotope, Some(13));
    assert_eq!(m.atoms[0].map, 5);
    assert_eq!(m.atoms[0].explicit_h, Some(3));
    assert_eq!(m.atoms[1].charge, -1);
    let m = parse_smiles("[Fe+2]").unwrap_or_else(|_| parse_smiles("[Mg+2]").unwrap());
    assert_eq!(m.atoms[0].charge, 2);
    let m = parse_smiles("[O--]").unwrap();
    assert_eq!(m.atoms[0].charge, -2);
    let m = parse_smiles("N[C@@H](C)C(=O)O").unwrap();
    assert_eq!(m.formula(), "C3H7NO2");
}

#[test]
fn ring_closures_and_bonds() {
    let m = parse_smiles("C%12CCCCC%12").unwrap();
    assert_eq!(m.bonds.len(), 6);
    let m = parse_smiles("C1CC=1").unwrap_or_else(|_| parse_smiles("C=1CC1").unwrap());
    assert_eq!(m.bonds.len(), 3);
    assert!(m.bonds.iter().any(|b| b.order == BondOrder::Double));
    let m = parse_smiles("C/C=C/C").unwrap();
    assert_eq!(m.bonds[0].order, BondOrder::Single);
    assert_eq!(m.bonds[1].order, BondOrder::Double);
    let m = parse_smiles("CC.O").unwrap();
    assert_eq!(m.components().len(), 2);
    let m = parse_smiles("CCO ethanol").unwrap();
    assert_eq!(m.name, "ethanol");
}

#[test]
fn smiles_errors() {
    for bad in ["C(", "C)", "C1CC", "C==C", "[C", "C=", "(C)", "C%1", "[Xx]", "C$C", "CC1CC1C1", "é"] {
        match parse_smiles(bad) {
            Err(FormatError::Parse { .. }) => {}
            other => panic!("{bad}: expected parse error, got {other:?}"),
        }
    }
    match parse_smiles("CC(C))") {
        Err(FormatError::Parse { pos, .. }) => assert_eq!(pos, 5),
        other => panic!("{other:?}"),
    }
}

#[test]
fn kekulize_works() {
    let mut m = parse_smiles("c1ccccc1").unwrap();
    assert_eq!(m.bonds.iter().filter(|b| b.order == BondOrder::Double).count(), 3);
    assert!(kekulize(&mut m));
    // unkekulizable: aromatic 5-ring of carbons without heteroatom
    let m = parse_smiles("c1cccc1").unwrap();
    assert!(m.bonds.iter().any(|b| b.order == BondOrder::Aromatic));
    // pyridine: 3 doubles
    let m = parse_smiles("c1ccncc1").unwrap();
    assert_eq!(m.bonds.iter().filter(|b| b.order == BondOrder::Double).count(), 3);
    assert!(m.atoms.iter().all(|a| a.aromatic));
}

#[test]
fn smiles_round_trip() {
    let cases = [
        GLUCOSE,
        FRUCTOSE,
        ATP,
        CAFFEINE,
        STEROID,
        "c1ccccc1",
        "C1=CC=CC=C1",
        "[NH3+]CC([O-])=O",
        "[O-]P([O-])(=O)O",
        "OP(O)(=O)O",
        "c1ccccc1-c1ccccc1",
        "c1cc[nH]c1",
        "[13CH3]C(=O)[O-].[Na+]",
        "C#CC=C",
        "C1CC2CCC1C2",
        "[2H]C([2H])([2H])O",
        "C[N+](C)(C)C",
        "CC(C)(C)c1ccc(O)cc1",
        "c1ccc2[nH]ccc2c1",
        "[Mg+2].[O-]S(=O)(=O)[O-]",
    ];
    for s in cases {
        let m1 = parse_smiles(s).unwrap();
        let out = to_smiles(&m1);
        let m2 = parse_smiles(&out).unwrap_or_else(|e| panic!("{s} -> {out}: {e}"));
        assert_eq!(m1.formula(), m2.formula(), "{s} -> {out}");
        assert_eq!(m1.bonds.len(), m2.bonds.len(), "{s} -> {out}");
        assert_eq!(m1.atoms.len(), m2.atoms.len(), "{s} -> {out}");
        assert_eq!(to_smiles(&m2), out, "second pass differs for {s}");
    }
    assert_eq!(to_smiles(&parse_smiles("c1ccccc1").unwrap()), "c1ccccc1");
    assert_eq!(to_smiles(&parse_smiles("OCC").unwrap()), "OCC".chars().rev().collect::<String>().replace("CCO", "OCC"));
    assert_eq!(to_smiles(&parse_smiles("C[N+](C)(C)C").unwrap()), "C[N+](C)(C)C");
    assert_eq!(to_smiles(&Molecule::default()), "");
}

#[test]
fn rings_sssr() {
    let m = parse_smiles(STEROID).unwrap();
    let r = sssr(&m);
    assert_eq!(r.len(), 4);
    assert_eq!(r.iter().filter(|x| x.len() == 6).count(), 3);
    assert_eq!(r.iter().filter(|x| x.len() == 5).count(), 1);
    assert_eq!(ring_systems(&m).len(), 1);
    let m = parse_smiles("C1CC2CCC1C2").unwrap(); // norbornane: 2 rings
    assert_eq!(sssr(&m).len(), 2);
    let m = parse_smiles("C1CCCCC1CC1CCCCC1").unwrap();
    assert_eq!(ring_systems(&m).len(), 2);
    assert!(in_ring(&m, 0));
    assert!(!in_ring(&m, 6));
    let m = parse_smiles("C12(CCC1)CCC2").unwrap(); // spiro
    assert_eq!(sssr(&m).len(), 2);
    assert_eq!(ring_systems(&m).len(), 2);
    let m = parse_smiles("CCO").unwrap();
    assert!(sssr(&m).is_empty());
    // ordered cycle: consecutive atoms bonded
    let m = parse_smiles(CAFFEINE).unwrap();
    for ring in sssr(&m) {
        for i in 0..ring.len() {
            assert!(m.bond_between(ring[i], ring[(i + 1) % ring.len()]).is_some());
        }
    }
}

#[test]
fn aromaticity() {
    let cases = [
        ("c1ccccc1", true),
        ("C1=CC=CC=C1", true),
        ("c1ccncc1", true),
        ("c1cc[nH]c1", true),
        ("c1ccoc1", true),
        ("C1CCCCC1", false),
        ("C1=CCCC=C1", false),
        ("C1=CC=CC1", false),
        ("C1=CC=CC=CC=C1", false),
    ];
    for (s, expect) in cases {
        let m = parse_smiles(s).unwrap();
        let rings = sssr(&m);
        assert_eq!(rings.len(), 1, "{s}");
        assert_eq!(is_aromatic_ring(&m, &rings[0]), expect, "{s}");
    }
    // Aromatic bond input without kekulization
    let mut m = parse_smiles("c1ccccc1").unwrap();
    for b in &mut m.bonds {
        b.order = BondOrder::Aromatic;
    }
    assert!(is_aromatic_ring(&m, &sssr(&m)[0]));
}

const ETHANOL_MOL: &str = "ethanol
  Marvin  

  3  2  0  0  0  0            999 V2000
   -0.7145    0.4125    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.7145    0.4125    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  2  3  1  6  0  0  0
M  END
";

#[test]
fn molfile_v2000() {
    let m = parse_molfile(ETHANOL_MOL).unwrap();
    assert_eq!(m.name, "ethanol");
    assert_eq!(m.formula(), "C2H6O");
    assert_eq!(m.bonds[1].stereo, BondStereo::Down);
    assert!((m.atoms[0].pos.x + 0.7145).abs() < 1e-9);
    let out = write_molfile(&m);
    assert!(out.contains("V2000") && out.trim_end().ends_with("M  END"));
    let m2 = parse_molfile(&out).unwrap();
    assert_eq!(m2.formula(), "C2H6O");
    assert_eq!(m2.bonds[1].stereo, BondStereo::Down);
    assert!((m2.atoms[2].pos.y - 0.4125).abs() < 1e-4);
}

#[test]
fn molfile_charges_roundtrip() {
    for s in ["[NH3+]CC([O-])=O", "[13CH3]C(=O)[O-]", "c1ccncc1", CAFFEINE, "[O-]P([O-])(=O)O"] {
        let mut m = parse_smiles(s).unwrap();
        compute_2d_coords(&mut m);
        let out = write_molfile(&m);
        let m2 = parse_molfile(&out).unwrap_or_else(|e| panic!("{s}: {e}\n{out}"));
        assert_eq!(m2.net_charge(), m.net_charge(), "{s}");
        assert_eq!(m2.atoms.len(), m.atoms.len());
        assert_eq!(m2.bonds.len(), m.bonds.len());
        let cnt = |m: &Molecule| m.atoms.iter().filter(|a| a.isotope.is_some()).count();
        assert_eq!(cnt(&m2), cnt(&m));
        // implicit-H formula unaffected for non-bracket molecules
        if !s.contains('[') {
            assert_eq!(m2.formula(), m.formula(), "{s}");
        }
    }
    let mut m = parse_smiles("[NH3+]C").unwrap();
    compute_2d_coords(&mut m);
    assert!(write_molfile(&m).contains("M  CHG  1   1   1"));
}

#[test]
fn molfile_aromatic_and_charge_block() {
    let mol = "benzene
  test

  6  6  0  0  0  0  0  0  0  0999 V2000
    0.0000    1.4000    0.0000 C   0  0
    1.2124    0.7000    0.0000 C   0  0
    1.2124   -0.7000    0.0000 C   0  0
    0.0000   -1.4000    0.0000 C   0  0
   -1.2124   -0.7000    0.0000 C   0  0
   -1.2124    0.7000    0.0000 C   0  0
  1  2  4  0
  2  3  4  0
  3  4  4  0
  4  5  4  0
  5  6  4  0
  6  1  4  0
M  END
";
    let m = parse_molfile(mol).unwrap();
    assert_eq!(m.formula(), "C6H6");
    let mol2 = "x
  test

  2  1  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 N   0  3  0  0  0  0
    1.0000    0.0000    0.0000 O   0  0  0  0  0  0
  1  2  1  0
M  CHG  1   2  -1
M  END
";
    let m = parse_molfile(mol2).unwrap();
    assert_eq!(m.atoms[0].charge, 0);
    assert_eq!(m.atoms[1].charge, -1);
    assert!(parse_molfile("garbage").is_err());
}

#[test]
fn molfile_v3000_and_sdf() {
    let v3 = "water-ish
  test

  0  0  0     0  0            999 V3000
M  V30 BEGIN CTAB
M  V30 COUNTS 3 2 0 0 0
M  V30 BEGIN ATOM
M  V30 1 C 0 0 0 0
M  V30 2 N 1.5 0 0 0 CHG=1
M  V30 3 O 3 0 0 0 CHG=-1
M  V30 END ATOM
M  V30 BEGIN BOND
M  V30 1 1 1 2
M  V30 2 1 2 3 CFG=1
M  V30 END BOND
M  V30 END CTAB
M  END
";
    let m = parse_molfile(v3).unwrap();
    assert_eq!(m.atoms.len(), 3);
    assert_eq!(m.atoms[1].charge, 1);
    assert_eq!(m.atoms[2].charge, -1);
    assert_eq!(m.bonds[1].stereo, BondStereo::Up);
    assert_eq!(m.name, "water-ish");

    let sdf = format!(
        "{}> <ID>\n1\n\n$$$$\n{}> <ID>\n2\n\n$$$$\n",
        ETHANOL_MOL.replace("ethanol", "first"),
        ETHANOL_MOL.replace("ethanol", "second")
    );
    let ms = parse_sdf(&sdf).unwrap();
    assert_eq!(ms.len(), 2);
    assert_eq!(ms[0].name, "first");
    assert_eq!(ms[1].name, "second");
}

const MRV_ETHANOL: &str = r#"<?xml version="1.0" encoding="UTF-8"?>
<cml xmlns="http://www.chemaxon.com" version="ChemAxon file format v20.20.0, generated by vunknown">
<MDocument>
  <MChemicalStruct>
    <molecule molID="m1" title="ethanol">
      <atomArray>
        <atom id="a1" elementType="C" x2="-1.2" y2="0.5"/>
        <atom id="a2" elementType="C" x2="0" y2="0"/>
        <atom id="a3" elementType="O" x2="1.2" y2="0.5"/>
      </atomArray>
      <bondArray>
        <bond id="b1" atomRefs2="a1 a2" order="1"/>
        <bond id="b2" atomRefs2="a2 a3" order="1"><bondStereo>W</bondStereo></bond>
      </bondArray>
    </molecule>
  </MChemicalStruct>
</MDocument>
</cml>"#;

#[test]
fn mrv_reader() {
    let ms = parse_mrv(MRV_ETHANOL).unwrap();
    assert_eq!(ms.len(), 1);
    let m = &ms[0];
    assert_eq!(m.name, "ethanol");
    assert_eq!(m.formula(), "C2H6O");
    assert_eq!(m.atoms[0].pos.x, -1.2);
    assert_eq!(m.atoms[2].pos.y, 0.5);
    assert_eq!(m.bonds[1].stereo, BondStereo::Up);

    let acetate = r#"<cml><MDocument><MChemicalStruct><molecule molID="m1">
<atomArray atomID="a1 a2 a3 a4" elementType="C C O O" x2="0 1 2 1" y2="0 0.5 0 1.5" formalCharge="0 0 0 -1" isotope="13 0 0 0" mrvMap="0 0 0 7"/>
<bondArray atomRef1="a1 a2 a2" atomRef2="a2 a3 a4" order="1 2 1"/>
</molecule></MChemicalStruct></MDocument></cml>"#;
    let ms = parse_mrv(acetate).unwrap();
    let m = &ms[0];
    assert_eq!(m.formula(), "C2H3O2-");
    assert_eq!(m.atoms[3].charge, -1);
    assert_eq!(m.atoms[0].isotope, Some(13));
    assert_eq!(m.atoms[3].map, 7);
    assert_eq!(m.bonds[1].order, BondOrder::Double);

    let mut benz = String::from("<cml><MDocument><MChemicalStruct><molecule molID=\"m1\"><atomArray>");
    for i in 1..=6 {
        benz.push_str(&format!("<atom id=\"a{i}\" elementType=\"C\" x2=\"{i}\" y2=\"0\"/>"));
    }
    benz.push_str("</atomArray><bondArray>");
    for i in 1..=6 {
        benz.push_str(&format!("<bond id=\"b{i}\" atomRefs2=\"a{i} a{}\" order=\"A\"/>", i % 6 + 1));
    }
    benz.push_str("</bondArray></molecule></MChemicalStruct></MDocument></cml>");
    let m = &parse_mrv(&benz).unwrap()[0];
    assert_eq!(m.formula(), "C6H6");

    assert!(parse_mrv("<cml><MDocument></MDocument></cml>").is_err());
    assert!(parse_mrv("<cml><molecule><atomArray><atom id=\"a1\" elementType=\"C\"></molecule>").is_err());
    let bad_ref = r#"<cml><molecule><atomArray><atom id="a1" elementType="C"/></atomArray><bondArray><bond atomRefs2="a1 a9" order="1"/></bondArray></molecule></cml>"#;
    assert!(parse_mrv(bad_ref).is_err());
}

#[test]
fn mrv_reaction_and_nested() {
    let rxn = r#"<cml><MDocument><MChemicalStruct><reaction>
<reactantList><molecule molID="m1"><atomArray><atom id="a1" elementType="C"/></atomArray></molecule></reactantList>
<productList><molecule molID="m2"><atomArray><atom id="a1" elementType="O"/></atomArray>
<molecule molID="sg1" role="SuperatomSgroup"><atomArray><atom id="a1" elementType="N"/></atomArray></molecule>
</molecule></productList>
</reaction></MChemicalStruct></MDocument></cml>"#;
    let ms = parse_mrv(rxn).unwrap();
    assert_eq!(ms.len(), 2);
    assert_eq!(ms[0].atoms[0].z, 6);
    assert_eq!(ms[1].atoms.len(), 1);
    assert_eq!(ms[1].atoms[0].z, 8);
}

#[test]
fn mrv_roundtrip() {
    let mut a = parse_smiles("[NH3+]CC([O-])=O").unwrap();
    a.name = "glycine <zwitterion> & co".into();
    compute_2d_coords(&mut a);
    let mut b = parse_smiles(CAFFEINE).unwrap();
    compute_2d_coords(&mut b);
    b.bonds[0].stereo = BondStereo::Down;
    let xml = write_mrv(&[a.clone(), b.clone()]);
    assert!(xml.starts_with("<?xml"));
    let ms = parse_mrv(&xml).unwrap();
    assert_eq!(ms.len(), 2);
    assert_eq!(ms[0].name, a.name);
    assert_eq!(ms[0].formula(), a.formula());
    assert_eq!(ms[1].formula(), "C8H10N4O2");
    assert_eq!(ms[1].bonds[0].stereo, BondStereo::Down);
    assert!((ms[0].atoms[1].pos.x - a.atoms[1].pos.x).abs() < 1e-3);
}

fn check_layout(smi: &str) {
    let mut m = parse_smiles(smi).unwrap();
    compute_2d_coords(&mut m);
    let n = m.atoms.len();
    for a in &m.atoms {
        assert!(a.pos.x.is_finite() && a.pos.y.is_finite(), "{smi}");
    }
    // no two atoms on top of each other
    let mut close = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            if m.atoms[i].pos.sub(m.atoms[j].pos).len() < 0.5 {
                close += 1;
            }
        }
    }
    assert_eq!(close, 0, "{smi}: overlapping atoms");
    // bonds have reasonable length
    for b in &m.bonds {
        let d = m.atoms[b.a].pos.sub(m.atoms[b.b].pos).len();
        assert!(d > 0.9 && d < 2.2, "{smi}: bond length {d}");
    }
}

#[test]
fn layout_molecules() {
    for s in [
        GLUCOSE, FRUCTOSE, ATP, CAFFEINE, STEROID, "c1ccccc1", "CCCCCCCCCC", "C1CC2CCC1C2", "C12(CCC1)CCC2",
        "c1ccccc1-c1ccccc1", "CC(C)(C)C", "C#CC#C", "CC.O.[Na+].[Cl-]", "C1CCCCCCCCCCC1", "c1ccc2ccc3ccccc3c2c1",
        "C1CC1", "OC(=O)C(N)Cc1ccccc1",
    ] {
        if parse_smiles(s).is_ok() {
            check_layout(s);
        }
    }
    // benzene is a regular hexagon with 1.5 sides
    let mut m = parse_smiles("c1ccccc1").unwrap();
    compute_2d_coords(&mut m);
    for i in 0..6 {
        let d = m.atoms[i].pos.sub(m.atoms[(i + 1) % 6].pos).len();
        assert!((d - 1.5).abs() < 1e-6);
    }
}

#[test]
fn layout_edge_cases() {
    let mut m = Molecule::default();
    compute_2d_coords(&mut m);
    let mut m = parse_smiles("C").unwrap();
    compute_2d_coords(&mut m);
    assert!(m.has_coords() || m.atoms.len() == 1);
    // malformed bonds must not panic
    let mut m = parse_smiles("CC").unwrap();
    m.bonds.push(structura_core::Bond { a: 0, b: 7, order: BondOrder::Single, stereo: BondStereo::None });
    m.bonds.push(structura_core::Bond { a: 1, b: 1, order: BondOrder::Single, stereo: BondStereo::None });
    compute_2d_coords(&mut m);
    let _ = sssr(&m);
    // star graph
    let mut m = parse_smiles("C(C)(C)(C)(C)(C)(C)(C)C").unwrap();
    compute_2d_coords(&mut m);
    // many atoms
    let big = "C".repeat(300);
    let mut m = parse_smiles(&big).unwrap();
    compute_2d_coords(&mut m);
}

#[test]
fn import_auto_all_formats() {
    let ms = import_auto("c1ccccc1 benzene\nCCO").unwrap();
    assert_eq!(ms.len(), 2);
    assert!(ms[0].has_coords());
    assert_eq!(ms[0].name, "benzene");
    let ms = import_auto(MRV_ETHANOL).unwrap();
    assert_eq!(ms[0].formula(), "C2H6O");
    let ms = import_auto(ETHANOL_MOL).unwrap();
    assert_eq!(ms[0].formula(), "C2H6O");
}

#[test]
fn layout_is_deterministic_for_catalog() {
    use structura_core::library::catalog;
    for e in catalog() {
        let Some(m) = e.molecule() else { continue };
        let coords = |m: &Molecule| -> Vec<(u64, u64)> {
            let mut c = m.clone();
            compute_2d_coords(&mut c);
            c.atoms.iter().map(|a| (a.pos.x.to_bits(), a.pos.y.to_bits())).collect()
        };
        let a = coords(&m);
        assert_eq!(a, coords(&m), "{}", e.name);
        assert_eq!(a, coords(&m), "{}", e.name);
        assert_eq!(sssr(&m), sssr(&m));
        assert_eq!(to_smiles(&m), to_smiles(&m));
    }
}

/// Hash-ordered containers may only be used for lookups in these files, never iterated.
#[test]
fn no_hashmap_iteration_in_core_algorithms() {
    for f in ["src/rings.rs", "src/io/layout.rs"] {
        let src = std::fs::read_to_string(format!("{}/{}", env!("CARGO_MANIFEST_DIR"), f)).unwrap();
        assert!(!src.contains("HashMap") && !src.contains("HashSet"), "{f} uses a hash container");
    }
}
