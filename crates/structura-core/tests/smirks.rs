use structura_core::io::smiles::parse_smiles;
use structura_core::smarts::{find_matches, MatchOptions, Smarts};
use structura_core::smirks::{is_balanced, Smirks};
use structura_core::Molecule;

fn mol(s: &str) -> Molecule {
    parse_smiles(s).unwrap()
}
fn count(sma: &str, smi: &str) -> usize {
    Smarts::parse(sma).unwrap().matches(&mol(smi)).len()
}
const GLC: &str = "OCC1OC(O)C(O)C(O)C1O";
const ATP: &str = "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O";

fn formulas(o: &[Molecule]) -> Vec<String> {
    let mut v: Vec<String> = o.iter().map(|m| m.formula()).collect();
    v.sort();
    v
}

#[test]
fn smarts_carboxylic_acid() {
    assert_eq!(count("[CX3](=O)[OX2H1]", "CC(=O)O"), 1);
    assert_eq!(count("[CX3](=O)[OX2H1]", "CC(=O)OCC"), 0);
}

#[test]
fn smarts_alcohols() {
    assert_eq!(count("[CH2][OH]", "CCO"), 1);
    assert_eq!(count("[CH2][OH]", GLC), 1);
    // 5 hydroxyls in glucopyranose (C6-OH, anomeric OH, 2-, 3-, 4-OH); the ring O is not OH.
    assert_eq!(count("[OX2H][CX4]", GLC), 5);
    // exactly one of them is a hemiacetal OH (carbon also bonded to the ring O)
    assert_eq!(count("[OX2H][CX4][OX2;R]", GLC), 1);
}

#[test]
fn smarts_aromatic_and_rings() {
    assert_eq!(count("c1ccccc1", "Cc1ccccc1"), 1);
    assert_eq!(count("c1ccccc1", "C1CCCCC1"), 0);
    assert_eq!(count("c1ccccc1", "C1=CC=CC=C1"), 1);
    assert_eq!(count("[#7;R]", "c1ccncc1"), 1);
    assert_eq!(count("[#7;R]", "CCN"), 0);
    assert_eq!(count("C@C", "C1CCCCC1"), 6);
    assert_eq!(count("C@C", "CCC"), 0);
    assert_eq!(count("[r6]", "C1CCCCC1C"), 6);
    assert_eq!(count("[R2]", "C1CCC2CCCCC2C1"), 2);
}

#[test]
fn smarts_logic_recursive_charge() {
    // carbonyl carbons via recursive SMARTS
    assert_eq!(count("[$(C=O)]", "CC(=O)C"), 1);
    assert_eq!(count("[$(C=O)]", "CCO"), 0);
    assert_eq!(count("[$([OH]C=O)]", "CC(=O)O"), 1);
    assert_eq!(count("[N,O;!H0]", "CC(N)O"), 2);
    assert_eq!(count("[O-]", "CC(=O)[O-]"), 1);
    assert_eq!(count("[O-]", "CC(=O)O"), 0);
    assert_eq!(count("[NH4+]", "[NH4+]"), 1);
    assert_eq!(count("[N+]", "C[NH3+]"), 1);
    assert_eq!(count("[#6]~[#8]", "CC(=O)O"), 2);
    assert_eq!(count("C=,#C", "C#CC=C"), 2);
    assert_eq!(count("[C;D3]", "CC(=O)O"), 1);
}

#[test]
fn smarts_unique_and_max() {
    let q = Smarts::parse("[CH3][CH2]").unwrap();
    let m = mol("CCC");
    assert_eq!(find_matches(&q, &m, MatchOptions { unique: false, max_matches: 0 }).len(), 2);
    let q = Smarts::parse("C~C").unwrap();
    let m = mol("CCC");
    assert_eq!(find_matches(&q, &m, MatchOptions { unique: false, max_matches: 0 }).len(), 4);
    assert_eq!(q.matches(&m).len(), 2);
    assert_eq!(find_matches(&q, &m, MatchOptions { unique: false, max_matches: 3 }).len(), 3);
    assert!(q.has_match(&m));
    assert_eq!(Smarts::parse("[C:1][O:2]").unwrap().atom_map_numbers(), vec![1, 2]);
    assert!(Smarts::parse("[C").is_err());
    assert!(Smarts::parse("C(C").is_err());
    assert!(Smarts::parse("C1CC").is_err());
}

#[test]
fn smarts_components_and_groups() {
    assert_eq!(count("C.O", "CO"), 1.max(count("C.O", "CO")));
    assert!(Smarts::parse("(C.O)").unwrap().has_match(&mol("CO")));
    assert!(!Smarts::parse("(C.O)").unwrap().has_match(&mol("C.O")));
    assert!(Smarts::parse("C.O").unwrap().has_match(&mol("C.O")));
}

#[test]
fn esterification() {
    let r = Smirks::parse("[C:1](=[O:2])[OH:3].[OH:4][C:5]>>[C:1](=[O:2])[O:4][C:5].[OH2:3]").unwrap();
    assert_eq!(r.reactant_count(), 2);
    let (acid, eth) = (mol("CC(=O)O"), mol("CCO"));
    let out = r.apply(&[&acid, &eth]);
    assert_eq!(out.len(), 1);
    assert_eq!(formulas(&out[0]), vec!["C4H8O2", "H2O"]);
    assert!(is_balanced(&[&acid, &eth], &out[0]));
    let ester = out[0].iter().find(|m| m.formula() == "C4H8O2").unwrap();
    assert!(Smarts::parse("CC(=O)OCC").unwrap().has_match(ester));
    assert!(ester.has_coords());
}

#[test]
fn amide_formation() {
    let r = Smirks::parse("[C:1](=[O:2])[OH].[NH2:3]>>[C:1](=[O:2])[NH:3]").unwrap();
    let (gly, ala) = (mol("NCC(=O)O"), mol("CC(N)C(=O)O"));
    let out = r.apply(&[&gly, &ala]);
    assert_eq!(out.len(), 2, "Gly-Ala and Ala-Gly");
    for o in &out {
        assert_eq!(formulas(o), vec!["C5H10N2O3"]);
        assert!(Smarts::parse("C(=O)NC").unwrap().has_match(&o[0]));
    }
}

#[test]
fn ester_hydrolysis() {
    let r = Smirks::parse("[C:1](=[O:2])[O:3][C:4].[OH2:5]>>[C:1](=[O:2])[O:5].[OH:3][C:4]").unwrap();
    let (est, w) = (mol("CC(=O)OCC"), mol("O"));
    let out = r.apply(&[&est, &w]);
    assert_eq!(out.len(), 1);
    assert_eq!(formulas(&out[0]), vec!["C2H4O2", "C2H6O"]);
    assert!(is_balanced(&[&est, &w], &out[0]));
}

#[test]
fn kinase_single_reactant() {
    let r = Smirks::parse("[CH2:1][OH:2]>>[CH2:1][O:2]P(=O)(O)O").unwrap();
    let glc = mol(GLC);
    let out = r.apply(&[&glc]);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].len(), 1);
    assert_eq!(out[0][0].formula(), "C6H13O9P");
}

#[test]
fn kinase_atp_two_reactants() {
    let r = Smirks::parse(
        "[CH2:1][OH:2].[P:4](=[O:5])([OH:6])([OH:3])[O:7][P:8]>>[CH2:1][O:2][P:4](=[O:5])([OH:6])[OH:3].[OH:7][P:8]",
    )
    .unwrap();
    let (glc, atp) = (mol(GLC), mol(ATP));
    assert_eq!(atp.formula(), "C10H16N5O13P3");
    let out = r.apply(&[&glc, &atp]);
    assert_eq!(out.len(), 1, "gamma phosphate only, symmetric matches deduped");
    assert_eq!(formulas(&out[0]), vec!["C10H15N5O10P2", "C6H13O9P"]);
    assert!(is_balanced(&[&glc, &atp], &out[0]));
    // other argument order works as well
    assert_eq!(r.apply(&[&atp, &glc]).len(), 1);
    // ADP keeps its adenine
    let adp = out[0].iter().find(|m| m.formula() == "C10H15N5O10P2").unwrap();
    assert!(Smarts::parse("c1ncnc2c1ncn2").unwrap().has_match(adp));
}

#[test]
fn keto_enol_and_dedupe() {
    let r = Smirks::parse("[CX4;!H0:1][C:2]=[O:3]>>[C:1]=[C:2][OH:3]").unwrap();
    let acetone = mol("CC(C)=O");
    let q = Smarts::parse("[CX4;!H0][C]=[O]").unwrap();
    assert_eq!(find_matches(&q, &acetone, MatchOptions { unique: false, max_matches: 0 }).len(), 2);
    let out = r.apply(&[&acetone]);
    assert_eq!(out.len(), 1, "two equivalent methyls give one outcome");
    assert_eq!(out[0][0].formula(), "C3H6O");
    assert!(is_balanced(&[&acetone], &out[0]));
    assert!(Smarts::parse("C=C[OH]").unwrap().has_match(&out[0][0]));
    // 2-butanone: two different enols
    assert_eq!(r.apply(&[&mol("CCC(C)=O")]).len(), 2);
}

#[test]
fn deletion_of_unmapped_atoms() {
    let r = Smirks::parse("[CH2:1][OH]>>[C:1]").unwrap();
    let out = r.apply(&[&mol("CCO")]);
    assert_eq!(out.len(), 1);
    assert_eq!(out[0][0].formula(), "C2H6");
}

#[test]
fn agents_and_errors() {
    let r = Smirks::parse("[CH2:1][OH:2]>[Mg+2]>[CH2:1][O:2]P(=O)(O)O").unwrap();
    assert_eq!(r.apply(&[&mol("CCO")])[0][0].formula(), "C2H7O4P");
    assert!(Smirks::parse("CC").is_err());
    assert!(Smirks::parse("[C:1]>>[C:1][").is_err());
    assert!(Smirks::parse("[C:1][C:1]>>C").is_err());
    assert!(r.apply(&[]).is_empty());
}

#[test]
fn charge_change() {
    let r = Smirks::parse("[NH2:1]>>[NH3+:1]").unwrap();
    let out = r.apply(&[&mol("CN")]);
    assert_eq!(out[0][0].formula(), "CH6N+");
}

#[test]
fn perf_kinase() {
    let r = Smirks::parse(
        "[CH2:1][OH:2].[P:4](=[O:5])([OH:6])([OH:3])[O:7][P:8]>>[CH2:1][O:2][P:4](=[O:5])([OH:6])[OH:3].[OH:7][P:8]",
    )
    .unwrap();
    let (glc, atp) = (mol(GLC), mol(ATP));
    let t = std::time::Instant::now();
    let n = 50;
    for _ in 0..n {
        assert_eq!(r.apply(&[&glc, &atp]).len(), 1);
    }
    let per = t.elapsed().as_secs_f64() * 1000.0 / n as f64;
    eprintln!("kinase apply: {per:.3} ms");
    if !cfg!(debug_assertions) {
        assert!(per < 5.0, "too slow: {per} ms");
    }
}
