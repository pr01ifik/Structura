//! Built-in brick library: sugars, phosphates, nucleobases, amino acids, lipids and
//! functional groups (see docs/ARCHITECTURE.md, "Lego bricks"), plus named molecules.
//!
//! Port atom indices refer to the 0-based order of heavy atoms in each brick's SMILES
//! (hydrogens implicit). The comment above each brick lists those indices.

use crate::brick::{Brick, Port, PortKind};
use crate::io::layout::compute_2d_coords;
use crate::io::smiles::parse_smiles;

/// Build one brick from SMILES and its ports. Returns `None` (never panics) if the
/// SMILES does not parse or a port index is out of range.
/// Each port is `(name, kind, attach atom, leaving atoms)`.
fn brick(
    id: &str,
    name: &str,
    category: &str,
    smiles: &str,
    color: [u8; 3],
    ports: &[(&str, PortKind, usize, &[usize])],
) -> Option<Brick> {
    let mut molecule = parse_smiles(smiles).ok()?;
    let n = molecule.atoms.len();
    if ports
        .iter()
        .any(|(_, _, attach, leaving)| *attach >= n || leaving.iter().any(|l| *l >= n))
    {
        return None;
    }
    compute_2d_coords(&mut molecule);
    molecule.name = name.to_string();
    Some(Brick {
        id: id.to_string(),
        name: name.to_string(),
        category: category.to_string(),
        smiles: smiles.to_string(),
        molecule,
        ports: ports
            .iter()
            .map(|(pname, kind, attach, leaving)| Port {
                name: pname.to_string(),
                kind: *kind,
                attach: *attach,
                leaving: leaving.to_vec(),
            })
            .collect(),
        color,
    })
}

/// All built-in bricks. Bricks whose SMILES fails to parse are skipped.
pub fn builtin_bricks() -> Vec<Brick> {
    let all = vec![
        // 0:O 1:C 2:C 3:O 4:C 5:O 6:C 7:O 8:C 9:O 10:C 11:O
        brick("glucose", "D-Glucose (pyranose)", "Sucres", "OCC1OC(O)C(O)C(O)C1O", [245, 190, 60], &[("C1", PortKind::Electrophile, 4, &[5]), ("O2", PortKind::Nucleophile, 7, &[]), ("O3", PortKind::Nucleophile, 9, &[]), ("O4", PortKind::Nucleophile, 11, &[]), ("O6", PortKind::Nucleophile, 0, &[])]),
        // 0:O 1:C 2:C 3:O 4:O 5:C 6:C 7:O 8:C 9:O 10:C 11:O
        brick("fructose", "D-Fructose (furanose)", "Sucres", "OCC1(O)OC(CO)C(O)C1O", [245, 190, 60], &[("C2", PortKind::Electrophile, 2, &[3]), ("O2", PortKind::Nucleophile, 3, &[]), ("O1", PortKind::Nucleophile, 0, &[]), ("O3", PortKind::Nucleophile, 11, &[]), ("O4", PortKind::Nucleophile, 9, &[]), ("O6", PortKind::Nucleophile, 7, &[])]),
        // 0:O 1:C 2:C 3:O 4:C 5:O 6:C 7:O 8:C 9:O 10:C 11:O
        brick("galactose", "D-Galactose (pyranose)", "Sucres", "OCC1OC(O)C(O)C(O)C1O", [245, 190, 60], &[("C1", PortKind::Electrophile, 4, &[5]), ("O2", PortKind::Nucleophile, 7, &[]), ("O3", PortKind::Nucleophile, 9, &[]), ("O4", PortKind::Nucleophile, 11, &[]), ("O6", PortKind::Nucleophile, 0, &[])]),
        // 0:O 1:C 2:C 3:O 4:C 5:O 6:C 7:O 8:C 9:O
        brick("ribose", "D-Ribose (furanose)", "Sucres", "OCC1OC(O)C(O)C1O", [245, 190, 60], &[("C1", PortKind::Electrophile, 4, &[5]), ("O2", PortKind::Nucleophile, 7, &[]), ("O3", PortKind::Nucleophile, 9, &[]), ("O5", PortKind::Nucleophile, 0, &[])]),
        // 0:O 1:C 2:C 3:O 4:C 5:O 6:C 7:C 8:O
        brick("deoxyribose", "2-Désoxy-D-ribose (furanose)", "Sucres", "OCC1OC(O)CC1O", [245, 190, 60], &[("C1", PortKind::Electrophile, 4, &[5]), ("O3", PortKind::Nucleophile, 8, &[]), ("O5", PortKind::Nucleophile, 0, &[])]),
        // 0:O 1:P 2:O 3:O 4:O
        brick("phosphate", "Phosphate (Pi)", "Phosphates", "OP(=O)(O)O", [235, 95, 60], &[("P", PortKind::Electrophile, 1, &[0]), ("O3", PortKind::Nucleophile, 3, &[]), ("O4", PortKind::Nucleophile, 4, &[])]),
        // 0:O 1:P 2:O 3:O 4:O 5:P 6:O 7:O 8:O
        brick("pyrophosphate", "Pyrophosphate", "Phosphates", "OP(=O)(O)OP(=O)(O)O", [235, 95, 60], &[("P1", PortKind::Electrophile, 1, &[0]), ("P2", PortKind::Electrophile, 5, &[8]), ("O3", PortKind::Nucleophile, 3, &[]), ("O7", PortKind::Nucleophile, 7, &[])]),
        // 0:N 1:C 2:N 3:C 4:N 5:C 6:N 7:C 8:N 9:C
        brick("adenine", "Adénine (N9)", "Bases azotées", "Nc1ncnc2[nH]cnc12", [110, 120, 235], &[("N9", PortKind::Nucleophile, 6, &[])]),
        // 0:N 1:C 2:N 3:C 4:N 5:C 6:N 7:C 8:C 9:O 10:N
        brick("guanine", "Guanine (N9)", "Bases azotées", "Nc1nc2[nH]cnc2c(=O)[nH]1", [110, 120, 235], &[("N9", PortKind::Nucleophile, 4, &[])]),
        // 0:N 1:C 2:C 3:C 4:N 5:C 6:O 7:N
        brick("cytosine", "Cytosine (N1)", "Bases azotées", "Nc1cc[nH]c(=O)n1", [110, 120, 235], &[("N1", PortKind::Nucleophile, 4, &[])]),
        // 0:C 1:C 2:C 3:N 4:C 5:O 6:N 7:C 8:O
        brick("thymine", "Thymine (N1)", "Bases azotées", "Cc1c[nH]c(=O)[nH]c1=O", [110, 120, 235], &[("N1", PortKind::Nucleophile, 3, &[])]),
        // 0:O 1:C 2:C 3:C 4:N 5:C 6:O 7:N
        brick("uracil", "Uracile (N1)", "Bases azotées", "O=c1cc[nH]c(=O)[nH]1", [110, 120, 235], &[("N1", PortKind::Nucleophile, 4, &[])]),
        // 0:N 1:C 2:C 3:O 4:O
        brick("aa-glycine", "Glycine", "Acides aminés", "NCC(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 2, &[4])]),
        // 0:N 1:C 2:C 3:C 4:O 5:O
        brick("aa-alanine", "L-Alanine", "Acides aminés", "NC(C)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 3, &[5])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:O 7:O
        brick("aa-valine", "L-Valine", "Acides aminés", "NC(C(C)C)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 5, &[7])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:C 7:O 8:O
        brick("aa-leucine", "L-Leucine", "Acides aminés", "NC(CC(C)C)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 6, &[8])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:C 7:O 8:O
        brick("aa-isoleucine", "L-Isoleucine", "Acides aminés", "NC(C(C)CC)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 6, &[8])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:O 7:O
        brick("aa-proline", "L-Proline", "Acides aminés", "N1CCCC1C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 5, &[7])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:C 7:C 8:C 9:C 10:O 11:O
        brick("aa-phenylalanine", "L-Phénylalanine", "Acides aminés", "NC(Cc1ccccc1)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 9, &[11])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:C 7:O 8:C 9:C 10:C 11:O 12:O
        brick("aa-tyrosine", "L-Tyrosine", "Acides aminés", "NC(Cc1ccc(O)cc1)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 10, &[12])]),
        // 0:N 1:C 2:C 3:C 4:C 5:N 6:C 7:C 8:C 9:C 10:C 11:C 12:C 13:O 14:O
        brick("aa-tryptophan", "L-Tryptophane", "Acides aminés", "NC(Cc1c[nH]c2ccccc12)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 12, &[14])]),
        // 0:N 1:C 2:C 3:O 4:C 5:O 6:O
        brick("aa-serine", "L-Sérine", "Acides aminés", "NC(CO)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 4, &[6])]),
        // 0:N 1:C 2:C 3:C 4:O 5:C 6:O 7:O
        brick("aa-threonine", "L-Thréonine", "Acides aminés", "NC(C(C)O)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 5, &[7])]),
        // 0:N 1:C 2:C 3:S 4:C 5:O 6:O
        brick("aa-cysteine", "L-Cystéine", "Acides aminés", "NC(CS)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 4, &[6])]),
        // 0:N 1:C 2:C 3:C 4:S 5:C 6:C 7:O 8:O
        brick("aa-methionine", "L-Méthionine", "Acides aminés", "NC(CCSC)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 6, &[8])]),
        // 0:N 1:C 2:C 3:C 4:N 5:O 6:C 7:O 8:O
        brick("aa-asparagine", "L-Asparagine", "Acides aminés", "NC(CC(N)=O)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 6, &[8])]),
        // 0:N 1:C 2:C 3:C 4:C 5:N 6:O 7:C 8:O 9:O
        brick("aa-glutamine", "L-Glutamine", "Acides aminés", "NC(CCC(N)=O)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 7, &[9])]),
        // 0:N 1:C 2:C 3:C 4:O 5:O 6:C 7:O 8:O
        brick("aa-aspartate", "L-Acide aspartique", "Acides aminés", "NC(CC(=O)O)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 6, &[8])]),
        // 0:N 1:C 2:C 3:C 4:C 5:O 6:O 7:C 8:O 9:O
        brick("aa-glutamate", "L-Acide glutamique", "Acides aminés", "NC(CCC(=O)O)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 7, &[9])]),
        // 0:N 1:C 2:C 3:C 4:C 5:C 6:N 7:C 8:O 9:O
        brick("aa-lysine", "L-Lysine", "Acides aminés", "NC(CCCCN)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 7, &[9])]),
        // 0:N 1:C 2:C 3:C 4:C 5:N 6:C 7:N 8:N 9:C 10:O 11:O
        brick("aa-arginine", "L-Arginine", "Acides aminés", "NC(CCCNC(=N)N)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 9, &[11])]),
        // 0:N 1:C 2:C 3:C 4:C 5:N 6:C 7:N 8:C 9:O 10:O
        brick("aa-histidine", "L-Histidine", "Acides aminés", "NC(Cc1c[nH]cn1)C(=O)O", [110, 200, 120], &[("N-term", PortKind::Nucleophile, 0, &[]), ("C-term", PortKind::Electrophile, 8, &[10])]),
        // 0:O 1:C 2:C 3:O 4:C 5:O
        brick("glycerol", "Glycérol", "Lipides", "OCC(O)CO", [225, 205, 160], &[("O1", PortKind::Nucleophile, 0, &[]), ("O2", PortKind::Nucleophile, 3, &[]), ("O3", PortKind::Nucleophile, 5, &[])]),
        // 0:C 1:C 2:C 3:C 4:C 5:C 6:C 7:C 8:C 9:C 10:C 11:C 12:C 13:C 14:C 15:C 16:O 17:O
        brick("palmitic", "Acide palmitique (C16)", "Lipides", "CCCCCCCCCCCCCCCC(=O)O", [225, 205, 160], &[("C1", PortKind::Electrophile, 15, &[17])]),
        // 0:C
        brick("methyl", "Méthyle", "Groupes fonctionnels", "C", [160, 160, 160], &[("C", PortKind::Generic, 0, &[])]),
        // 0:O
        brick("hydroxyl", "Hydroxyle", "Groupes fonctionnels", "O", [160, 160, 160], &[("O", PortKind::Nucleophile, 0, &[])]),
        // 0:N
        brick("amine", "Amine", "Groupes fonctionnels", "N", [160, 160, 160], &[("N", PortKind::Nucleophile, 0, &[])]),
        // 0:C 1:O 2:O
        brick("carboxyl", "Carboxyle", "Groupes fonctionnels", "C(=O)O", [160, 160, 160], &[("C", PortKind::Electrophile, 0, &[2])]),
        // 0:C 1:O
        brick("carbonyl", "Carbonyle", "Groupes fonctionnels", "C=O", [160, 160, 160], &[("C", PortKind::Generic, 0, &[])]),
        // 0:S
        brick("thiol", "Thiol", "Groupes fonctionnels", "S", [160, 160, 160], &[("S", PortKind::Nucleophile, 0, &[])]),
        // 0:C 1:C
        brick("ethyl", "Éthyle", "Groupes fonctionnels", "CC", [160, 160, 160], &[("C1", PortKind::Generic, 0, &[])]),
        // 0:C 1:C 2:C 3:C 4:C 5:C
        brick("phenyl", "Phényle", "Groupes fonctionnels", "c1ccccc1", [160, 160, 160], &[("C1", PortKind::Generic, 0, &[])]),
    ];
    all.into_iter().flatten().collect()
}

/// Look up a built-in brick by its id (e.g. "glucose", "aa-glycine").
/// Find a brick by id (case-insensitive). Amino acids also answer to their bare
/// name ("glycine" finds "aa-glycine"), and any brick to its display name.
pub fn find_brick(id: &str) -> Option<Brick> {
    let key = id.trim().to_lowercase();
    let bricks = builtin_bricks();
    let aa = format!("aa-{key}");
    bricks
        .iter()
        .find(|b| b.id.to_lowercase() == key)
        .or_else(|| bricks.iter().find(|b| b.id.to_lowercase() == aa))
        .or_else(|| bricks.iter().find(|b| b.name.to_lowercase() == key))
        .cloned()
}

/// Named molecules (name, SMILES) used by examples, e.g. glycolysis intermediates.
pub fn named_molecules() -> Vec<(&'static str, &'static str)> {
    vec![
        ("Water", "O"),
        ("D-Glucose", "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"),
        ("alpha-D-Glucose", "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O"),
        ("D-Fructose", "OCC1(O)OC(CO)C(O)C1O"),
        ("D-Galactose", "OCC1OC(O)C(O)C(O)C1O"),
        ("D-Mannose", "OCC1OC(O)C(O)C(O)C1O"),
        ("D-Ribose", "OCC1OC(O)C(O)C1O"),
        ("Deoxyribose", "OCC1OC(O)CC1O"),
        ("Glucose-6-phosphate", "OP(=O)(O)OCC1OC(O)C(O)C(O)C1O"),
        ("Glucose-1-phosphate", "OCC1OC(OP(=O)(O)O)C(O)C(O)C1O"),
        ("Fructose-6-phosphate", "OCC1(O)OC(COP(=O)(O)O)C(O)C1O"),
        ("Fructose-1,6-bisphosphate", "OP(=O)(O)OCC1(O)OC(COP(=O)(O)O)C(O)C1O"),
        ("DHAP", "OCC(=O)COP(=O)(O)O"),
        ("Glyceraldehyde-3-phosphate", "O=CC(O)COP(=O)(O)O"),
        ("1,3-Bisphosphoglycerate", "O=C(OP(=O)(O)O)C(O)COP(=O)(O)O"),
        ("3-Phosphoglycerate", "O=C(O)C(O)COP(=O)(O)O"),
        ("2-Phosphoglycerate", "O=C(O)C(OP(=O)(O)O)CO"),
        ("PEP", "C=C(OP(=O)(O)O)C(=O)O"),
        ("Pyruvate", "CC(=O)C(=O)O"),
        ("Lactate", "CC(O)C(=O)O"),
        ("Ethanol", "CCO"),
        ("Acetaldehyde", "CC=O"),
        ("ATP", "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O"),
        ("ADP", "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)O)C(O)C1O"),
        ("AMP", "Nc1ncnc2c1ncn2C1OC(COP(=O)(O)O)C(O)C1O"),
        ("Phosphate", "OP(=O)(O)O"),
        ("Pyrophosphate", "OP(=O)(O)OP(=O)(O)O"),
        ("NAD+", "NC(=O)c1ccc[n+](c1)C1OC(COP(=O)([O-])OP(=O)(O)OCC2OC(n3cnc4c(N)ncnc34)C(O)C2O)C(O)C1O"),
        ("NADH", "NC(=O)C1=CN(C=CC1)C1OC(COP(=O)(O)OP(=O)(O)OCC2OC(n3cnc4c(N)ncnc34)C(O)C2O)C(O)C1O"),
        ("Adenine", "Nc1ncnc2[nH]cnc12"),
        ("Guanine", "Nc1nc2[nH]cnc2c(=O)[nH]1"),
        ("Cytosine", "Nc1cc[nH]c(=O)n1"),
        ("Thymine", "Cc1c[nH]c(=O)[nH]c1=O"),
        ("Uracil", "O=c1cc[nH]c(=O)[nH]1"),
        ("Glycine", "NCC(=O)O"),
        ("L-Alanine", "C[C@H](N)C(=O)O"),
        ("L-Valine", "CC(C)[C@H](N)C(=O)O"),
        ("L-Leucine", "CC(C)C[C@H](N)C(=O)O"),
        ("L-Isoleucine", "CC[C@H](C)[C@H](N)C(=O)O"),
        ("L-Proline", "OC(=O)[C@@H]1CCCN1"),
        ("L-Phenylalanine", "N[C@@H](Cc1ccccc1)C(=O)O"),
        ("L-Tyrosine", "N[C@@H](Cc1ccc(O)cc1)C(=O)O"),
        ("L-Tryptophan", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O"),
        ("L-Serine", "N[C@@H](CO)C(=O)O"),
        ("L-Threonine", "C[C@@H](O)[C@H](N)C(=O)O"),
        ("L-Cysteine", "N[C@@H](CS)C(=O)O"),
        ("L-Methionine", "CSCC[C@H](N)C(=O)O"),
        ("L-Asparagine", "NC(=O)C[C@H](N)C(=O)O"),
        ("L-Glutamine", "NC(=O)CC[C@H](N)C(=O)O"),
        ("L-Aspartic acid", "N[C@@H](CC(=O)O)C(=O)O"),
        ("L-Glutamic acid", "N[C@@H](CCC(=O)O)C(=O)O"),
        ("L-Lysine", "NCCCC[C@H](N)C(=O)O"),
        ("L-Arginine", "N[C@@H](CCCNC(=N)N)C(=O)O"),
        ("L-Histidine", "N[C@@H](Cc1c[nH]cn1)C(=O)O"),
        ("Urea", "NC(N)=O"),
        ("Citric acid", "OC(=O)CC(O)(CC(=O)O)C(=O)O"),
        ("Oxaloacetic acid", "OC(=O)CC(=O)C(=O)O"),
        ("Acetic acid", "CC(=O)O"),
        ("CO2", "O=C=O"),
        ("O2", "O=O"),
        ("Ammonia", "N"),
        ("Methane", "C"),
        ("Benzene", "c1ccccc1"),
        ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("Cholesterol", "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C"),
        ("Sucrose", "OCC1OC(OC2(CO)OC(CO)C(O)C2O)C(O)C(O)C1O"),
        ("Lactose", "OCC1OC(O)C(O)C(OC2OC(CO)C(O)C(O)C2O)C1O"),
        ("Maltose", "OCC1OC(O)C(O)C(OC2OC(CO)C(O)C(O)C2O)C1O"),
        ("Palmitic acid", "CCCCCCCCCCCCCCCC(=O)O"),
        ("Glycerol", "OCC(O)CO"),
    ]
}

/// SMILES of a named molecule (case-insensitive name lookup).
pub fn named_smiles(name: &str) -> Option<&'static str> {
    named_molecules()
        .into_iter()
        .find(|(n, _)| n.eq_ignore_ascii_case(name))
        .map(|(_, smiles)| smiles)
        .or_else(|| catalog().iter().find(|e| e.name.eq_ignore_ascii_case(name)).map(|e| e.smiles))
}

// ---------------------------------------------------------------------------
// Large molecule catalog (~600 entries), structures from PubChem.
// Data file: crates/structura-core/data/catalog.tsv
// columns: category \t name \t CID \t formula \t SMILES
// ---------------------------------------------------------------------------

/// One molecule of the built-in catalog.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CatalogEntry {
    /// Category key (see [`catalog_categories`]).
    pub category: &'static str,
    pub name: &'static str,
    /// PubChem compound id (https://pubchem.ncbi.nlm.nih.gov/compound/{cid}).
    pub cid: u32,
    /// Molecular formula as given by PubChem.
    pub formula: &'static str,
    pub smiles: &'static str,
}

impl CatalogEntry {
    pub fn pubchem_url(&self) -> String {
        format!("https://pubchem.ncbi.nlm.nih.gov/compound/{}", self.cid)
    }
    /// Parse the SMILES and compute 2D coordinates.
    pub fn molecule(&self) -> Option<crate::Molecule> {
        let mut m = crate::io::smiles::parse_smiles(self.smiles).ok()?;
        m.name = self.name.to_string();
        crate::io::layout::compute_2d_coords(&mut m);
        Some(m)
    }
}

const CATALOG_TSV: &str = include_str!("../data/catalog.tsv");

/// The built-in catalog, parsed once.
pub fn catalog() -> &'static [CatalogEntry] {
    static CAT: std::sync::OnceLock<Vec<CatalogEntry>> = std::sync::OnceLock::new();
    CAT.get_or_init(|| {
        CATALOG_TSV
            .lines()
            .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
            .filter_map(|l| {
                let mut f = l.split('\t');
                Some(CatalogEntry {
                    category: f.next()?,
                    name: f.next()?,
                    cid: f.next()?.parse().ok()?,
                    formula: f.next()?,
                    smiles: f.next()?,
                })
            })
            .collect()
    })
}

/// Category keys in display order.
pub fn catalog_categories() -> &'static [&'static str] {
    &[
        "sugars",
        "metabolism",
        "amino_acids",
        "nucleotides",
        "vitamins",
        "neurotransmitters_hormones",
        "lipids",
        "drugs",
        "natural_products",
        "solvents_reagents",
        "inorganic",
    ]
}

/// Display name of a category.
pub fn category_label(key: &str, lang: crate::Lang) -> &'static str {
    use crate::Lang::*;
    match (key, lang) {
        ("sugars", En) => "Sugars",
        ("sugars", Fr) => "Sucres",
        ("sugars", Es) => "Azúcares",
        ("metabolism", En) => "Metabolism",
        ("metabolism", Fr) => "Métabolisme",
        ("metabolism", Es) => "Metabolismo",
        ("amino_acids", En) => "Amino acids",
        ("amino_acids", Fr) => "Acides aminés",
        ("amino_acids", Es) => "Aminoácidos",
        ("nucleotides", En) => "Nucleotides & cofactors",
        ("nucleotides", Fr) => "Nucléotides & cofacteurs",
        ("nucleotides", Es) => "Nucleótidos y cofactores",
        ("vitamins", En) => "Vitamins",
        ("vitamins", Fr) => "Vitamines",
        ("vitamins", Es) => "Vitaminas",
        ("neurotransmitters_hormones", En) => "Neurotransmitters & hormones",
        ("neurotransmitters_hormones", Fr) => "Neurotransmetteurs & hormones",
        ("neurotransmitters_hormones", Es) => "Neurotransmisores y hormonas",
        ("lipids", En) => "Lipids & steroids",
        ("lipids", Fr) => "Lipides & stéroïdes",
        ("lipids", Es) => "Lípidos y esteroides",
        ("drugs", En) => "Drugs",
        ("drugs", Fr) => "Médicaments",
        ("drugs", Es) => "Fármacos",
        ("natural_products", En) => "Natural products & aromas",
        ("natural_products", Fr) => "Produits naturels & arômes",
        ("natural_products", Es) => "Productos naturales y aromas",
        ("solvents_reagents", En) => "Solvents & reagents",
        ("solvents_reagents", Fr) => "Solvants & réactifs",
        ("solvents_reagents", Es) => "Disolventes y reactivos",
        ("inorganic", En) => "Inorganic & small molecules",
        ("inorganic", Fr) => "Inorganique & petites molécules",
        ("inorganic", Es) => "Inorgánicos y moléculas pequeñas",
        _ => "Other",
    }
}

/// Case-insensitive search over catalog names, formulas and CIDs.
pub fn search_catalog(query: &str) -> Vec<&'static CatalogEntry> {
    let q = query.trim().to_lowercase();
    if q.is_empty() {
        return catalog().iter().collect();
    }
    let mut v: Vec<(u8, &'static CatalogEntry)> = catalog()
        .iter()
        .filter_map(|e| {
            let n = e.name.to_lowercase();
            let rank = if n == q {
                0
            } else if n.starts_with(&q) {
                1
            } else if n.contains(&q) {
                2
            } else if e.formula.eq_ignore_ascii_case(&q) || e.cid.to_string() == q {
                3
            } else {
                return None;
            };
            Some((rank, e))
        })
        .collect();
    v.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.name.len().cmp(&b.1.name.len())));
    v.into_iter().map(|(_, e)| e).collect()
}
