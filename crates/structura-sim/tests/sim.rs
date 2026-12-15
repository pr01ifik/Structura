use structura_core::{Atom, BondOrder, Molecule};
use structura_sim::groups::count_kind;
use structura_sim::*;

fn mol(smiles: &str, name: &str) -> Molecule {
    let mut m = structura_sim::smiles_lite::parse(smiles).expect("smiles");
    m.name = name.to_string();
    m
}
fn glucose() -> Molecule { mol("OCC1OC(O)C(O)C(O)C1O", "D-Glucose") }
fn atp() -> Molecule { mol("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O", "ATP") }
fn g6p() -> Molecule { mol("OC1OC(COP(=O)(O)O)C(O)C(O)C1O", "G6P") }
fn f6p() -> Molecule { mol("OCC1(O)OC(COP(=O)(O)O)C(O)C1O", "F6P") }

/// Acetic acid built atom by atom (no parser involved).
fn acetic_acid() -> Molecule {
    let mut m = Molecule::new("Acide acétique");
    let c1 = m.add_atom(Atom::new(6).at(0.0, 0.0));
    let c2 = m.add_atom(Atom::new(6).at(1.5, 0.0));
    let o1 = m.add_atom(Atom::new(8).at(2.2, 1.2));
    let o2 = m.add_atom(Atom::new(8).at(2.2, -1.2));
    m.add_bond(c1, c2, BondOrder::Single);
    m.add_bond(c2, o1, BondOrder::Double);
    m.add_bond(c2, o2, BondOrder::Single);
    m
}

fn env_with(enz: &[&str]) -> Environment {
    Environment { enzymes: enz.iter().map(|s| s.to_string()).collect(), ..Default::default() }
}

fn permuted(m: &Molecule, perm: &[usize]) -> Molecule {
    // perm[new] = old
    let mut inv = vec![0; perm.len()];
    for (new, &old) in perm.iter().enumerate() {
        inv[old] = new;
    }
    let mut out = Molecule::new(m.name.clone());
    for &old in perm {
        out.atoms.push(m.atoms[old].clone());
    }
    for b in m.bonds.iter().rev() {
        let mut nb = b.clone();
        nb.a = inv[b.a];
        nb.b = inv[b.b];
        out.bonds.push(nb);
    }
    out
}

#[test]
fn glucose_descriptors() {
    let d = Descriptors::compute(&glucose());
    assert_eq!(d.formula, "C6H12O6");
    assert!((d.molar_mass - 180.156).abs() < 0.05, "{}", d.molar_mass);
    assert_eq!(d.h_bond_donors, 5);
    assert_eq!(d.h_bond_acceptors, 6);
    assert_eq!(d.rings, 1);
    assert_eq!(d.aromatic_rings, 0);
    assert_eq!(d.heavy_atoms, 12);
    assert_eq!(d.rotatable_bonds, 1);
    assert!((d.tpsa - 110.38).abs() < 0.01, "tpsa {}", d.tpsa);
    assert!(d.logp < 0.0);
    assert_eq!(d.lipinski_violations, 0);
    assert_eq!(d.partial_charges.len(), 12);
    // oxygen negative, carbon bonded to O positive
    assert!(d.partial_charges[0] < -0.2);
}

#[test]
fn gasteiger_conserves_charge_and_orders_electronegativity() {
    let m = acetic_acid();
    let (heavy, lumped) = structura_sim::properties::gasteiger(&m);
    let total: f64 = lumped.iter().sum();
    assert!(total.abs() < 1e-9, "total {total}");
    assert!(heavy[2] < heavy[3] + 0.3 && heavy[2] < 0.0 && heavy[3] < 0.0);
    assert!(heavy[1] > 0.0);
    let d = Descriptors::compute(&m);
    assert!(d.dipole_debye > 0.5 && d.dipole_debye < 6.0, "mu {}", d.dipole_debye);
}

#[test]
fn acetic_acid_has_carboxyl_group() {
    let g = detect_groups(&acetic_acid());
    assert_eq!(count_kind(&g, GroupKind::CarboxylicAcid), 1);
    assert_eq!(count_kind(&g, GroupKind::Ketone), 0);
    assert_eq!(count_kind(&g, GroupKind::PrimaryAlcohol), 0);
    let d = Descriptors::compute(&acetic_acid());
    assert_eq!(d.formula, "C2H4O2");
    assert_eq!(d.h_bond_donors, 1);
}

#[test]
fn glucose_groups() {
    let g = detect_groups(&glucose());
    assert_eq!(count_kind(&g, GroupKind::PrimaryAlcohol), 1);
    assert_eq!(count_kind(&g, GroupKind::SecondaryAlcohol), 3);
    assert_eq!(count_kind(&g, GroupKind::Hemiacetal), 1);
    assert_eq!(count_kind(&g, GroupKind::Ether), 0);
    let gp = detect_groups(&g6p());
    assert_eq!(count_kind(&gp, GroupKind::PhosphateMonoester), 1);
    let ga = detect_groups(&atp());
    assert_eq!(count_kind(&ga, GroupKind::Phosphoanhydride), 2);
    assert_eq!(count_kind(&ga, GroupKind::AromaticRing), 2);
    let eth = detect_groups(&mol("CC(=O)OCC", "acétate d'éthyle"));
    assert_eq!(count_kind(&eth, GroupKind::Ester), 1);
    assert_eq!(count_kind(&detect_groups(&mol("CC(=O)NC", "")), GroupKind::Amide), 1);
    assert_eq!(count_kind(&detect_groups(&mol("CC(C)(C)O", "")), GroupKind::TertiaryAlcohol), 1);
    assert_eq!(count_kind(&detect_groups(&mol("Oc1ccccc1", "")), GroupKind::Phenol), 1);
}

#[test]
fn canonical_key_invariance() {
    let g = glucose();
    let n = g.atoms.len();
    let k = canonical_key(&g);
    let rev: Vec<usize> = (0..n).rev().collect();
    assert_eq!(k, canonical_key(&permuted(&g, &rev)));
    let rot: Vec<usize> = (0..n).map(|i| (i + 5) % n).collect();
    assert_eq!(k, canonical_key(&permuted(&g, &rot)));
    let a = atp();
    let m = a.atoms.len();
    let perm: Vec<usize> = (0..m).map(|i| (i * 7 + 3) % m).collect();
    assert_eq!(canonical_key(&a), canonical_key(&permuted(&a, &perm)));
    assert_ne!(canonical_key(&g6p()), canonical_key(&f6p()));
    assert_ne!(canonical_key(&g), canonical_key(&g6p()));
}

#[test]
fn glucose_plus_atp_gives_g6p_with_hexokinase() {
    let r = [glucose(), atp()];
    let out = predict(&r, &env_with(&["hexokinase"]));
    assert!(!out.is_empty());
    let top = &out[0];
    assert_eq!(top.rule_id, "glc_hexokinase");
    assert!(top.catalyzed);
    let keys: Vec<String> = top.products.iter().map(canonical_key).collect();
    assert!(keys.contains(&canonical_key(&g6p())));
    assert!(top.equation.contains("Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP"), "{}", top.equation);
    assert!((top.delta_g_kj - (-16.7)).abs() < 1e-6);
    assert!(top.probability > 0.9, "{:#?}", out.iter().map(|o| (&o.rule_id, o.probability, o.rate_constant, o.delta_g_kj, &o.equation)).collect::<Vec<_>>());
    let total: f64 = out.iter().map(|o| o.probability).sum();
    assert!(total <= 1.0 + 1e-9, "sum {total}");
    assert!(out.iter().all(|o| o.rate_constant > 0.0 && o.probability >= 0.0));
    // effective kcat/KM ~1e5 M^-1 s^-1 (dG‡ = 46.5 kJ/mol)
    assert!(top.rate_constant > 1e4 && top.rate_constant < 1e6, "{}", top.rate_constant);
}

#[test]
fn generic_phosphorylation_prefers_primary_alcohol_and_balances() {
    // no curated hit: use galactose-like unnamed sugar drawn differently (ribose)
    let ribose = mol("OCC1OC(O)C(O)C1O", "ribose");
    let r = [ribose.clone(), atp()];
    let out = predict(&r, &env_with(&["hexokinase"]));
    let top = &out[0];
    assert_eq!(top.rule_id, "phosphorylation_atp");
    // primary O5 phosphorylated first
    let prod = &top.products[0];
    let gp = detect_groups(prod);
    assert_eq!(count_kind(&gp, GroupKind::PhosphateMonoester), 1);
    assert_eq!(count_kind(&gp, GroupKind::PrimaryAlcohol), 0);
    // atom balance
    let mut left = ribose.element_counts();
    for (z, n) in atp().element_counts() {
        *left.entry(z).or_insert(0) += n;
    }
    let mut right = std::collections::BTreeMap::new();
    for p in &top.products {
        for (z, n) in p.element_counts() {
            *right.entry(z).or_insert(0u32) += n;
        }
    }
    assert_eq!(left, right);
}

#[test]
fn glycolysis_steps_and_kinetics() {
    let env = env_with(&["phosphoglucose isomerase"]);
    let out = predict(&[g6p()], &env);
    assert_eq!(out[0].rule_id, "pgi_g6p_f6p");
    assert!(canonical_key(&out[0].products[0]) == canonical_key(&f6p()));
    assert!((out[0].delta_g_kj - 1.7).abs() < 1e-9);
    // aldolase: ΔG = 23.8 + RT ln(1e-3^(2-1)) ≈ 6.0
    let fbp = mol("O=P(O)(O)OCC1(O)OC(COP(=O)(O)O)C(O)C1O", "FBP");
    let out = predict(&[fbp], &env_with(&["aldolase"]));
    let top = &out[0];
    assert_eq!(top.rule_id, "aldolase_f16bp");
    assert_eq!(top.products.len(), 2);
    let rt = R_KJ * 310.15;
    assert!((top.delta_g_kj - (23.8 + rt * (1e-3f64).ln())).abs() < 1e-6, "{}", top.delta_g_kj);
    // phosphoglucomutase direction (-7.3)
    let g1p = mol("OCC1OC(OP(=O)(O)O)C(O)C(O)C1O", "G1P");
    let out = predict(&[g1p], &env_with(&["phosphoglucomutase"]));
    assert_eq!(out[0].rule_id, "pgm_g1p_g6p");
    assert!((out[0].delta_g_kj + 7.3).abs() < 1e-9);
    // F6P + ATP -> FBP with PFK-1
    let out = predict(&[f6p(), atp()], &env_with(&["phosphofructokinase"]));
    assert_eq!(out[0].rule_id, "pfk1_f6p_f16bp");
    // rate constants grow with catalysis
    let unc = predict(&[g6p()], &Environment::default());
    assert!(!unc[0].catalyzed && unc[0].rate_constant < 1e-3);
}

#[test]
fn generic_reactions() {
    // ester hydrolysis
    let out = predict(&[mol("CC(=O)OCC", "acétate d'éthyle")], &Environment::default());
    let h = out.iter().find(|o| o.rule_id == "ester_hydrolysis").expect("hydrolysis");
    assert_eq!(h.products.len(), 2);
    let formulas: Vec<String> = h.products.iter().map(|p| p.formula()).collect();
    assert!(formulas.contains(&"C2H4O2".to_string()) && formulas.contains(&"C2H6O".to_string()), "{:?}", formulas);
    assert!(h.equation.contains("H2O"));
    // ATP hydrolysis gives ADP + Pi first
    let out = predict(&[atp()], &env_with(&["atpase"]));
    assert_eq!(out[0].rule_id, "anhydride_hydrolysis");
    let names: Vec<&str> = out[0].products.iter().map(|p| p.name.as_str()).collect();
    assert!(names.contains(&"ADP") && names.contains(&"Inorganic phosphate"), "{:?}", names);
    assert!(out[0].equation.starts_with("ATP + H2O ->"), "{}", out[0].equation);
    // esterification and amide formation
    let out = predict(&[mol("CC(=O)O", "acide acétique"), mol("CCO", "éthanol")], &Environment::default());
    assert!(out.iter().any(|o| o.rule_id == "esterification" && o.products[0].formula() == "C4H8O2"));
    let out = predict(&[mol("CC(=O)O", ""), mol("CN", "")], &Environment::default());
    assert!(out.iter().any(|o| o.rule_id == "amide_formation" && o.products[0].formula() == "C3H7NO"));
    // alcohol oxidation needs a dehydrogenase
    assert!(!predict(&[mol("CCO", "éthanol")], &Environment::default()).iter().any(|o| o.rule_id.starts_with("alcohol_oxidation")));
    let out = predict(&[mol("CCO", "éthanol")], &env_with(&["alcohol dehydrogenase"]));
    let ox = out.iter().find(|o| o.rule_id.starts_with("alcohol_oxidation")).unwrap();
    assert_eq!(ox.products[0].formula(), "C2H4O");
    assert!(ox.equation.contains("NAD+") && ox.equation.contains("NADH"));
    // retro-aldol on an open-chain bisphosphate (generic mechanism)
    let open = mol("O=P(O)(O)OCC(=O)C(O)C(O)C(O)COP(=O)(O)O", "FBP ouvert");
    let out = predict(&[open], &Environment::default());
    let ra = out.iter().find(|o| o.rule_id == "retro_aldol").expect("retro-aldol");
    let keys: Vec<String> = ra.products.iter().map(canonical_key).collect();
    assert!(keys.contains(&canonical_key(&mol("OCC(=O)COP(=O)(O)O", ""))), "{:?}", ra.products.iter().map(|p| p.formula()).collect::<Vec<_>>());
    assert!(keys.contains(&canonical_key(&mol("O=CC(O)COP(=O)(O)O", ""))));
    // open-chain glucose cyclises to a pyranose
    let open_glc = mol("O=CC(O)C(O)C(O)C(O)CO", "glucose ouvert");
    let out = predict(&[open_glc], &Environment::default());
    let cy = out.iter().find(|o| o.rule_id == "hemiacetal_cyclization").expect("cyclisation");
    assert!(cy.products.iter().any(|p| canonical_key(p) == canonical_key(&glucose())));
    // aldose -> ketose
    assert!(out.iter().any(|o| o.rule_id == "aldose_ketose"));
}

#[test]
fn builtin_rules_have_french_names_and_unique_ids() {
    let r = builtin_rules();
    assert!(r.len() >= 20);
    let mut ids: Vec<&str> = r.iter().map(|x| x.id.as_str()).collect();
    ids.sort();
    ids.dedup();
    assert_eq!(ids.len(), r.len());
    assert!(r.iter().all(|x| x.ea_catalyzed < x.ea_uncatalyzed || x.id.ends_with("_rev")));
}

#[test]
fn interactions_water_water_and_ion_pair() {
    let water = mol("O", "eau");
    let env = Environment::default();
    let rep = analyze_pair(&water, &water, &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::HydrogenBond));
    assert!(rep.binding_probability > 0.0 && rep.binding_probability < 1.0);
    assert!(rep.kd_molar.is_finite() && rep.kd_molar > 0.0);
    assert!(rep.interactions.iter().all(|i| (0.0..=1.0).contains(&i.probability)));
    // acetate + methylammonium
    let ac = mol("CC(=O)[O-]", "acétate");
    let am = mol("C[NH3+]", "méthylammonium");
    let rep = analyze_pair(&ac, &am, &env);
    let salt = rep.interactions.iter().find(|i| i.kind == InteractionKind::IonicSaltBridge).expect("pont salin");
    assert!(salt.energy_kj < 0.0);
    assert!(salt.explanation.contains("Salt bridge"));
    // less screening in a low-dielectric medium
    let apolar = Environment { dielectric: 4.0, ..Default::default() };
    let rep2 = analyze_pair(&ac, &am, &apolar);
    let salt2 = rep2.interactions.iter().find(|i| i.kind == InteractionKind::IonicSaltBridge).unwrap();
    assert!(salt2.energy_kj < salt.energy_kj);
    assert!(rep2.binding_probability > rep.binding_probability);
    // pH controls ionisation: neutral acid at pH 1 forms no salt bridge worth the name
    let acid = mol("CC(=O)O", "acide acétique");
    let low = Environment { ph: 1.0, ..Default::default() };
    let r_low = analyze_pair(&acid, &am, &low);
    let r_hi = analyze_pair(&acid, &am, &env);
    let p = |r: &InteractionReport| r.interactions.iter().filter(|i| i.kind == InteractionKind::IonicSaltBridge).map(|i| i.probability).fold(0.0, f64::max);
    assert!(p(&r_hi) > p(&r_low) + 0.05, "{} vs {}", p(&r_hi), p(&r_low));
}

#[test]
fn interactions_other_kinds() {
    let env = Environment::default();
    let benz = mol("c1ccccc1", "benzène");
    let rep = analyze_pair(&benz, &benz, &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::PiStacking));
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::VanDerWaals));
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::Hydrophobic));
    let am = mol("C[NH3+]", "");
    let rep = analyze_pair(&am, &benz, &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::CationPi));
    // atp vs glucose: many H bonds, probabilities valid
    let rep = analyze_pair(&glucose(), &atp(), &env);
    assert!(rep.interactions.iter().filter(|i| i.kind == InteractionKind::HydrogenBond).count() >= 3);
    assert!(rep.interactions.iter().all(|i| (0.0..=1.0).contains(&i.probability)));
    assert!(rep.expected_energy_kj < 0.0);
    // Mg2+ coordination
    let mg = mol("[Mg+2]", "Mg2+");
    let rep = analyze_pair(&mg, &atp(), &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::MetalCoordination));
}

#[test]
fn intramolecular_hbonds() {
    let env = Environment::default();
    // salicylic-like: 1,4-diol chain forms a 7-ring contact; glucose vicinal diols too
    let rep = intramolecular(&glucose(), &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::HydrogenBond));
    assert!(rep.interactions.iter().all(|i| (0.0..=1.0).contains(&i.probability)));
    // zwitterionic glycine-like chain: intramolecular salt bridge
    let gly = mol("[NH3+]CCCC(=O)[O-]", "GABA");
    let rep = intramolecular(&gly, &env);
    assert!(rep.interactions.iter().any(|i| i.kind == InteractionKind::IonicSaltBridge));
    // methane: nothing
    assert!(intramolecular(&mol("CC", ""), &env).interactions.is_empty());
}

#[test]
fn debye_screening_follows_ionic_strength() {
    let lo = Environment { ionic_strength: 0.01, ..Default::default() };
    let hi = Environment { ionic_strength: 0.5, ..Default::default() };
    assert!(structura_sim::interactions::debye_length_angstrom(&lo) > structura_sim::interactions::debye_length_angstrom(&hi));
    // water, 25 C: 3.04 A / sqrt(I)
    let e = Environment { temperature_k: 298.15, ionic_strength: 0.1, ..Default::default() };
    let l = structura_sim::interactions::debye_length_angstrom(&e);
    assert!((l - 9.6).abs() < 0.6, "{l}");
}

#[test]
fn gillespie_conserves_and_is_reproducible() {
    let env = env_with(&["phosphoglucose isomerase"]);
    let init = [Species { molecule: g6p(), count: 100 }];
    let cfg = SimConfig { max_time_s: 2.0, samples: 50, ..Default::default() };
    let res = simulate(&init, &env, &cfg);
    assert_eq!(res.times.len(), 50);
    assert_eq!(res.counts.len(), 50);
    assert_eq!(res.species.len(), 2);
    for row in &res.counts {
        assert_eq!(row.len(), 2);
        assert_eq!(row.iter().sum::<u64>(), 100);
    }
    assert_eq!(res.counts[0], vec![100, 0]);
    let last = res.counts.last().unwrap();
    // equilibrium G6P:F6P ~ 70:30, allow broad window for 100 molecules
    assert!(last[1] > 10 && last[1] < 55, "{:?}", last);
    assert!(res.firings.iter().any(|(id, n)| id == "pgi_g6p_f6p" && *n > 0));
    let again = simulate(&init, &env, &cfg);
    assert_eq!(res, again);
    assert!((res.times[49] - 2.0).abs() < 1e-9);
}

#[test]
fn gillespie_glycolysis_start_consumes_atp() {
    let env = env_with(&["hexokinase", "phosphoglucose isomerase"]);
    let init = [
        Species { molecule: glucose(), count: 200 },
        Species { molecule: atp(), count: 200 },
    ];
    let cfg = SimConfig { max_time_s: 20.0, samples: 20, volume_l: 1e-18, max_steps: 100_000, ..Default::default() };
    let res = simulate(&init, &env, &cfg);
    let idx = |n: &str| res.species.iter().position(|s| s == n);
    let (glc, atp_i) = (idx("D-Glucose").unwrap(), idx("ATP").unwrap());
    let g6p_i = idx("Glucose-6-phosphate").expect("G6P produced");
    let adp_i = idx("ADP").expect("ADP produced");
    let last = res.counts.last().unwrap();
    assert!(last[g6p_i] > 0 && last[adp_i] > 0);
    // phosphate group bookkeeping: ATP + ADP conserved (no other adenylate sink at this timescale)
    assert!(last[atp_i] < 200);
    assert!(last[atp_i] + last[adp_i] >= 190, "{:?}", last);
    // glucose skeleton: remaining sugar + phosphorylated products never exceed the input
    let f6p_i = idx("Fructose-6-phosphate").unwrap_or(usize::MAX);
    let f6p_n = if f6p_i == usize::MAX { 0 } else { last[f6p_i] };
    assert!(last[glc] + last[g6p_i] + f6p_n <= 200);
    assert!(last[glc] + last[g6p_i] + f6p_n >= 190);
}

/// Same checks through the core parser (falls back to the lite parser if unavailable).
#[test]
fn core_parser_consistency() {
    let g = structura_sim::smiles_lite::parse_any("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O").expect("glucose");
    let d = Descriptors::compute(&g);
    assert_eq!((d.h_bond_donors, d.h_bond_acceptors, d.rings), (5, 6, 1));
    assert_eq!(canonical_key(&g), canonical_key(&glucose()));
    let b = structura_sim::smiles_lite::parse_any("c1ccccc1O").expect("phenol");
    assert_eq!(Descriptors::compute(&b).aromatic_rings, 1);
    assert_eq!(count_kind(&detect_groups(&b), GroupKind::Phenol), 1);
    let atp = structura_sim::smiles_lite::parse_any("Nc1ncnc2c1ncn2C1OC(COP(=O)(O)OP(=O)(O)OP(=O)(O)O)C(O)C1O").unwrap();
    assert_eq!(canonical_key(&atp), canonical_key(&self::atp()));
}

#[test]
fn generated_text_follows_language() {
    use structura_core::Lang;
    let ac = mol("CC(=O)[O-]", "acetate");
    let am = mol("C[NH3+]", "methylammonium");
    let expl = |lang: Lang| {
        let env = Environment { lang, ..Default::default() };
        let r = analyze_pair(&ac, &am, &env);
        r.interactions.iter().map(|i| i.explanation.clone()).collect::<Vec<_>>()
    };
    let (en, fr, es) = (expl(Lang::En), expl(Lang::Fr), expl(Lang::Es));
    assert_eq!(en.len(), fr.len());
    assert_eq!(en.len(), es.len());
    assert!(en.iter().any(|t| t.contains("Salt bridge")));
    assert!(fr.iter().any(|t| t.contains("Pont salin")));
    assert!(es.iter().any(|t| t.contains("Puente salino")));
    assert!(es.iter().any(|t| t.contains("enlace de hidrógeno")));
    assert_ne!(en, fr);
    assert_ne!(en, es);
    // reactions
    let name = |lang: Lang| {
        let env = Environment { lang, enzymes: vec!["hexokinase".into()], ..Default::default() };
        predict(&[glucose(), atp()], &env)[0].rule_name.clone()
    };
    assert!(name(Lang::En).starts_with("Hexokinase"));
    assert!(name(Lang::Es).contains("Hexoquinasa") && name(Lang::Es).contains("glucosa"));
    assert!(name(Lang::Fr).contains("glucose"));
    let rules = builtin_rules();
    let r = rules.iter().find(|r| r.id == "phosphorylation_atp").unwrap();
    assert_eq!(rule_name(r, Lang::Es), "Fosforilación de un alcohol por ATP");
    assert_eq!(rule_name(r, Lang::En), r.name);
    assert_eq!(GroupKind::Hemiacetal.label(Lang::Es), "Hemiacetal");
    assert_eq!(GroupKind::Ketone.label(Lang::Fr), GroupKind::Ketone.label_fr());
    assert_eq!(InteractionKind::HydrogenBond.label(Lang::Es), "Enlace de hidrógeno");
    // descriptive product names
    let env = Environment { lang: Lang::Es, ..Default::default() };
    let out = predict(&[mol("CCCC(C)C(=O)OC(C)CCC", "")], &env);
    let h = out.iter().find(|o| o.rule_id == "ester_hydrolysis").unwrap();
    assert!(h.products.iter().any(|p| p.name == "Ácido carboxílico"));
}

#[test]
fn naming_never_stacks_suffixes() {
    // unnamed-in-library open chain sugar, then repeated transformations keep ONE suffix
    let open = mol("O=CC(O)C(O)C(O)C(O)CO", "D-Glucose (chaîne ouverte) (cétose) (aldose)");
    let env = Environment::default();
    for o in predict(&[open], &env) {
        for p in &o.products {
            assert!(p.name.matches('(').count() <= 1, "{}", p.name);
        }
    }
    // library naming through canonical key
    let out = predict(&[glucose(), atp()], &env_with(&["hexokinase"]));
    assert!(out[0].products.iter().any(|p| p.name == "Glucose-6-phosphate"));
}

#[test]
fn isomerase_does_not_run_on_unphosphorylated_open_chain_sugars() {
    let env = env_with(&["phosphoglucose isomerase", "aldolase", "triose phosphate isomerase"]);
    let open = mol("O=CC(O)C(O)C(O)C(O)CO", "open-chain glucose");
    for o in predict(&[open], &env) {
        if o.rule_id == "aldose_ketose" || o.rule_id == "retro_aldol" {
            assert!(!o.catalyzed);
            assert!(o.activation_kj >= 100.0, "{} {}", o.rule_id, o.activation_kj);
            assert!(o.rate_constant < 1e-6);
        }
    }
}

#[test]
fn curated_fructose_step_dominates() {
    let fru = mol("OCC1(O)OC(CO)C(O)C1O", "D-Fructose");
    let out = predict(&[fru, atp()], &env_with(&["hexokinase"]));
    assert_eq!(out[0].rule_id, "fru_hexokinase");
    assert!(out[0].products.iter().any(|p| p.name == "Fructose-6-phosphate"));
    assert!(!out.iter().any(|o| o.rule_id == "phosphorylation_atp"));
    assert!(out[0].probability > 0.9);
}

#[test]
fn catalysed_glycolysis_runs_in_ten_seconds() {
    let env = env_with(&["hexokinase", "phosphoglucoisomerase", "phosphofructokinase", "aldolase", "triose phosphate isomerase"]);
    let init = [Species { molecule: glucose(), count: 1000 }, Species { molecule: atp(), count: 1000 }];
    let cfg = SimConfig { max_time_s: 10.0, samples: 10, ..Default::default() };
    let res = simulate(&init, &env, &cfg);
    let idx = |n: &str| res.species.iter().position(|s| s == n);
    let last = res.counts.last().unwrap();
    let glc = idx("D-Glucose").unwrap();
    assert!(last[glc] < 500, "glucose left {}", last[glc]);
    let hk = res.firings.iter().find(|(id, _)| id == "glc_hexokinase").map(|x| x.1).unwrap_or(0);
    assert!(hk > 500, "hexokinase fired {hk}");
    assert!(idx("Fructose-1,6-bisphosphate").is_some());
}

#[test]
fn ionisation_follows_ph_for_charged_and_neutral_drawings() {
    let am = mol("C[NH3+]", "methylammonium");
    let sb = |a: &Molecule, ph: f64| {
        let env = Environment { ph, ..Default::default() };
        analyze_pair(a, &am, &env).interactions.iter().filter(|i| i.kind == InteractionKind::IonicSaltBridge).map(|i| i.probability).fold(0.0, f64::max)
    };
    for acetate in [mol("CC(=O)[O-]", "acetate"), mol("CC(=O)O", "acetic acid")] {
        let (p74, p4, p2) = (sb(&acetate, 7.4), sb(&acetate, 4.0), sb(&acetate, 2.0));
        assert!(p74 > p4 + 0.01 && p4 > p2, "{p74} {p4} {p2}");
    }
    // both drawings agree at a given pH
    let a = sb(&mol("CC(=O)[O-]", ""), 4.0);
    let b = sb(&mol("CC(=O)O", ""), 4.0);
    assert!((a - b).abs() < 1e-9);
    // NH3 / NH4+ are ionisable amines (pKa 9.25)
    let nh3 = mol("N", "ammonia");
    let at = |ph: f64| ionization_sites_charge(&nh3, ph);
    assert!(at(7.0) > 0.9 && at(11.0) < 0.1);
    assert!((ionization_sites_charge(&mol("[NH4+]", ""), 7.0) - at(7.0)).abs() < 1e-9);
}

fn ionization_sites_charge(m: &Molecule, ph: f64) -> f64 {
    let env = Environment { ph, ..Default::default() };
    structura_sim::interactions::ionization_sites(m, &env).iter().map(|s| s.charge).sum()
}

#[test]
fn binding_strength_is_physically_sane() {
    let env = Environment::default();
    let water = mol("O", "eau");
    let r = analyze_pair(&glucose(), &water, &env);
    assert!(r.kd_molar >= 1.0, "glc-water Kd {}", r.kd_molar);
    let r = analyze_pair(&glucose(), &atp(), &env);
    assert!(r.kd_molar > 1e-3 && r.kd_molar < 100.0, "glc-ATP Kd {}", r.kd_molar);
    assert!(r.binding_probability < 0.5);
    assert!(r.expected_energy_kj > -50.0, "{}", r.expected_energy_kj);
    let ac = mol("CC(=O)[O-]", "acétate");
    let am = mol("C[NH3+]", "méthylammonium");
    let r = analyze_pair(&ac, &am, &env);
    assert!(r.kd_molar > 0.05 && r.kd_molar < 20.0, "acetate-ammonium Kd {}", r.kd_molar);
    assert!(r.binding_probability < 0.1);
    let lo = Environment { dielectric: 4.0, ..Default::default() };
    let r4 = analyze_pair(&ac, &am, &lo);
    assert!(r4.binding_probability > 0.9, "{}", r4.binding_probability);
    assert!(r4.kd_molar < r.kd_molar * 1e-3);
}

// ---------------------------------------------------------------------------
// SMIRKS rule set
// ---------------------------------------------------------------------------

fn sample_inputs() -> Vec<Molecule> {
    vec![
        glucose(),
        atp(),
        g6p(),
        f6p(),
        mol("CC(=O)OCC", "ethyl acetate"),
        mol("CC(=O)O", "acetic acid"),
        mol("CCO", "ethanol"),
        mol("CC(C)(C)O", "tert-butanol"),
        mol("CN", "methylamine"),
        mol("CC(=O)NC", "N-methylacetamide"),
        mol("CC(O)C", "isopropanol"),
        mol("O=CC(O)C(O)C(O)C(O)CO", "open glucose"),
        mol("O=P(O)(O)OCC(=O)C(O)C(O)C(O)COP(=O)(O)O", "open FBP"),
        mol("OCC1OC(OC2OC(CO)C(O)C(O)C2O)C(O)C(O)C1O", "disaccharide"),
        mol("OC(=O)COP(=O)(O)O", "phosphoglycolate"),
        mol("OCC(=O)CO", "dihydroxyacetone"),
        mol("OC(=O)CC(=O)C", "acetoacetic acid"),
        mol("O=P(O)(O)OP(=O)(O)O", "pyrophosphate"),
    ]
}

#[test]
fn every_smirks_rule_is_balanced_and_valence_clean() {
    use structura_core::smirks::is_balanced;
    let set = RuleSet::builtin();
    assert!(set.len() >= 19);
    let inputs = sample_inputs();
    let mut fired = std::collections::BTreeSet::new();
    for r in set.rules() {
        let k = r.n_reactants();
        let mut combos: Vec<Vec<&Molecule>> = vec![];
        if k == 1 {
            combos.extend(inputs.iter().map(|m| vec![m]));
        } else {
            for a in &inputs {
                for b in &inputs {
                    combos.push(vec![a, b]);
                }
            }
        }
        for c in combos {
            for (prods, n_water) in r.run(&c) {
                fired.insert(r.def.id.clone());
                // water is supplied as reactant / dropped from products: add it back for the balance
                let mut reac: Vec<&Molecule> = c.clone();
                let water = parse_water();
                for _ in 0..r.n_water_in() {
                    reac.push(&water);
                }
                let mut all = prods.clone();
                for _ in 0..n_water {
                    all.push(parse_water());
                }
                if r.def.cofactor_out.is_some() {
                    // oxidations remove exactly two hydrogens (carried by NAD+ -> NADH + H+)
                    let h = |ms: &[&Molecule]| ms.iter().map(|m| (0..m.atoms.len()).map(|a| m.total_h(a)).sum::<u32>()).sum::<u32>();
                    let pr: Vec<&Molecule> = all.iter().collect();
                    assert_eq!(h(&reac), h(&pr) + 2, "{}", r.def.id);
                } else {
                    assert!(is_balanced(&reac, &all), "rule {} unbalanced on {:?}", r.def.id, c.iter().map(|m| m.formula()).collect::<Vec<_>>());
                }
                for p in &prods {
                    assert!(p.valence_issues().is_empty(), "rule {} gives a valence issue: {} {:?}", r.def.id, p.formula(), p.valence_issues());
                }
            }
        }
    }
    for r in set.rules() {
        assert!(fired.contains(&r.def.id), "rule {} never fired on the test inputs", r.def.id);
    }
}

fn parse_water() -> Molecule {
    structura_sim::smiles_lite::parse("O").unwrap()
}

#[test]
fn predicted_products_have_no_valence_issues() {
    let inputs = sample_inputs();
    for &enz in &[&[][..], &["hexokinase", "isomerase", "aldolase", "alcohol dehydrogenase", "atpase", "mutarotase"][..]] {
        let env = Environment { enzymes: enz.iter().map(|s| s.to_string()).collect(), magnesium: true, ..Default::default() };
        for i in 0..inputs.len() {
            for out in predict(&[inputs[i].clone()], &env) {
                for p in &out.products {
                    assert!(p.valence_issues().is_empty(), "{} -> {}", out.rule_id, p.formula());
                }
            }
            for j in 0..inputs.len() {
                if i == j {
                    continue;
                }
                for out in predict(&[inputs[i].clone(), inputs[j].clone()], &env) {
                    for p in &out.products {
                        assert!(p.valence_issues().is_empty(), "{} -> {}", out.rule_id, p.formula());
                    }
                }
            }
        }
    }
}

#[test]
fn ruleset_round_trip_merge_and_errors() {
    let set = RuleSet::builtin();
    let text = set.to_text();
    let back = RuleSet::parse(&text).expect("round trip");
    assert_eq!(back.len(), set.len());
    assert_eq!(back.to_text(), text);

    // custom rule: user adds a methylation
    let custom = "# my rule\n[my_methylation]\nname.en = Methylation of an alcohol\nclass = Transferase\nenzymes = methyltransferase\nea_uncatalyzed = 120\nea_catalyzed = 60\ndelta_g0 = -5\nsmirks = [CH3:1][OH:2]>>[CH3:1][O:2]C\n";
    let mut merged = RuleSet::builtin();
    merged.merge(RuleSet::parse(custom).unwrap());
    assert_eq!(merged.len(), set.len() + 1);
    let out = predict_with(&[mol("CO", "methanol")], &Environment::default(), &merged);
    assert!(out.iter().any(|o| o.rule_id == "my_methylation" && o.products[0].formula() == "C2H6O"), "{:?}", out.iter().map(|o| &o.rule_id).collect::<Vec<_>>());
    assert!(!predict(&[mol("CO", "methanol")], &Environment::default()).iter().any(|o| o.rule_id == "my_methylation"));
    // same id overrides
    let mut again = merged.clone();
    again.merge(RuleSet::parse(&custom.replace("delta_g0 = -5", "delta_g0 = -9")).unwrap());
    assert_eq!(again.len(), merged.len());
    assert_eq!(again.get("my_methylation").unwrap().rule.delta_g0, -9.0);

    // errors report the line and are translated
    let bad = "[r]\nname.en = x\nclass = c\nea_uncatalyzed = 1\nea_catalyzed = 1\ndelta_g0 = 0\nsmirks = [C:1](>>[C:1]\n";
    let e = RuleSet::parse(bad).unwrap_err();
    assert_eq!(e.line, 1);
    assert!(e.msg.to_lowercase().contains("smirks"));
    let e = RuleSet::parse("[r]\nfoo = 1\n").unwrap_err();
    assert_eq!(e.line, 2);
    assert!(e.message(structura_core::Lang::Fr).contains("clé inconnue"));
    assert!(e.message(structura_core::Lang::Es).contains("clave desconocida"));
    let e = RuleSet::parse("name.en = x\n").unwrap_err();
    assert_eq!(e.line, 1);
    let e = RuleSet::parse("[a]\nea_uncatalyzed = abc\n").unwrap_err();
    assert_eq!(e.line, 2);
    let e = RuleSet::parse("[a]\nname.en = x\n").unwrap_err();
    assert_eq!(e.line, 1);
    assert!(builtin_rules().iter().filter(|r| r.smirks.is_some()).count() >= 19);
}

#[test]
fn predict_equals_predict_with_builtin_and_is_fast() {
    let env = env_with(&["hexokinase"]);
    let a = predict(&[glucose(), atp()], &env);
    let b = predict_with(&[glucose(), atp()], &env, &RuleSet::builtin());
    assert_eq!(a.len(), b.len());
    assert_eq!(a[0].rule_id, b[0].rule_id);
    assert_eq!(a[0].rule_id, "glc_hexokinase");
    let t = std::time::Instant::now();
    for _ in 0..5 {
        predict(&[glucose(), atp()], &env);
    }
    let ms = t.elapsed().as_secs_f64() * 1000.0 / 5.0;
    eprintln!("predict glucose+ATP: {ms:.2} ms");
    if !cfg!(debug_assertions) {
        assert!(ms < 20.0, "{ms} ms");
    }
}

#[test]
fn reversible_rules_get_a_reverse_twin() {
    let text = "[iso]\nname.en = Test isomerisation\nclass = Isomerase\nenzymes = test isomerase\nea_uncatalyzed = 100\nea_catalyzed = 60\ndelta_g0 = 10\nsmirks = [CX4;!H0:1][C:2]=[O:3]>>[C:1]=[C:2][OH:3]\nreversible = true\n";
    let set = RuleSet::parse(text).unwrap();
    assert_eq!(set.len(), 2);
    let rev = set.get("iso_rev").unwrap();
    assert_eq!(rev.rule.delta_g0, -10.0);
    assert_eq!(set.to_text().matches("[iso").count(), 1);
}

// ---------------------------------------------------------------- événements de liaison

fn events_of(initial: Vec<(Molecule, u64)>, enz: &[&str]) -> SimResult {
    let sp: Vec<Species> = initial.into_iter().map(|(molecule, count)| Species { molecule, count }).collect();
    let cfg = SimConfig { max_time_s: 50.0, samples: 20, ..Default::default() };
    simulate(&sp, &env_with(enz), &cfg)
}

#[test]
fn hexokinase_event_breaks_one_bond_and_forms_one() {
    let res = events_of(vec![(glucose(), 200), (atp(), 200)], &["hexokinase", "glucokinase"]);
    let e = res.events.iter().find(|e| e.rule_id == "glc_hexokinase").expect("hexokinase event");
    assert!(e.diff.mapped);
    assert_eq!(e.diff.broken.len(), 1, "{:?}", e.diff);
    assert_eq!(e.diff.formed.len(), 1, "{:?}", e.diff);
    assert!(e.diff.changed.is_empty(), "{:?}", e.diff);
    // the broken bond is in ATP (slot 1 : phosphoanhydride P–O), the formed one links glucose O to ATP's P
    let (a, b) = e.diff.broken[0];
    assert_eq!(a.0, b.0);
    let (x, y) = e.diff.formed[0];
    assert_ne!(x.0, y.0, "la nouvelle liaison relie les deux réactifs");
    assert_eq!(e.reactants.len(), 2);
    assert_eq!(e.products.len(), 2);
}

#[test]
fn smirks_events_trace_atoms() {
    let res = events_of(vec![(glucose(), 300)], &[]);
    let open = res.events.iter().find(|e| e.rule_id == "hemiacetal_opening").expect("opening");
    assert!(open.diff.mapped);
    assert_eq!(open.diff.broken.len(), 1);
    assert!(open.diff.formed.is_empty());
}
