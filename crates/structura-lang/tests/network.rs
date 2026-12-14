use structura_lang::network::*;
use structura_lang::{Expr, Lang};

fn ev(s: &str) -> f64 {
    Expr::parse(s).unwrap().eval(&|n| match n {
        "x" => Some(3.0),
        "y" => Some(2.0),
        _ => None,
    }).unwrap()
}

#[test]
fn expr_precedence() {
    assert_eq!(ev("1 + 2 * 3"), 7.0);
    assert_eq!(ev("(1 + 2) * 3"), 9.0);
    assert_eq!(ev("2 ^ 3 ^ 2"), 512.0);
    assert_eq!(ev("-2 ^ 2"), -4.0);
    assert_eq!(ev("2 ^ -1"), 0.5);
    assert_eq!(ev("10 - 4 - 3"), 3.0);
    assert_eq!(ev("12 / 3 / 2"), 2.0);
    assert!((ev("1e-3 * 1000") - 1.0).abs() < 1e-12);
    assert!((ev("exp(0) + ln(1) + log10(100) + sqrt(16) + abs(-2) + pow(2,3) + min(4,5) + max(1,9)") - (1.0 + 0.0 + 2.0 + 4.0 + 2.0 + 8.0 + 4.0 + 9.0)).abs() < 1e-12);
    assert_eq!(ev("x*y - x/y"), 4.5);
    assert!(Expr::parse("1 +").is_err());
    assert!(Expr::parse("foo(1)").is_err());
    // printing re-parses to the same value
    for s in ["a*(b+c)", "a-(b-c)", "-(a+b)^2", "a/(b*c)", "(a^b)^c", "a^-b", "2*-a"] {
        let e = Expr::parse(s).unwrap();
        let e2 = Expr::parse(&e.to_string()).unwrap();
        let env = |n: &str| Some(match n { "a" => 1.3, "b" => 0.7, _ => 2.1 });
        assert!((e.eval(&env).unwrap() - e2.eval(&env).unwrap()).abs() < 1e-12, "{}", s);
    }
}

const SIMPLE: &str = r#"
// test model
model m()
  compartment cell = 2;
  species A in cell, B in cell;
  species $ATP;
  A = 5; B = 0.5;
  A is "Alpha";
  k1 = 0.1; k2 = k1*2;
  J1: A + 2 B -> C + ATP; k1*A*B^2 - k2*C
  J2: C => ; k2*C
  C = 1
  // @smiles A "CC(=O)O"
end
"#;

#[test]
fn antimony_parse_and_semantics() {
    let n = parse_antimony(SIMPLE).unwrap();
    assert_eq!(n.name, "m");
    assert_eq!(n.compartments.iter().find(|c| c.id == "cell").unwrap().size, 2.0);
    assert_eq!(n.species_by_id("A").unwrap().initial_concentration, 5.0);
    assert_eq!(n.species_by_id("A").unwrap().name, "Alpha");
    assert_eq!(n.species_by_id("A").unwrap().smiles.as_deref(), Some("CC(=O)O"));
    assert!(n.species_by_id("ATP").unwrap().boundary);
    assert_eq!(n.param("k2"), Some(0.2));
    assert!(n.reactions[0].reversible, "-> is reversible in Antimony");
    assert!(!n.reactions[1].reversible, "=> is irreversible");
    assert_eq!(n.reactions[0].reactants, vec![("A".to_string(), 1.0), ("B".to_string(), 2.0)]);
    assert!(n.reactions[1].products.is_empty());
}

#[test]
fn antimony_errors_have_lines() {
    let e = parse_antimony("A -> B; k*A").unwrap_err();
    assert_eq!(e.line, 1);
    assert!(e.msg.contains("'k'"), "{}", e.msg);
    let e = parse_antimony("k = 1\nJ: A -> B; k*(A").unwrap_err();
    assert_eq!(e.line, 2);
    let e = parse_antimony_lang("k = 1\nJ: A -> B; k*(A", Lang::Fr).unwrap_err();
    assert!(e.msg.contains("manquante"), "{}", e.msg);
    let e = parse_antimony("J: A -> B").unwrap_err();
    assert_eq!(e.line, 1);
}

fn same(a: &ReactionNetwork, b: &ReactionNetwork) {
    assert_eq!(a.species.len(), b.species.len());
    for (x, y) in a.species.iter().zip(&b.species) {
        assert_eq!(x.id, y.id);
        assert_eq!(x.name, y.name);
        assert_eq!(x.boundary, y.boundary);
        assert_eq!(x.smiles, y.smiles);
        assert_eq!(x.compartment, y.compartment);
        assert!((x.initial_concentration - y.initial_concentration).abs() < 1e-12);
    }
    assert_eq!(a.parameters.len(), b.parameters.len());
    for (x, y) in a.parameters.iter().zip(&b.parameters) {
        assert_eq!(x.id, y.id);
        assert!((x.value - y.value).abs() < 1e-12);
    }
    assert_eq!(a.reactions.len(), b.reactions.len());
    let env = |n: &ReactionNetwork| {
        let n = n.clone();
        move |s: &str| -> Option<f64> {
            n.species_by_id(s).map(|x| x.initial_concentration + 0.37).or(n.param(s)).or(if s == "time" { Some(1.5) } else { None }).or(n.compartments.iter().find(|c| c.id == s).map(|c| c.size))
        }
    };
    let (ea, eb) = (env(a), env(b));
    for (x, y) in a.reactions.iter().zip(&b.reactions) {
        assert_eq!(x.id, y.id);
        assert_eq!(x.reactants, y.reactants);
        assert_eq!(x.products, y.products);
        assert_eq!(x.reversible, y.reversible);
        let (vx, vy) = (x.rate.eval(&ea).unwrap(), y.rate.eval(&eb).unwrap());
        assert!((vx - vy).abs() <= 1e-12 * vx.abs().max(1.0), "{} vs {}", vx, vy);
    }
}

#[test]
fn antimony_round_trip() {
    let n = parse_antimony(SIMPLE).unwrap();
    let t = write_antimony(&n);
    let n2 = parse_antimony(&t).unwrap_or_else(|e| panic!("{e}\n{t}"));
    assert_eq!(n, n2, "{}", t);
    assert_eq!(write_antimony(&n2), t);
}

#[test]
fn sbml_round_trip() {
    let n = parse_antimony(SIMPLE).unwrap();
    let x = write_sbml(&n);
    assert!(x.contains("level3/version2"));
    let n2 = parse_sbml(&x).unwrap_or_else(|e| panic!("{e}\n{x}"));
    same(&n, &n2);
    let gl = parse_antimony(include_str!("../../../examples/glycolysis.ant")).unwrap();
    let g2 = parse_sbml(&write_sbml(&gl)).unwrap();
    same(&gl, &g2);
    // simulation identical after the round trip
    let a = simulate_ode(&gl, 20.0, 5).unwrap();
    let b = simulate_ode(&g2, 20.0, 5).unwrap();
    for (ra, rb) in a.values.iter().zip(&b.values) {
        for (x, y) in ra.iter().zip(rb) {
            assert!((x - y).abs() < 1e-9);
        }
    }
}

#[test]
fn sbml_handwritten_l3v2_with_local_parameters() {
    let x = r#"<?xml version="1.0" encoding="UTF-8"?>
<sbml xmlns="http://www.sbml.org/sbml/level3/version2/core" level="3" version="2" xmlns:foo="urn:foo">
 <model id="toy" name="Toy &amp; test">
  <foo:unknown a="1"><bar/></foo:unknown>
  <listOfFunctionDefinitions/>
  <listOfCompartments><compartment id="c" size="2" constant="true"/></listOfCompartments>
  <listOfSpecies>
   <species id="S" compartment="c" initialAmount="4" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
   <species id="P" name="Product" compartment="c" initialConcentration="0.5" hasOnlySubstanceUnits="false" boundaryCondition="false" constant="false"/>
   <species id="E" compartment="c" initialConcentration="1" hasOnlySubstanceUnits="false" boundaryCondition="true" constant="true"/>
  </listOfSpecies>
  <listOfParameters><parameter id="scale" value="2" constant="true"/></listOfParameters>
  <listOfReactions>
   <reaction id="R1" reversible="false" fast="false">
    <listOfReactants><speciesReference species="S" stoichiometry="2" constant="true"/></listOfReactants>
    <listOfProducts><speciesReference species="P" constant="true"/></listOfProducts>
    <listOfModifiers><modifierSpeciesReference species="E"/></listOfModifiers>
    <kineticLaw>
     <math xmlns="http://www.w3.org/1998/Math/MathML">
      <apply><times/><ci>scale</ci><ci>E</ci><ci>kcat</ci>
       <apply><divide/><ci>S</ci><apply><plus/><ci>Km</ci><ci>S</ci></apply></apply>
       <apply><exp/><apply><minus/><cn type="e-notation">1<sep/>-3</cn></apply></apply>
      </apply>
     </math>
     <listOfLocalParameters>
      <localParameter id="kcat" value="10"/><localParameter id="Km" value="0.5"/>
     </listOfLocalParameters>
    </kineticLaw>
   </reaction>
  </listOfReactions>
 </model>
</sbml>"#;
    let n = parse_sbml(x).unwrap();
    assert_eq!(n.name, "Toy & test");
    assert_eq!(n.species_by_id("S").unwrap().initial_concentration, 2.0); // 4 / 2
    assert!(n.species_by_id("E").unwrap().boundary);
    assert_eq!(n.param("R1_kcat"), Some(10.0));
    assert_eq!(n.param("R1_Km"), Some(0.5));
    let r = &n.reactions[0];
    assert!(!r.reversible);
    assert_eq!(r.reactants, vec![("S".to_string(), 2.0)]);
    assert_eq!(r.modifiers, vec!["E".to_string()]);
    let v = r.rate.eval(&|s| match s {
        "scale" => Some(2.0), "E" => Some(1.0), "R1_kcat" => Some(10.0), "R1_Km" => Some(0.5), "S" => Some(2.0), _ => None,
    }).unwrap();
    assert!((v - 2.0 * 10.0 * 2.0 / 2.5 * (-1e-3f64).exp()).abs() < 1e-12);
    // garbage never panics
    assert!(parse_sbml("<sbml><model><listOfReactions><reaction/></listOfReactions></model></sbml>").is_err());
    assert!(parse_sbml("not xml <<<").is_err());
    assert!(parse_sbml("").is_err());
}

#[test]
fn ode_first_order_matches_analytic() {
    let n = parse_antimony("model d()\n J: A => B; k*A\n k = 1\n A = 1\nend").unwrap();
    let tr = simulate_ode(&n, 5.0, 11).unwrap();
    let a = tr.column("A").unwrap();
    let b = tr.column("B").unwrap();
    for (i, t) in tr.times.iter().enumerate() {
        assert!((a[i] - (-t).exp()).abs() < 1e-5, "t={t} {} vs {}", a[i], (-t).exp());
        assert!((a[i] + b[i] - 1.0).abs() < 1e-8);
    }
    assert_eq!(tr.times.len(), 11);
    assert!((tr.times[10] - 5.0).abs() < 1e-12);
}

#[test]
fn ode_reversible_reaches_equilibrium() {
    let n = parse_antimony("J: A -> B; kf*A - kr*B\n kf = 2; kr = 0.5; A = 1").unwrap();
    let tr = simulate_ode(&n, 30.0, 4).unwrap();
    let last = tr.values.last().unwrap();
    let k = last[1] / last[0];
    assert!((k - 4.0).abs() < 1e-4, "K={k}");
}

#[test]
fn ode_glycolysis_conserves_mass() {
    let n = parse_antimony(include_str!("../../../examples/glycolysis.ant")).unwrap();
    assert_eq!(n.reactions.len(), 5);
    let tr = simulate_ode(&n, 60.0, 31).unwrap();
    let col = |s: &str| tr.column(s).unwrap();
    let (glc, g6p, f6p, fbp, dhap, g3p) = (col("GLC"), col("G6P"), col("F6P"), col("FBP"), col("DHAP"), col("G3P"));
    for i in 0..tr.times.len() {
        let c6 = glc[i] + g6p[i] + f6p[i] + fbp[i] + 0.5 * (dhap[i] + g3p[i]);
        assert!((c6 - 5.0).abs() < 1e-4, "t={} c6={}", tr.times[i], c6);
        for s in &tr.species {
            assert!(tr.column(s).unwrap()[i] > -1e-6);
        }
    }
    assert!(glc.last().unwrap() < &0.5, "glucose consumed: {}", glc.last().unwrap());
    assert!(g3p.last().unwrap() > &0.1);
    // boundary species untouched
    assert!(col("ATP").iter().all(|&v| v == 3.0));
    // SMILES annotations present and valid
    for s in &n.species {
        let sm = s.smiles.as_ref().unwrap();
        structura_core::io::smiles::parse_smiles(sm).unwrap_or_else(|e| panic!("{}: {e:?}", s.id));
    }
    assert_eq!(n.to_equations().len(), 5);
    assert!(n.to_equations()[0].starts_with("\\ce{GLC + ATP"), "{:?}", n.to_equations());
}

#[test]
fn ssa_mean_matches_ode() {
    let n = parse_antimony("J: A => B; k*A\n k = 1\n A = 1").unwrap();
    // 1 mM in 3.3e-21 L ~ 2000 molecules
    let v = 2000.0 / (1e-3 * structura_lang::network::AVOGADRO);
    let ode = simulate_ode(&n, 1.0, 3).unwrap().column("A").unwrap()[2];
    let runs = 20;
    let mut mean = 0.0;
    for seed in 0..runs {
        let tr = simulate_ssa(&n, v, 1.0, 3, seed).unwrap();
        mean += tr.column("A").unwrap()[2] / runs as f64;
        let s: f64 = tr.values[2].iter().sum();
        assert!((s - 1.0).abs() < 1e-3, "count conserved");
    }
    assert!((mean - ode).abs() < 0.01, "ssa {mean} vs ode {ode}");
    // reproducible
    assert_eq!(simulate_ssa(&n, v, 1.0, 3, 7).unwrap(), simulate_ssa(&n, v, 1.0, 3, 7).unwrap());
}

#[test]
fn ssa_reversible_fluctuates_around_equilibrium() {
    let n = parse_antimony("J: A -> B; kf*A - kr*B\n kf = 2; kr = 0.5; A = 1").unwrap();
    let v = 1000.0 / (1e-3 * structura_lang::network::AVOGADRO);
    let tr = simulate_ssa(&n, v, 10.0, 3, 3).unwrap();
    let l = tr.values.last().unwrap();
    assert!((l[1] / l[0] - 4.0).abs() < 0.6, "{:?}", l);
}

#[test]
fn stiff_system_does_not_panic() {
    let n = parse_antimony(
        "J1: A => B; k1*A\nJ2: B => C; k2*B\nJ3: C => A; k3*C\nk1 = 1e6; k2 = 1; k3 = 1e-3; A = 1",
    ).unwrap();
    let tr = simulate_ode(&n, 100.0, 11).unwrap();
    let last = tr.values.last().unwrap();
    assert!(last.iter().all(|v| v.is_finite()));
    assert!((last.iter().sum::<f64>() - 1.0).abs() < 1e-3);
    // error paths
    assert!(simulate_ode(&n, f64::NAN, 5).is_err());
}

#[test]
fn from_outcomes_mass_action() {
    use structura_sim::ReactionOutcome;
    let m = structura_core::io::smiles::parse_smiles("CC(=O)O").unwrap();
    let o = ReactionOutcome {
        rule_id: "r".into(), rule_name: "Test".into(), reactant_indices: vec![0, 1], products: vec![m],
        equation: "Glc + ATP -> G6P".into(), delta_g_kj: -10.0, activation_kj: 50.0, catalyzed: true,
        rate_constant: 0.5, k_eq: 4.0, probability: 1.0,
    };
    let n = from_outcomes(&[o], &[("Glc".into(), 2.0), ("ATP".into(), 1.0)]);
    assert_eq!(n.reactions.len(), 1);
    assert_eq!(n.param("kf_1"), Some(0.5));
    assert_eq!(n.param("kr_1"), Some(0.125));
    assert_eq!(n.species_by_id("G6P").unwrap().smiles.as_deref(), Some("CC(=O)O"));
    let tr = simulate_ode(&n, 50.0, 3).unwrap();
    let l = tr.values.last().unwrap();
    let i = |s: &str| n.species_index(s).unwrap();
    // K = [G6P]/([Glc][ATP]) = kf/kr = 4
    assert!((l[i("G6P")] / (l[i("Glc")] * l[i("ATP")]) - 4.0).abs() < 1e-3);
}
