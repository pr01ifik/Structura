//! structura-cli : interface en ligne de commande de Structura.

use std::process::ExitCode;

use serde_json::json;
use structura_core::io::{self, layout, molfile, mrv, smiles};
use structura_core::Molecule;
use structura_lang::{parse_equation, run_script, ScriptOutput, Workspace};
use structura_sim::{detect_groups, predict, Descriptors, Environment};

const HELP: &str = "\
structura-cli — chimie par briques Lego (CLI)

USAGE
  structura-cli <commande> [arguments] [options]

COMMANDES
  run <fichier.sp>              Exécute un script Structura-Pipe et affiche les sorties
  info <smiles|fichier>         Formule, masse, descripteurs et groupes fonctionnels
  convert <entrée> --to <fmt>   Convertit (fmt : smiles, mol, mrv) ; entrée = fichier ou SMILES
  balance \"<équation>\"          Équilibre une équation (mhchem), ex. \"Fe + O2 -> Fe2O3\"
  predict <smiles> <smiles>...  Prédit les réactions probables entre les réactifs
  help                          Affiche cette aide

OPTIONS
  --json                        Sortie lisible par machine (JSON)
  --ph <x>  --temp <K>  --enzyme <nom>   (predict) conditions d'environnement
";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match real_main(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("Erreur : {e}");
            ExitCode::FAILURE
        }
    }
}

struct Opts {
    json: bool,
    to: Option<String>,
    ph: Option<f64>,
    temp: Option<f64>,
    enzymes: Vec<String>,
    positional: Vec<String>,
}

fn cli_lang() -> structura_core::Lang {
    for var in ["LC_ALL", "LC_MESSAGES", "LANGUAGE", "LANG"] {
        if let Ok(v) = std::env::var(var) {
            if !v.trim().is_empty() && v != "C" && v != "POSIX" {
                return structura_core::Lang::from_locale(&v);
            }
        }
    }
    structura_core::Lang::En
}

fn parse_opts(args: &[String]) -> Result<Opts, String> {
    let mut o = Opts { json: false, to: None, ph: None, temp: None, enzymes: vec![], positional: vec![] };
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        let mut val = |name: &str| -> Result<String, String> {
            i += 1;
            args.get(i).cloned().ok_or_else(|| format!("l'option {name} attend une valeur"))
        };
        match a.as_str() {
            "--json" => o.json = true,
            "--to" => o.to = Some(val("--to")?),
            "--ph" => o.ph = Some(val("--ph")?.parse().map_err(|_| "pH invalide".to_string())?),
            "--temp" => o.temp = Some(val("--temp")?.parse().map_err(|_| "température invalide".to_string())?),
            "--enzyme" => o.enzymes.push(val("--enzyme")?),
            s if s.starts_with("--") => return Err(format!("option inconnue : {s}")),
            _ => o.positional.push(a.clone()),
        }
        i += 1;
    }
    Ok(o)
}

fn real_main(args: &[String]) -> Result<(), String> {
    let Some(cmd) = args.first() else {
        print!("{HELP}");
        return Ok(());
    };
    let o = parse_opts(&args[1..])?;
    match cmd.as_str() {
        "help" | "--help" | "-h" => {
            print!("{HELP}");
            Ok(())
        }
        "run" => cmd_run(&o),
        "info" => cmd_info(&o),
        "convert" => cmd_convert(&o),
        "balance" => cmd_balance(&o),
        "predict" => cmd_predict(&o),
        other => Err(format!("commande inconnue : « {other} ». Essayez « structura-cli help ».")),
    }
}

/// Charge des molécules depuis un fichier existant ou une chaîne SMILES.
fn load_mols(arg: &str) -> Result<Vec<Molecule>, String> {
    let text = if std::path::Path::new(arg).is_file() {
        std::fs::read_to_string(arg).map_err(|e| format!("lecture de {arg} impossible : {e}"))?
    } else {
        arg.to_string()
    };
    let mols = io::import_auto(&text).map_err(|e| e.to_string())?;
    if mols.is_empty() {
        return Err("aucune molécule trouvée".into());
    }
    Ok(mols)
}

fn cmd_run(o: &Opts) -> Result<(), String> {
    let path = o.positional.first().ok_or("usage : structura-cli run <fichier.sp>")?;
    let src = std::fs::read_to_string(path).map_err(|e| format!("lecture de {path} impossible : {e}"))?;
    let mut ws = Workspace::default();
    ws.env.lang = cli_lang();
    let outs = run_script(&src, &mut ws).map_err(|e| e.to_string())?;
    if o.json {
        println!("{}", serde_json::to_string_pretty(&outs).map_err(|e| e.to_string())?);
        return Ok(());
    }
    for out in &outs {
        match out {
            ScriptOutput::Molecule { name, molecule } => {
                println!("[molécule] {name} : {}  ({:.3} g/mol)  {}", molecule.formula(), molecule.molar_mass(), smiles::to_smiles(molecule));
            }
            ScriptOutput::Text(t) => println!("{t}"),
            ScriptOutput::Equation(e) => println!("[équation] {e}"),
            ScriptOutput::Trajectory { name, times, species, values } => {
                println!("[trajectoire] {name} : {} points, t = 0 → {:.3} s", times.len(), times.last().copied().unwrap_or(0.0));
                println!("  {:<24} {:>12} {:>12}", "espèce", "initial (mM)", "final (mM)");
                for (j, sp) in species.iter().enumerate() {
                    let first = values.first().and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                    let last = values.last().and_then(|r| r.get(j)).copied().unwrap_or(0.0);
                    println!("  {sp:<24} {first:>12.4} {last:>12.4}");
                }
            }
            ScriptOutput::Reactions(v) => {
                println!("[réactions] {} issue(s)", v.len());
                for r in v {
                    println!(
                        "  {:5.1} %  {}  ΔG = {:+.1} kJ/mol  Ea = {:.1} kJ/mol{}\n           {}",
                        r.probability * 100.0,
                        r.rule_name,
                        r.delta_g_kj,
                        r.activation_kj,
                        if r.catalyzed { "  [catalysée]" } else { "" },
                        r.equation
                    );
                }
            }
        }
    }
    Ok(())
}

fn cmd_info(o: &Opts) -> Result<(), String> {
    let arg = o.positional.first().ok_or("usage : structura-cli info <smiles|fichier>")?;
    let mols = load_mols(arg)?;
    let mut js = vec![];
    for m in &mols {
        let d = Descriptors::compute(m);
        let groups = detect_groups(m);
        if o.json {
            js.push(json!({
                "name": m.name,
                "smiles": smiles::to_smiles(m),
                "descriptors": d,
                "groups": groups,
            }));
            continue;
        }
        println!("== {} ==", if m.name.is_empty() { "molécule" } else { &m.name });
        println!("Formule          : {}", d.formula);
        println!("Masse molaire    : {:.3} g/mol", d.molar_mass);
        println!("Charge nette     : {}", d.net_charge);
        println!("Atomes lourds    : {}", d.heavy_atoms);
        println!("Donneurs / accepteurs H : {} / {}", d.h_bond_donors, d.h_bond_acceptors);
        println!("Liaisons rotatives : {}", d.rotatable_bonds);
        println!("Cycles (aromatiques) : {} ({})", d.rings, d.aromatic_rings);
        println!("TPSA             : {:.1} Å²", d.tpsa);
        println!("logP             : {:.2}", d.logp);
        println!("Dipôle           : {:.2} D", d.dipole_debye);
        println!("Violations Lipinski : {}", d.lipinski_violations);
        let s = smiles::to_smiles(m);
        println!("SMILES           : {}", if s.is_empty() { "(indisponible)".into() } else { s });
        if groups.is_empty() {
            println!("Groupes fonctionnels : aucun détecté");
        } else {
            println!("Groupes fonctionnels :");
            for g in &groups {
                println!("  - {} (atomes {:?})", g.kind.label_fr(), g.atoms.iter().map(|a| a + 1).collect::<Vec<_>>());
            }
        }
    }
    if o.json {
        println!("{}", serde_json::to_string_pretty(&js).map_err(|e| e.to_string())?);
    }
    Ok(())
}

fn cmd_convert(o: &Opts) -> Result<(), String> {
    let arg = o.positional.first().ok_or("usage : structura-cli convert <entrée> --to smiles|mol|mrv")?;
    let to = o.to.as_deref().ok_or("option --to <smiles|mol|mrv> requise")?;
    let mut mols = load_mols(arg)?;
    let out = match to {
        "smiles" | "smi" => {
            let lines: Vec<String> = mols
                .iter()
                .map(|m| {
                    let s = smiles::to_smiles(m);
                    if m.name.is_empty() {
                        s
                    } else {
                        format!("{s} {}", m.name)
                    }
                })
                .collect();
            lines.join("\n") + "\n"
        }
        "mol" | "sdf" => {
            for m in &mut mols {
                if !m.has_coords() {
                    layout::compute_2d_coords(m);
                }
            }
            mols.iter().map(molfile::write_molfile).collect::<Vec<_>>().join("$$$$\n")
        }
        "mrv" => {
            for m in &mut mols {
                if !m.has_coords() {
                    layout::compute_2d_coords(m);
                }
            }
            mrv::write_mrv(&mols)
        }
        other => return Err(format!("format de sortie inconnu : {other} (smiles, mol ou mrv)")),
    };
    if out.trim().is_empty() {
        return Err(format!("la conversion vers {to} n'est pas encore disponible"));
    }
    print!("{out}");
    Ok(())
}

fn cmd_balance(o: &Opts) -> Result<(), String> {
    let src = o.positional.first().ok_or("usage : structura-cli balance \"Fe + O2 -> Fe2O3\"")?;
    let mut eq = parse_equation(src).map_err(|e| format!("équation illisible : {e}"))?;
    eq.balance().map_err(|e| format!("équilibrage impossible : {e}"))?;
    if o.json {
        println!(
            "{}",
            serde_json::to_string_pretty(&json!({
                "mhchem": eq.to_mhchem(),
                "unicode": eq.to_unicode(),
                "latex": eq.to_latex(),
                "balanced": eq.is_balanced(),
            }))
            .map_err(|e| e.to_string())?
        );
    } else {
        println!("{}", eq.to_mhchem());
        println!("{}", eq.to_unicode());
        println!("{}", if eq.is_balanced() { "équilibrée" } else { "non équilibrée" });
    }
    Ok(())
}

fn cmd_predict(o: &Opts) -> Result<(), String> {
    if o.positional.is_empty() {
        return Err("usage : structura-cli predict <smiles> <smiles>...".into());
    }
    let mut mols = Vec::new();
    for a in &o.positional {
        mols.extend(load_mols(a)?);
    }
    let mut env = Environment::default();
    env.lang = cli_lang();
    if let Some(p) = o.ph {
        env.ph = p;
    }
    if let Some(t) = o.temp {
        env.temperature_k = t;
    }
    env.enzymes = o.enzymes.clone();
    let mut outs = predict(&mols, &env);
    outs.sort_by(|a, b| b.probability.partial_cmp(&a.probability).unwrap_or(std::cmp::Ordering::Equal));
    if o.json {
        println!("{}", serde_json::to_string_pretty(&outs).map_err(|e| e.to_string())?);
        return Ok(());
    }
    if outs.is_empty() {
        println!("Aucune réaction plausible trouvée.");
        return Ok(());
    }
    for r in &outs {
        println!(
            "{:5.1} %  {}  ΔG = {:+.1} kJ/mol  Ea = {:.1} kJ/mol  k = {:.2e} s⁻¹  Keq = {:.2e}{}",
            r.probability * 100.0,
            r.rule_name,
            r.delta_g_kj,
            r.activation_kj,
            r.rate_constant,
            r.k_eq,
            if r.catalyzed { "  [catalysée]" } else { "" }
        );
        println!("         {}", r.equation);
    }
    Ok(())
}
