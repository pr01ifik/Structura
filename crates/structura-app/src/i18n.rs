//! Internationalisation : anglais, français, espagnol (changement à chaud).
//!
//! Les clés des tables sont les textes français d'origine ; `tr` renvoie le texte
//! d'origine si aucune traduction n'existe. Les libellés de domaine (groupes
//! fonctionnels, interactions, catégories de briques, règles de réaction, éléments)
//! passent par des tables dédiées.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU8, Ordering};
use std::sync::OnceLock;

use structura_sim::{GroupKind, InteractionKind};

pub use structura_core::Lang;

static CURRENT: AtomicU8 = AtomicU8::new(0);

pub fn set(l: Lang) {
    CURRENT.store(match l { Lang::En => 0, Lang::Fr => 1, Lang::Es => 2 }, Ordering::Relaxed);
}

pub fn get() -> Lang {
    match CURRENT.load(Ordering::Relaxed) {
        1 => Lang::Fr,
        2 => Lang::Es,
        _ => Lang::En,
    }
}

/// Langue du système (LC_ALL, LC_MESSAGES, LANG, LANGUAGE), anglais par défaut.
pub fn detect() -> Lang {
    for var in ["LC_ALL", "LC_MESSAGES", "LANGUAGE", "LANG"] {
        if let Ok(v) = std::env::var(var) {
            if !v.trim().is_empty() && v != "C" && v != "POSIX" {
                return Lang::from_locale(&v);
            }
        }
    }
    Lang::En
}

fn table() -> &'static HashMap<&'static str, (&'static str, &'static str)> {
    static T: OnceLock<HashMap<&'static str, (&'static str, &'static str)>> = OnceLock::new();
    T.get_or_init(|| TABLE.iter().map(|(fr, en, es)| (*fr, (*en, *es))).collect())
}

/// Traduit un texte (clé = texte français).
pub fn tr(s: &'static str) -> &'static str {
    match get() {
        Lang::Fr => s,
        l => table().get(s).map(|(en, es)| if l == Lang::En { *en } else { *es }).unwrap_or(s),
    }
}

/// Comme `tr` pour une chaîne non statique.
pub fn tr_dyn(s: &str) -> String {
    match get() {
        Lang::Fr => s.to_string(),
        l => table().get(s).map(|(en, es)| if l == Lang::En { *en } else { *es }).unwrap_or(s).to_string(),
    }
}

/// Traduit puis remplace les `{nom}` par les valeurs.
pub fn trn(s: &'static str, args: &[(&str, String)]) -> String {
    let mut out = tr(s).to_string();
    for (k, v) in args {
        out = out.replace(&format!("{{{k}}}"), v);
    }
    out
}

pub fn group_label(k: GroupKind) -> &'static str {
    k.label(get())
}

pub fn interaction_label(k: InteractionKind) -> &'static str {
    k.label(get())
}

/// Catégorie de brique (clé : texte français de la bibliothèque).
pub fn category(c: &str) -> String {
    let (en, es) = match c {
        "Sucres" => ("Sugars", "Azúcares"),
        "Acides aminés" => ("Amino acids", "Aminoácidos"),
        "Bases azotées" => ("Nucleobases", "Bases nitrogenadas"),
        "Nucléotides" => ("Nucleotides", "Nucleótidos"),
        "Phosphates" => ("Phosphates", "Fosfatos"),
        "Lipides" => ("Lipids", "Lípidos"),
        "Groupes fonctionnels" => ("Functional groups", "Grupos funcionales"),
        _ => return c.to_string(),
    };
    match get() {
        Lang::Fr => c.to_string(),
        Lang::En => en.to_string(),
        Lang::Es => es.to_string(),
    }
}

/// Catégorie du catalogue (clé technique).
pub fn catalog_category(k: &str) -> String {
    let (fr, en, es) = match k {
        "sugars" => ("Sucres", "Sugars", "Azúcares"),
        "metabolism" => ("Métabolisme", "Metabolism", "Metabolismo"),
        "amino_acids" => ("Acides aminés", "Amino acids", "Aminoácidos"),
        "nucleotides" => ("Nucléotides", "Nucleotides", "Nucleótidos"),
        "vitamins" => ("Vitamines", "Vitamins", "Vitaminas"),
        "neurotransmitters_hormones" => ("Neurotransmetteurs & hormones", "Neurotransmitters & hormones", "Neurotransmisores y hormonas"),
        "lipids" => ("Lipides", "Lipids", "Lípidos"),
        "drugs" => ("Médicaments", "Drugs", "Fármacos"),
        "natural_products" => ("Produits naturels", "Natural products", "Productos naturales"),
        "solvents_reagents" => ("Solvants & réactifs", "Solvents & reagents", "Disolventes y reactivos"),
        "inorganic" => ("Inorganique", "Inorganic", "Inorgánico"),
        _ => return k.to_string(),
    };
    match get() {
        Lang::Fr => fr.to_string(),
        Lang::En => en.to_string(),
        Lang::Es => es.to_string(),
    }
}

pub fn category_short(k: &str) -> String {
    catalog_category(k)
}

const WORDS: &[(&str, &str, &str)] = &[
    ("Acide aspartique", "Aspartic acid", "Ácido aspártico"),
    ("Acide glutamique", "Glutamic acid", "Ácido glutámico"),
    ("Acide palmitique", "Palmitic acid", "Ácido palmítico"),
    ("Cystéine", "Cysteine", "Cisteína"),
    ("Méthionine", "Methionine", "Metionina"),
    ("Phénylalanine", "Phenylalanine", "Fenilalanina"),
    ("Sérine", "Serine", "Serina"),
    ("Thréonine", "Threonine", "Treonina"),
    ("Tryptophane", "Tryptophan", "Triptófano"),
    ("Adénine", "Adenine", "Adenina"),
    ("Désoxy", "Deoxy", "Desoxi"),
    ("Glycérol", "Glycerol", "Glicerol"),
    ("Uracile", "Uracil", "Uracilo"),
    ("Amine", "Amine", "Amina"),
    ("Carbonyle", "Carbonyl", "Carbonilo"),
    ("Carboxyle", "Carboxyl", "Carboxilo"),
    ("Éthyle", "Ethyl", "Etilo"),
    ("Hydroxyle", "Hydroxyl", "Hidroxilo"),
    ("Méthyle", "Methyl", "Metilo"),
    ("Phényle", "Phenyl", "Fenilo"),
    ("Thiol", "Thiol", "Tiol"),
    ("Isomérase", "Isomerase", "Isomerasa"),
    ("isomérase", "isomerase", "isomerasa"),
    ("Hydrolyse", "Hydrolysis", "Hidrólisis"),
    ("hydrolyse", "hydrolysis", "hidrólisis"),
    ("Condensation", "Condensation", "Condensación"),
    ("Phosphorylation", "Phosphorylation", "Fosforilación"),
    ("Déshydrogénase", "Dehydrogenase", "Deshidrogenasa"),
    ("déshydrogénase", "dehydrogenase", "deshidrogenasa"),
    ("glycéraldéhyde", "glyceraldehyde", "gliceraldehído"),
    ("glucose", "glucose", "glucosa"),
    ("fructose", "fructose", "fructosa"),
    ("phosphate", "phosphate", "fosfato"),
    ("Phospho", "Phospho", "Fosfo"),
    ("par l'ATP", "by ATP", "por el ATP"),
    ("Étape", "Step", "Paso"),
];

/// Nom de brique / de règle / d'espèce : traduction par dictionnaire de termes.
pub fn domain_text(s: &str) -> String {
    let l = get();
    if l == Lang::Fr {
        return s.to_string();
    }
    let mut out = s.to_string();
    for (fr, en, es) in WORDS {
        if out.contains(fr) {
            out = out.replace(fr, if l == Lang::En { en } else { es });
        }
    }
    out
}

/// Nom d'une règle de réaction (clé : identifiant), repli : dictionnaire.
pub fn rule_name(id: &str, fr: &str) -> String {
    let l = get();
    let (en, es) = match id {
        "glc_hexokinase" => ("Hexokinase: glucose + ATP → glucose-6-phosphate + ADP", "Hexoquinasa: glucosa + ATP → glucosa-6-fosfato + ADP"),
        "fru_hexokinase" => ("Hexokinase / fructokinase: fructose + ATP → fructose-6-phosphate + ADP", "Hexoquinasa / fructoquinasa: fructosa + ATP → fructosa-6-fosfato + ADP"),
        "pgm_g1p_g6p" => ("Phosphoglucomutase: glucose-1-phosphate ⇌ glucose-6-phosphate", "Fosfoglucomutasa: glucosa-1-fosfato ⇌ glucosa-6-fosfato"),
        "pgi_g6p_f6p" => ("Phosphoglucose isomerase: glucose-6-phosphate ⇌ fructose-6-phosphate", "Fosfoglucosa isomerasa: glucosa-6-fosfato ⇌ fructosa-6-fosfato"),
        "pfk1_f6p_f16bp" => ("Phosphofructokinase-1: fructose-6-phosphate + ATP → fructose-1,6-bisphosphate + ADP", "Fosfofructoquinasa-1: fructosa-6-fosfato + ATP → fructosa-1,6-bisfosfato + ADP"),
        "aldolase_f16bp" => ("Aldolase: fructose-1,6-bisphosphate ⇌ DHAP + glyceraldehyde-3-phosphate", "Aldolasa: fructosa-1,6-bisfosfato ⇌ DHAP + gliceraldehído-3-fosfato"),
        "tpi_dhap_gap" => ("Triose phosphate isomerase: DHAP ⇌ glyceraldehyde-3-phosphate", "Triosa fosfato isomerasa: DHAP ⇌ gliceraldehído-3-fosfato"),
        _ => return domain_text(fr),
    };
    match l {
        Lang::Fr => fr.to_string(),
        Lang::En => en.to_string(),
        Lang::Es => es.to_string(),
    }
}

const ES_ELEMENTS: &str = "H:Hidrógeno,He:Helio,Li:Litio,Be:Berilio,B:Boro,C:Carbono,N:Nitrógeno,O:Oxígeno,F:Flúor,Ne:Neón,Na:Sodio,Mg:Magnesio,Al:Aluminio,Si:Silicio,P:Fósforo,S:Azufre,Cl:Cloro,Ar:Argón,K:Potasio,Ca:Calcio,Sc:Escandio,Ti:Titanio,V:Vanadio,Cr:Cromo,Mn:Manganeso,Fe:Hierro,Co:Cobalto,Ni:Níquel,Cu:Cobre,Zn:Zinc,Ga:Galio,Ge:Germanio,As:Arsénico,Se:Selenio,Br:Bromo,Kr:Kriptón,Rb:Rubidio,Sr:Estroncio,Y:Itrio,Zr:Circonio,Nb:Niobio,Mo:Molibdeno,Tc:Tecnecio,Ru:Rutenio,Rh:Rodio,Pd:Paladio,Ag:Plata,Cd:Cadmio,In:Indio,Sn:Estaño,Sb:Antimonio,Te:Telurio,I:Yodo,Xe:Xenón,Cs:Cesio,Ba:Bario,La:Lantano,Ce:Cerio,Pr:Praseodimio,Nd:Neodimio,Pm:Prometio,Sm:Samario,Eu:Europio,Gd:Gadolinio,Tb:Terbio,Dy:Disprosio,Ho:Holmio,Er:Erbio,Tm:Tulio,Yb:Iterbio,Lu:Lutecio,Hf:Hafnio,Ta:Tántalo,W:Wolframio,Re:Renio,Os:Osmio,Ir:Iridio,Pt:Platino,Au:Oro,Hg:Mercurio,Tl:Talio,Pb:Plomo,Bi:Bismuto,Po:Polonio,At:Astato,Rn:Radón,Fr:Francio,Ra:Radio,Ac:Actinio,Th:Torio,Pa:Protactinio,U:Uranio,Np:Neptunio,Pu:Plutonio,Am:Americio,Cm:Curio,Bk:Berkelio,Cf:Californio,Es:Einstenio,Fm:Fermio,Md:Mendelevio,No:Nobelio,Lr:Lawrencio,Rf:Rutherfordio,Db:Dubnio,Sg:Seaborgio,Bh:Bohrio,Hs:Hasio,Mt:Meitnerio,Ds:Darmstatio,Rg:Roentgenio,Cn:Copernicio,Nh:Nihonio,Fl:Flerovio,Mc:Moscovio,Lv:Livermorio,Ts:Téneso,Og:Oganesón";

/// Nom d'un élément dans la langue courante.
pub fn element_name(e: &structura_core::ElementData) -> String {
    match get() {
        Lang::Fr => e.name_fr.to_string(),
        Lang::En => e.name.to_string(),
        Lang::Es => ES_ELEMENTS
            .split(',')
            .find_map(|p| p.split_once(':').filter(|(s, _)| *s == e.symbol).map(|(_, n)| n.to_string()))
            .unwrap_or_else(|| e.name.to_string()),
    }
}

include!("i18n_table.rs");
