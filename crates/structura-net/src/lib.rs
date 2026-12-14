//! Online molecule search for Structura: PubChem, ChEMBL and ChEBI.
//!
//! All functions are blocking (call them from a background thread). Requests use
//! a generic User-Agent, 15 s timeouts and a global limiter keeping PubChem
//! traffic under 5 requests per second.
mod chebi;
mod chembl;
mod http;
mod pubchem;

use structura_core::io::{layout, molfile, smiles};
use structura_core::{Lang, Molecule};

pub use chebi::search_chebi;
pub use chembl::search_chembl;
pub use pubchem::{
    autocomplete, fetch_3d_sdf, search_by_formula, search_pubchem, similar_to, substructure,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Source {
    PubChem,
    ChEMBL,
    ChEBI,
}

impl Source {
    pub const ALL: [Source; 3] = [Source::PubChem, Source::ChEMBL, Source::ChEBI];
    pub fn label(self) -> &'static str {
        match self {
            Source::PubChem => "PubChem",
            Source::ChEMBL => "ChEMBL",
            Source::ChEBI => "ChEBI",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub source: Source,
    /// "CID 2519", "CHEMBL25", "CHEBI:27732"
    pub id: String,
    pub name: String,
    pub formula: Option<String>,
    pub mass: Option<f64>,
    pub smiles: Option<String>,
    pub iupac: Option<String>,
    /// Extra field (not in the original spec): standard InChIKey, used for dedupe
    /// and for fetching PubChem coordinates of ChEMBL/ChEBI hits.
    pub inchikey: Option<String>,
    pub synonyms: Vec<String>,
    pub description: Option<String>,
    /// Human-readable page.
    pub url: String,
}

#[derive(Debug, Clone, PartialEq)]
pub enum NetError {
    Network(String),
    NotFound,
    Parse(String),
    RateLimited,
}

impl std::fmt::Display for NetError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&describe_error(self, Lang::En))
    }
}
impl std::error::Error for NetError {}

pub fn describe_error(e: &NetError, lang: Lang) -> String {
    match e {
        NetError::Network(m) => format!(
            "{}: {m}",
            lang.pick(
                "Network error",
                "Erreur réseau",
                "Error de red"
            )
        ),
        NetError::NotFound => lang
            .pick("No result found", "Aucun résultat trouvé", "No se encontraron resultados")
            .to_string(),
        NetError::Parse(m) => format!(
            "{}: {m}",
            lang.pick(
                "Unexpected server response",
                "Réponse inattendue du serveur",
                "Respuesta inesperada del servidor"
            )
        ),
        NetError::RateLimited => lang
            .pick(
                "Too many requests, please retry in a moment",
                "Trop de requêtes, réessayez dans un instant",
                "Demasiadas solicitudes, inténtelo de nuevo en un momento",
            )
            .to_string(),
    }
}

fn dedupe_key(h: &Hit) -> Option<String> {
    if let Some(k) = &h.inchikey {
        // First block = connectivity; merges stereo/isotope variants of the same skeleton
        // only when full keys match, so use the full key to stay conservative.
        return Some(format!("ik:{k}"));
    }
    h.smiles.as_ref().map(|s| format!("smi:{s}"))
}

pub(crate) fn merge_hits(lists: Vec<Vec<Hit>>) -> Vec<Hit> {
    let mut out: Vec<Hit> = Vec::new();
    for h in lists.into_iter().flatten() {
        let key = dedupe_key(&h);
        let dup = key
            .as_ref()
            .and_then(|k| out.iter().position(|o| dedupe_key(o).as_ref() == Some(k)));
        match dup {
            Some(i) => {
                let o = &mut out[i];
                o.formula = o.formula.take().or(h.formula);
                o.mass = o.mass.or(h.mass);
                o.smiles = o.smiles.take().or(h.smiles);
                o.iupac = o.iupac.take().or(h.iupac);
                o.inchikey = o.inchikey.take().or(h.inchikey);
                o.description = o.description.take().or(h.description);
                for s in h.synonyms {
                    if !o.synonyms.contains(&s) {
                        o.synonyms.push(s);
                    }
                }
            }
            None => out.push(h),
        }
    }
    out
}

/// Search several sources (sequentially, in the order given) and merge the results.
/// Fails only when every requested source fails; `NotFound` when all are empty/not found.
pub fn search(query: &str, sources: &[Source], limit: usize) -> Result<Vec<Hit>, NetError> {
    let mut lists = Vec::new();
    let mut last_err: Option<NetError> = None;
    let mut any_ok = false;
    for s in sources {
        let r = match s {
            Source::PubChem => search_pubchem(query, limit),
            Source::ChEMBL => search_chembl(query, limit),
            Source::ChEBI => search_chebi(query, limit),
        };
        match r {
            Ok(v) => {
                any_ok = true;
                lists.push(v);
            }
            Err(e) => last_err = Some(e),
        }
    }
    let merged = merge_hits(lists);
    if !merged.is_empty() {
        Ok(merged)
    } else if any_ok {
        Err(NetError::NotFound)
    } else {
        Err(last_err.unwrap_or(NetError::NotFound))
    }
}

fn from_smiles(hit: &Hit) -> Result<Molecule, NetError> {
    let s = hit.smiles.as_deref().ok_or(NetError::NotFound)?;
    let mut m = smiles::parse_smiles(s).map_err(|e| NetError::Parse(e.to_string()))?;
    layout::compute_2d_coords(&mut m);
    Ok(m)
}

fn from_sdf(sdf: &str) -> Result<Molecule, NetError> {
    molfile::parse_molfile(sdf).map_err(|e| NetError::Parse(e.to_string()))
}

/// Build a molecule for a hit, preferring PubChem 2D coordinates.
pub fn fetch_molecule(hit: &Hit) -> Result<Molecule, NetError> {
    let sdf = match hit.source {
        Source::PubChem => pubchem::cid_from_hit(hit).map(pubchem::sdf_2d),
        _ => hit.inchikey.as_deref().map(pubchem::sdf_2d_by_inchikey),
    };
    let mut mol = match sdf {
        Some(Ok(text)) => match from_sdf(&text) {
            Ok(m) if !m.atoms.is_empty() => m,
            _ => from_smiles(hit)?,
        },
        Some(Err(NetError::RateLimited)) => return Err(NetError::RateLimited),
        _ => from_smiles(hit)?,
    };
    mol.name = hit.name.clone();
    Ok(mol)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn errors_are_localized() {
        for l in Lang::ALL {
            assert!(!describe_error(&NetError::RateLimited, l).is_empty());
        }
        assert_ne!(
            describe_error(&NetError::NotFound, Lang::En),
            describe_error(&NetError::NotFound, Lang::Fr)
        );
    }

    #[test]
    fn status_mapping() {
        assert_eq!(http::status_error(404), NetError::NotFound);
        assert_eq!(http::status_error(400), NetError::NotFound);
        assert_eq!(http::status_error(503), NetError::RateLimited);
        assert_eq!(http::status_error(429), NetError::RateLimited);
        assert!(matches!(http::status_error(500), NetError::Network(_)));
    }

    #[test]
    fn encoding() {
        assert_eq!(http::encode("a b,c(d)#+/"), "a%20b%2Cc%28d%29%23%2B%2F");
        assert_eq!(http::encode("Aa0-_.~"), "Aa0-_.~");
        assert!(pubchem::autocomplete_url("caf fe", 5).contains("/caf%20fe/json?limit=5"));
        assert!(chembl::search_url("a&b", 3).contains("q=a%26b&limit=3"));
    }

    #[test]
    fn parse_all_fixtures_and_dedupe() {
        let props = pubchem::parse_properties(include_str!("../tests/fixtures/pubchem_props.json")).unwrap();
        assert_eq!(props.len(), 1);
        let p = &props[0];
        assert_eq!(p.id, "CID 2519");
        assert_eq!(p.name, "Caffeine");
        assert_eq!(p.formula.as_deref(), Some("C8H10N4O2"));
        assert!((p.mass.unwrap() - 194.19).abs() < 1e-6);
        assert!(p.smiles.is_some());
        assert_eq!(p.iupac.as_deref(), Some("1,3,7-trimethylpurine-2,6-dione"));

        let cl = chembl::parse_search(include_str!("../tests/fixtures/chembl_search.json")).unwrap();
        assert_eq!(cl[0].id, "CHEMBL113");
        assert_eq!(cl[0].formula.as_deref(), Some("C8H10N4O2"));
        assert_eq!(cl[1].name, "CHEMBL1"); // no pref_name, no structures
        assert!(cl[1].smiles.is_none());

        let cb = chebi::parse_search(include_str!("../tests/fixtures/chebi_search.json")).unwrap();
        assert_eq!(cb[0].id, "CHEBI:27732");
        assert_eq!(cb[0].inchikey, p.inchikey);

        let merged = merge_hits(vec![props, cl, cb]);
        // PubChem + ChEMBL + ChEBI caffeine collapse into one (same InChIKey); caffeine citrate and CHEMBL1 remain.
        let caf: Vec<_> = merged.iter().filter(|h| h.formula.as_deref() == Some("C8H10N4O2")).collect();
        assert_eq!(caf.len(), 1);
        assert_eq!(caf[0].source, Source::PubChem);
        assert!(caf[0].description.is_some()); // filled from ChEBI
        assert_eq!(merged.len(), 3);
    }

    #[test]
    fn parse_pubchem_misc() {
        assert_eq!(
            pubchem::parse_cids(include_str!("../tests/fixtures/pubchem_cids.json")).unwrap(),
            vec![2519]
        );
        assert_eq!(
            pubchem::parse_autocomplete(include_str!("../tests/fixtures/pubchem_autocomplete.json")).unwrap(),
            vec!["caffeine", "caffeic acid", "Ethyl caffeate"]
        );
        let syn = pubchem::parse_synonyms(include_str!("../tests/fixtures/pubchem_synonyms.json"), 10);
        assert_eq!(syn.len(), 10);
        assert_eq!(syn[0], "caffeine");
        let d = pubchem::parse_description(include_str!("../tests/fixtures/pubchem_description.json")).unwrap();
        assert!(d.starts_with("Caffeine is a trimethylxanthine"));
        assert!(matches!(
            pubchem::parse_cids(r#"{"Waiting":{"ListKey":"abc"}}"#),
            Err(NetError::Parse(m)) if m == "waiting:abc"
        ));
        assert!(pubchem::parse_properties("not json").is_err());
        // Old property names fall back.
        let h = pubchem::parse_properties(
            r#"{"PropertyTable":{"Properties":[{"CID":1,"IsomericSMILES":"CC","MolecularWeight":30.07}]}}"#,
        )
        .unwrap();
        assert_eq!(h[0].smiles.as_deref(), Some("CC"));
        assert_eq!(h[0].name, "CID 1");
    }
}
