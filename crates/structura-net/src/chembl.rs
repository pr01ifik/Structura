//! ChEMBL REST: `GET https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={q}&limit=N`
use crate::http::{encode, get};
use crate::{Hit, NetError, Source};
use serde_json::Value;

pub(crate) fn search_url(query: &str, limit: usize) -> String {
    format!(
        "https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?q={}&limit={}",
        encode(query),
        limit
    )
}

pub(crate) fn parse_search(json: &str) -> Result<Vec<Hit>, NetError> {
    let v: Value = serde_json::from_str(json).map_err(|e| NetError::Parse(e.to_string()))?;
    let arr = v["molecules"]
        .as_array()
        .ok_or_else(|| NetError::Parse("missing molecules".into()))?;
    let s = |x: &Value| x.as_str().filter(|s| !s.is_empty()).map(String::from);
    let mut out = Vec::new();
    for m in arr {
        let Some(id) = s(&m["molecule_chembl_id"]) else { continue };
        let name = s(&m["pref_name"]).unwrap_or_else(|| id.clone());
        let mass = m["molecule_properties"]["full_mwt"]
            .as_str()
            .and_then(|x| x.parse().ok())
            .or_else(|| m["molecule_properties"]["full_mwt"].as_f64());
        let synonyms = m["molecule_synonyms"]
            .as_array()
            .map(|a| {
                a.iter()
                    .filter_map(|x| s(&x["molecule_synonym"]))
                    .take(10)
                    .collect()
            })
            .unwrap_or_default();
        out.push(Hit {
            source: Source::ChEMBL,
            url: format!("https://www.ebi.ac.uk/chembl/compound_report_card/{id}/"),
            id,
            name,
            formula: s(&m["molecule_properties"]["full_molformula"]),
            mass,
            smiles: s(&m["molecule_structures"]["canonical_smiles"]),
            iupac: None,
            inchikey: s(&m["molecule_structures"]["standard_inchi_key"]),
            synonyms,
            description: None,
        });
    }
    Ok(out)
}

pub fn search_chembl(query: &str, limit: usize) -> Result<Vec<Hit>, NetError> {
    if query.trim().is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    parse_search(&get(&search_url(query.trim(), limit))?)
}
