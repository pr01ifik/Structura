//! ChEBI 2.0 public REST API (the old SOAP/`chebi/webServices` is retired):
//! `GET https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term={q}&size=N`
//! The Elasticsearch hits already contain name, formula, mass, SMILES, InChIKey
//! and definition, so no second request is needed.
//! (`/public/compound/{id}/` also works and gives synonyms; not used.)
use crate::http::{encode, get};
use crate::{Hit, NetError, Source};
use serde_json::Value;

pub(crate) fn search_url(query: &str, limit: usize) -> String {
    format!(
        "https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term={}&size={}",
        encode(query),
        limit
    )
}

pub(crate) fn parse_search(json: &str) -> Result<Vec<Hit>, NetError> {
    let v: Value = serde_json::from_str(json).map_err(|e| NetError::Parse(e.to_string()))?;
    let arr = v["results"]
        .as_array()
        .ok_or_else(|| NetError::Parse("missing results".into()))?;
    let s = |x: &Value| x.as_str().filter(|s| !s.is_empty()).map(String::from);
    let mut out = Vec::new();
    for r in arr {
        let m = &r["_source"];
        let Some(id) = s(&m["chebi_accession"]) else { continue };
        let name = s(&m["name"]).unwrap_or_else(|| id.clone());
        out.push(Hit {
            source: Source::ChEBI,
            url: format!("https://www.ebi.ac.uk/chebi/searchId.do?chebiId={id}"),
            id,
            name,
            formula: s(&m["formula"]),
            mass: m["mass"].as_f64().or_else(|| m["mass"].as_str().and_then(|x| x.parse().ok())),
            smiles: s(&m["smiles"]),
            iupac: None,
            inchikey: s(&m["inchikey"]),
            synonyms: vec![],
            description: s(&m["definition"]),
        });
    }
    Ok(out)
}

pub fn search_chebi(query: &str, limit: usize) -> Result<Vec<Hit>, NetError> {
    if query.trim().is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    parse_search(&get(&search_url(query.trim(), limit))?)
}
