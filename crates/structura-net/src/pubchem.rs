//! PubChem PUG REST client.
//!
//! Endpoints (base `https://pubchem.ncbi.nlm.nih.gov/rest/pug`):
//! - name -> CIDs:   `GET /compound/name/{q}/cids/JSON`            (404 when unknown)
//! - properties:     `GET /compound/cid/{c1,c2}/property/Title,MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,IUPACName,InChIKey/JSON`
//! - synonyms:       `GET /compound/cid/{cid}/synonyms/JSON`
//! - description:    `GET /compound/cid/{cid}/description/JSON`
//! - formula:        `GET /compound/fastformula/{formula}/cids/JSON?MaxRecords=N`
//! - similarity:     `POST /compound/fastsimilarity_2d/smiles/cids/JSON?Threshold=T&MaxRecords=N`, body `smiles=...`
//! - substructure:   `POST /compound/fastsubstructure/smiles/cids/JSON?MaxRecords=N`, body `smiles=...`
//! - async results:  `GET /compound/listkey/{key}/cids/JSON?MaxRecords=N` (when the reply is `Waiting`)
//! - 2D / 3D SDF:    `GET /compound/cid/{cid}/record/SDF?record_type=2d|3d`
//! - by InChIKey:    `GET /compound/inchikey/{key}/record/SDF?record_type=2d`
//! - autocomplete:   `GET https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/{q}/json?limit=N`
use crate::http::{encode, get, post_form};
use crate::{Hit, NetError, Source};
use serde_json::Value;

const BASE: &str = "https://pubchem.ncbi.nlm.nih.gov/rest/pug";
const PROPS: &str = "Title,MolecularFormula,MolecularWeight,SMILES,ConnectivitySMILES,IUPACName,InChIKey";

pub(crate) fn autocomplete_url(query: &str, limit: usize) -> String {
    format!(
        "https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/{}/json?limit={}",
        encode(query),
        limit
    )
}

pub(crate) fn parse_autocomplete(json: &str) -> Result<Vec<String>, NetError> {
    let v: Value = serde_json::from_str(json).map_err(|e| NetError::Parse(e.to_string()))?;
    Ok(v["dictionary_terms"]["compound"]
        .as_array()
        .map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).collect())
        .unwrap_or_default())
}

pub fn autocomplete(query: &str, limit: usize) -> Result<Vec<String>, NetError> {
    if query.trim().is_empty() {
        return Ok(vec![]);
    }
    match get(&autocomplete_url(query.trim(), limit)) {
        Ok(t) => parse_autocomplete(&t),
        Err(NetError::NotFound) => Ok(vec![]),
        Err(e) => Err(e),
    }
}

pub(crate) fn parse_cids(json: &str) -> Result<Vec<u64>, NetError> {
    let v: Value = serde_json::from_str(json).map_err(|e| NetError::Parse(e.to_string()))?;
    if let Some(key) = v["Waiting"]["ListKey"].as_str() {
        return Err(NetError::Parse(format!("waiting:{key}")));
    }
    Ok(v["IdentifierList"]["CID"]
        .as_array()
        .map(|a| a.iter().filter_map(Value::as_u64).filter(|c| *c != 0).collect())
        .unwrap_or_default())
}

/// Parse a cid-list reply, polling the async ListKey when PubChem answers `Waiting`.
fn resolve_cids(mut body: String, limit: usize) -> Result<Vec<u64>, NetError> {
    for _ in 0..12 {
        match parse_cids(&body) {
            Err(NetError::Parse(m)) if m.starts_with("waiting:") => {
                let key = &m["waiting:".len()..];
                std::thread::sleep(std::time::Duration::from_millis(1000));
                body = get(&format!(
                    "{BASE}/compound/listkey/{}/cids/JSON?MaxRecords={limit}",
                    encode(key)
                ))?;
            }
            Ok(mut v) => {
                v.truncate(limit);
                return Ok(v);
            }
            Err(e) => return Err(e),
        }
    }
    Err(NetError::Network("PubChem search timed out".into()))
}

fn num_or_str(v: &Value) -> Option<f64> {
    v.as_f64().or_else(|| v.as_str().and_then(|s| s.trim().parse().ok()))
}

fn str_of(v: &Value) -> Option<String> {
    v.as_str().filter(|s| !s.is_empty()).map(String::from)
}

pub(crate) fn parse_properties(json: &str) -> Result<Vec<Hit>, NetError> {
    let v: Value = serde_json::from_str(json).map_err(|e| NetError::Parse(e.to_string()))?;
    let arr = v["PropertyTable"]["Properties"]
        .as_array()
        .ok_or_else(|| NetError::Parse("missing PropertyTable".into()))?;
    let mut out = Vec::new();
    for p in arr {
        let Some(cid) = p["CID"].as_u64() else { continue };
        let smiles = ["SMILES", "ConnectivitySMILES", "IsomericSMILES", "CanonicalSMILES"]
            .iter()
            .find_map(|k| str_of(&p[*k]));
        let iupac = str_of(&p["IUPACName"]);
        let name = str_of(&p["Title"])
            .or_else(|| iupac.clone())
            .unwrap_or_else(|| format!("CID {cid}"));
        out.push(Hit {
            source: Source::PubChem,
            id: format!("CID {cid}"),
            name,
            formula: str_of(&p["MolecularFormula"]),
            mass: num_or_str(&p["MolecularWeight"]),
            smiles,
            iupac,
            inchikey: str_of(&p["InChIKey"]),
            synonyms: vec![],
            description: None,
            url: format!("https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"),
        });
    }
    Ok(out)
}

pub(crate) fn parse_synonyms(json: &str, max: usize) -> Vec<String> {
    let v: Value = serde_json::from_str(json).unwrap_or(Value::Null);
    v["InformationList"]["Information"][0]["Synonym"]
        .as_array()
        .map(|a| a.iter().filter_map(|x| x.as_str().map(String::from)).take(max).collect())
        .unwrap_or_default()
}

pub(crate) fn parse_description(json: &str) -> Option<String> {
    let v: Value = serde_json::from_str(json).ok()?;
    v["InformationList"]["Information"]
        .as_array()?
        .iter()
        .find_map(|i| str_of(&i["Description"]))
}

/// Fetch property records for CIDs, preserving the order of `cids`.
fn hits_for_cids(cids: &[u64]) -> Result<Vec<Hit>, NetError> {
    if cids.is_empty() {
        return Ok(vec![]);
    }
    let list: Vec<String> = cids.iter().map(u64::to_string).collect();
    let body = get(&format!("{BASE}/compound/cid/{}/property/{PROPS}/JSON", list.join(",")))?;
    let mut hits = parse_properties(&body)?;
    hits.sort_by_key(|h| {
        let cid: u64 = h.id.trim_start_matches("CID ").parse().unwrap_or(0);
        cids.iter().position(|c| *c == cid).unwrap_or(usize::MAX)
    });
    Ok(hits)
}

fn cid_of(hit: &Hit) -> Option<u64> {
    hit.id.trim_start_matches("CID ").trim().parse().ok()
}

fn enrich(hit: &mut Hit) {
    if let Some(cid) = cid_of(hit) {
        if let Ok(t) = get(&format!("{BASE}/compound/cid/{cid}/synonyms/JSON")) {
            hit.synonyms = parse_synonyms(&t, 10);
        }
        if let Ok(t) = get(&format!("{BASE}/compound/cid/{cid}/description/JSON")) {
            hit.description = parse_description(&t);
        }
    }
}

pub fn search_pubchem(query: &str, limit: usize) -> Result<Vec<Hit>, NetError> {
    let q = query.trim();
    if q.is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    let url = |q: &str| format!("{BASE}/compound/name/{}/cids/JSON", encode(q));
    let cids = match get(&url(q)) {
        Ok(b) => resolve_cids(b, limit)?,
        Err(NetError::NotFound) => {
            // Fall back to an autocomplete suggestion that extends the query
            // (partial names); the service is fuzzy, so unrelated terms are ignored.
            let sug = autocomplete(q, 5)?;
            let ql = q.to_lowercase();
            let first = sug
                .iter()
                .find(|s| s.to_lowercase().starts_with(&ql))
                .ok_or(NetError::NotFound)?;
            resolve_cids(get(&url(first))?, limit)?
        }
        Err(e) => return Err(e),
    };
    let mut hits = hits_for_cids(&cids)?;
    // Synonyms + description cost two requests each: only for the top hit.
    if let Some(h) = hits.first_mut() {
        enrich(h);
    }
    if hits.is_empty() {
        return Err(NetError::NotFound);
    }
    Ok(hits)
}

pub fn search_by_formula(formula: &str, limit: usize) -> Result<Vec<Hit>, NetError> {
    let f = formula.trim();
    if f.is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    let body = get(&format!(
        "{BASE}/compound/fastformula/{}/cids/JSON?MaxRecords={limit}",
        encode(f)
    ))?;
    hits_for_cids(&resolve_cids(body, limit)?)
}

pub fn similar_to(smiles: &str, threshold: u8, limit: usize) -> Result<Vec<Hit>, NetError> {
    if smiles.trim().is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    let t = threshold.clamp(1, 100);
    let body = post_form(
        &format!("{BASE}/compound/fastsimilarity_2d/smiles/cids/JSON?Threshold={t}&MaxRecords={limit}"),
        "smiles",
        smiles.trim(),
    )?;
    hits_for_cids(&resolve_cids(body, limit)?)
}

pub fn substructure(smiles: &str, limit: usize) -> Result<Vec<Hit>, NetError> {
    if smiles.trim().is_empty() || limit == 0 {
        return Ok(vec![]);
    }
    let body = post_form(
        &format!("{BASE}/compound/fastsubstructure/smiles/cids/JSON?MaxRecords={limit}"),
        "smiles",
        smiles.trim(),
    )?;
    hits_for_cids(&resolve_cids(body, limit)?)
}

/// 2D SDF for a CID (keeps PubChem's drawing coordinates).
pub(crate) fn sdf_2d(cid: u64) -> Result<String, NetError> {
    get(&format!("{BASE}/compound/cid/{cid}/record/SDF?record_type=2d"))
}

pub(crate) fn sdf_2d_by_inchikey(key: &str) -> Result<String, NetError> {
    get(&format!(
        "{BASE}/compound/inchikey/{}/record/SDF?record_type=2d",
        encode(key)
    ))
}

pub fn fetch_3d_sdf(cid: u64) -> Result<String, NetError> {
    get(&format!("{BASE}/compound/cid/{cid}/record/SDF?record_type=3d"))
}

pub(crate) fn cid_from_hit(hit: &Hit) -> Option<u64> {
    cid_of(hit)
}
