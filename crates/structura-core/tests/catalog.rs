//! Every catalog entry must parse, be chemically valid and match PubChem's formula.
use structura_core::library::{catalog, catalog_categories, search_catalog};

#[test]
fn catalog_is_large_and_valid() {
    let cat = catalog();
    assert!(cat.len() >= 500, "catalog has only {} entries", cat.len());
    let mut problems = vec![];
    for e in cat {
        assert!(catalog_categories().contains(&e.category), "unknown category {}", e.category);
        match structura_core::io::smiles::parse_smiles(e.smiles) {
            Err(err) => problems.push(format!("{} (CID {}): parse error {err}", e.name, e.cid)),
            Ok(m) => {
                if m.formula() != normalize(e.formula) {
                    problems.push(format!("{} (CID {}): formula {} != PubChem {}", e.name, e.cid, m.formula(), e.formula));
                }
                let issues = m.valence_issues();
                if !issues.is_empty() {
                    problems.push(format!("{} (CID {}): valence {:?}", e.name, e.cid, issues));
                }
            }
        }
    }
    assert!(problems.is_empty(), "{} problems:\n{}", problems.len(), problems.join("\n"));
}

#[test]
fn catalog_search_works() {
    let r = search_catalog("caffeine");
    assert_eq!(r.first().map(|e| e.cid), Some(2519));
    assert!(!search_catalog("C8H10N4O2").is_empty());
}

/// PubChem writes multiple charges as "O7P2-4"; we write "O7P24-".
fn normalize(f: &str) -> String {
    let b = f.as_bytes();
    if let Some(i) = f.rfind(|c| c == '+' || c == '-') {
        let digits = &f[i + 1..];
        if !digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit()) && i > 0 && !b[i - 1].is_ascii_digit() {
            return format!("{}{}{}", &f[..i], digits, &f[i..i + 1]);
        }
        if !digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit()) {
            return format!("{}{}{}", &f[..i], digits, &f[i..i + 1]);
        }
    }
    f.to_string()
}
