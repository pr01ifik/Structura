//! Live network tests: `cargo test -p structura-net -- --ignored`
use structura_net::*;

const ASPIRIN: &str = "CC(=O)OC1=CC=CC=C1C(=O)O";

#[test]
#[ignore]
fn caffeine_on_all_sources() {
    for (src, id_prefix) in [(Source::PubChem, "CID"), (Source::ChEMBL, "CHEMBL"), (Source::ChEBI, "CHEBI:")] {
        let hits = search("caffeine", &[src], 5).unwrap();
        assert!(!hits.is_empty(), "{src:?}");
        assert!(hits[0].id.starts_with(id_prefix));
        assert!(hits.iter().any(|h| h.formula.as_deref() == Some("C8H10N4O2")), "{src:?}");
        assert!(hits[0].smiles.is_some());
    }
    let merged = search("caffeine", &Source::ALL, 3).unwrap();
    assert_eq!(merged[0].source, Source::PubChem);
    assert!(!merged[0].synonyms.is_empty());
    assert!(merged[0].description.is_some());
}

#[test]
#[ignore]
fn formula_similarity_substructure_autocomplete() {
    let h = search_by_formula("C8H10N4O2", 5).unwrap();
    assert!(h.iter().all(|x| x.formula.as_deref() == Some("C8H10N4O2")));
    let s = similar_to(ASPIRIN, 90, 5).unwrap();
    assert!(!s.is_empty());
    let sub = substructure("c1ccccc1C#N", 5).unwrap();
    assert!(!sub.is_empty());
    let ac = autocomplete("caff", 5).unwrap();
    assert!(ac.iter().any(|x| x == "caffeine"));
    assert!(matches!(search_pubchem("zzzqqxxnotamolecule", 3), Err(NetError::NotFound)));
}

#[test]
#[ignore]
fn fetch_caffeine() {
    let hit = search_pubchem("caffeine", 1).unwrap().remove(0);
    let m = fetch_molecule(&hit).unwrap();
    assert_eq!(m.name, "Caffeine");
    assert_eq!(m.formula(), "C8H10N4O2");
    assert!(m.has_coords());
    let chebi = search_chebi("caffeine", 1).unwrap().remove(0);
    let m2 = fetch_molecule(&chebi).unwrap();
    assert_eq!(m2.formula(), "C8H10N4O2");
    let sdf = fetch_3d_sdf(2519).unwrap();
    assert!(sdf.contains("V2000"));
}
