//! Thin helpers over the core SMILES parser (`structura_core::io::smiles`).
//! (Kept as a module for API stability; the former duplicate parser was removed.)

use structura_core::{io::smiles::parse_smiles, Molecule};

/// Parse a SMILES string with the core parser.
pub fn parse(s: &str) -> Result<Molecule, String> {
    parse_smiles(s).map_err(|e| e.to_string())
}

/// Parse, returning `None` on error.
pub fn parse_any(s: &str) -> Option<Molecule> {
    parse_smiles(s).ok()
}

/// Like [`parse_any`], also sets the molecule name.
pub fn named(s: &str, name: &str) -> Option<Molecule> {
    parse_any(s).map(|mut m| {
        m.name = name.to_string();
        m
    })
}
