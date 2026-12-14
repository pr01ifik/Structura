//! File formats. Each submodule is self-contained.
//!
//! Marvin JS / MarvinSketch can export MRV (XML), MOL/SDF and SMILES: all three are
//! supported, so drawings made in Marvin JS (or Ketcher, ChemDraw, JSME...) can be
//! imported into Structura.

pub mod layout;
pub mod molfile;
pub mod mrv;
pub mod smiles;

use crate::molecule::Molecule;

#[derive(Debug, Clone, PartialEq, thiserror::Error)]
pub enum FormatError {
    #[error("parse error at {pos}: {msg}")]
    Parse { pos: usize, msg: String },
    #[error("unsupported: {0}")]
    Unsupported(String),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Smiles,
    Molfile,
    Sdf,
    Mrv,
}

/// Guess the format of a text blob (file contents or clipboard).
pub fn detect_format(text: &str) -> Format {
    let t = text.trim_start();
    if t.starts_with("<?xml") || t.starts_with("<cml") || t.starts_with("<MDocument") {
        Format::Mrv
    } else if t.contains("$$$$") {
        Format::Sdf
    } else if t.contains("V2000") || t.contains("V3000") || t.contains("M  END") {
        Format::Molfile
    } else {
        Format::Smiles
    }
}

/// Import any supported text: auto-detects format, computes 2D coordinates if missing.
pub fn import_auto(text: &str) -> Result<Vec<Molecule>, FormatError> {
    let mut mols = match detect_format(text) {
        Format::Mrv => mrv::parse_mrv(text)?,
        Format::Sdf => molfile::parse_sdf(text)?,
        Format::Molfile => vec![molfile::parse_molfile(text)?],
        Format::Smiles => text
            .lines()
            .map(str::trim)
            .filter(|l| !l.is_empty() && !l.starts_with('#'))
            .map(|l| {
                let mut it = l.splitn(2, char::is_whitespace);
                let smi = it.next().unwrap_or("");
                let mut m = smiles::parse_smiles(smi)?;
                if let Some(name) = it.next() {
                    m.name = name.trim().to_string();
                }
                Ok(m)
            })
            .collect::<Result<Vec<_>, FormatError>>()?,
    };
    for m in &mut mols {
        if !m.has_coords() {
            layout::compute_2d_coords(m);
        }
    }
    Ok(mols)
}
