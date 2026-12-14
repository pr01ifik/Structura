//! Structura core: molecular graph, periodic table, Lego bricks, file formats.

pub mod brick;
pub mod elements;
pub mod geom3d;
pub mod i18n;
pub mod io;
pub mod library;
pub mod molecule;
pub mod rings;

pub use brick::{Assembly, Brick, Port, PortKind, SnapResult};
pub use elements::{by_symbol, element, ElementData};
pub use molecule::{Atom, AtomId, Bond, BondId, BondOrder, BondStereo, Molecule, Vec2};
pub use i18n::Lang;
pub mod smarts;
pub mod smirks;
pub mod valence;
