//! Periodic table data: all elements Z = 1..=118, indexed so that `ELEMENTS[z].z == z`.
//!
//! Sources: standard atomic weights (IUPAC), Pauling electronegativities, covalent radii
//! (Cordero et al. 2008), van der Waals radii (Bondi 1964 where tabulated, otherwise 2.0 A),
//! Jmol CPK colours. Index 0 is a dummy "attachment point" element.

#[derive(Debug, Clone, PartialEq)]
pub struct ElementData {
    pub z: u8,
    pub symbol: &'static str,
    pub name: &'static str,
    /// French name (UI is in French).
    pub name_fr: &'static str,
    /// Standard atomic weight, g/mol.
    pub mass: f64,
    /// Pauling electronegativity (0.0 if unknown).
    pub electronegativity: f64,
    /// Default valences, ascending (e.g. S = [2, 4, 6]). Empty = no implicit H.
    pub valences: &'static [u8],
    /// IUPAC group 1..18 (0 for lanthanides/actinides/dummy).
    pub group: u8,
    pub period: u8,
    /// Single-bond covalent radius, Å.
    pub covalent_radius: f64,
    /// Van der Waals radius, Å.
    pub vdw_radius: f64,
    /// CPK / Jmol color.
    pub cpk: [u8; 3],
}

const DUMMY: ElementData = ElementData {
    z: 0, symbol: "*", name: "Dummy", name_fr: "Attache", mass: 0.0, electronegativity: 0.0,
    valences: &[], group: 0, period: 0, covalent_radius: 0.7, vdw_radius: 1.5, cpk: [255, 20, 147],
};

/// Index = atomic number. `ELEMENTS[z].z == z` for every z in 0..=118.
pub static ELEMENTS: &[ElementData] = &[
    DUMMY,
    ElementData { z: 1, symbol: "H", name: "Hydrogen", name_fr: "Hydrogène", mass: 1.008, electronegativity: 2.2, valences: &[1], group: 1, period: 1, covalent_radius: 0.31, vdw_radius: 1.2, cpk: [255, 255, 255] },
    ElementData { z: 2, symbol: "He", name: "Helium", name_fr: "Hélium", mass: 4.002602, electronegativity: 0.0, valences: &[], group: 18, period: 1, covalent_radius: 0.28, vdw_radius: 1.4, cpk: [217, 255, 255] },
    ElementData { z: 3, symbol: "Li", name: "Lithium", name_fr: "Lithium", mass: 6.94, electronegativity: 0.98, valences: &[1], group: 1, period: 2, covalent_radius: 1.28, vdw_radius: 1.82, cpk: [204, 128, 255] },
    ElementData { z: 4, symbol: "Be", name: "Beryllium", name_fr: "Béryllium", mass: 9.0122, electronegativity: 1.57, valences: &[2], group: 2, period: 2, covalent_radius: 0.96, vdw_radius: 1.53, cpk: [194, 255, 0] },
    ElementData { z: 5, symbol: "B", name: "Boron", name_fr: "Bore", mass: 10.81, electronegativity: 2.04, valences: &[3], group: 13, period: 2, covalent_radius: 0.84, vdw_radius: 1.92, cpk: [255, 181, 181] },
    ElementData { z: 6, symbol: "C", name: "Carbon", name_fr: "Carbone", mass: 12.011, electronegativity: 2.55, valences: &[4], group: 14, period: 2, covalent_radius: 0.76, vdw_radius: 1.7, cpk: [144, 144, 144] },
    ElementData { z: 7, symbol: "N", name: "Nitrogen", name_fr: "Azote", mass: 14.007, electronegativity: 3.04, valences: &[3, 5], group: 15, period: 2, covalent_radius: 0.71, vdw_radius: 1.55, cpk: [48, 80, 248] },
    ElementData { z: 8, symbol: "O", name: "Oxygen", name_fr: "Oxygène", mass: 15.999, electronegativity: 3.44, valences: &[2], group: 16, period: 2, covalent_radius: 0.66, vdw_radius: 1.52, cpk: [255, 13, 13] },
    ElementData { z: 9, symbol: "F", name: "Fluorine", name_fr: "Fluor", mass: 18.998403, electronegativity: 3.98, valences: &[1], group: 17, period: 2, covalent_radius: 0.57, vdw_radius: 1.47, cpk: [144, 224, 80] },
    ElementData { z: 10, symbol: "Ne", name: "Neon", name_fr: "Néon", mass: 20.1797, electronegativity: 0.0, valences: &[], group: 18, period: 2, covalent_radius: 0.58, vdw_radius: 1.54, cpk: [179, 227, 245] },
    ElementData { z: 11, symbol: "Na", name: "Sodium", name_fr: "Sodium", mass: 22.98977, electronegativity: 0.93, valences: &[1], group: 1, period: 3, covalent_radius: 1.66, vdw_radius: 2.27, cpk: [171, 92, 242] },
    ElementData { z: 12, symbol: "Mg", name: "Magnesium", name_fr: "Magnésium", mass: 24.305, electronegativity: 1.31, valences: &[2], group: 2, period: 3, covalent_radius: 1.41, vdw_radius: 1.73, cpk: [138, 255, 0] },
    ElementData { z: 13, symbol: "Al", name: "Aluminium", name_fr: "Aluminium", mass: 26.98154, electronegativity: 1.61, valences: &[3], group: 13, period: 3, covalent_radius: 1.21, vdw_radius: 1.84, cpk: [191, 166, 166] },
    ElementData { z: 14, symbol: "Si", name: "Silicon", name_fr: "Silicium", mass: 28.085, electronegativity: 1.9, valences: &[4], group: 14, period: 3, covalent_radius: 1.11, vdw_radius: 2.1, cpk: [240, 200, 160] },
    ElementData { z: 15, symbol: "P", name: "Phosphorus", name_fr: "Phosphore", mass: 30.97376, electronegativity: 2.19, valences: &[3, 5], group: 15, period: 3, covalent_radius: 1.07, vdw_radius: 1.8, cpk: [255, 128, 0] },
    ElementData { z: 16, symbol: "S", name: "Sulfur", name_fr: "Soufre", mass: 32.06, electronegativity: 2.58, valences: &[2, 4, 6], group: 16, period: 3, covalent_radius: 1.05, vdw_radius: 1.8, cpk: [255, 255, 48] },
    ElementData { z: 17, symbol: "Cl", name: "Chlorine", name_fr: "Chlore", mass: 35.45, electronegativity: 3.16, valences: &[1], group: 17, period: 3, covalent_radius: 1.02, vdw_radius: 1.75, cpk: [31, 240, 31] },
    ElementData { z: 18, symbol: "Ar", name: "Argon", name_fr: "Argon", mass: 39.95, electronegativity: 0.0, valences: &[], group: 18, period: 3, covalent_radius: 1.06, vdw_radius: 1.88, cpk: [128, 209, 227] },
    ElementData { z: 19, symbol: "K", name: "Potassium", name_fr: "Potassium", mass: 39.0983, electronegativity: 0.82, valences: &[1], group: 1, period: 4, covalent_radius: 2.03, vdw_radius: 2.75, cpk: [143, 64, 212] },
    ElementData { z: 20, symbol: "Ca", name: "Calcium", name_fr: "Calcium", mass: 40.078, electronegativity: 1.0, valences: &[2], group: 2, period: 4, covalent_radius: 1.76, vdw_radius: 2.31, cpk: [61, 255, 0] },
    ElementData { z: 21, symbol: "Sc", name: "Scandium", name_fr: "Scandium", mass: 44.95591, electronegativity: 1.36, valences: &[3], group: 3, period: 4, covalent_radius: 1.7, vdw_radius: 2.0, cpk: [230, 230, 230] },
    ElementData { z: 22, symbol: "Ti", name: "Titanium", name_fr: "Titane", mass: 47.867, electronegativity: 1.54, valences: &[2, 3, 4], group: 4, period: 4, covalent_radius: 1.6, vdw_radius: 2.0, cpk: [191, 194, 199] },
    ElementData { z: 23, symbol: "V", name: "Vanadium", name_fr: "Vanadium", mass: 50.9415, electronegativity: 1.63, valences: &[2, 3, 4, 5], group: 5, period: 4, covalent_radius: 1.53, vdw_radius: 2.0, cpk: [166, 166, 171] },
    ElementData { z: 24, symbol: "Cr", name: "Chromium", name_fr: "Chrome", mass: 51.9961, electronegativity: 1.66, valences: &[2, 3, 6], group: 6, period: 4, covalent_radius: 1.39, vdw_radius: 2.0, cpk: [138, 153, 199] },
    ElementData { z: 25, symbol: "Mn", name: "Manganese", name_fr: "Manganèse", mass: 54.93804, electronegativity: 1.55, valences: &[2, 3, 4, 6, 7], group: 7, period: 4, covalent_radius: 1.39, vdw_radius: 2.0, cpk: [156, 122, 199] },
    ElementData { z: 26, symbol: "Fe", name: "Iron", name_fr: "Fer", mass: 55.845, electronegativity: 1.83, valences: &[2, 3], group: 8, period: 4, covalent_radius: 1.32, vdw_radius: 2.0, cpk: [224, 102, 51] },
    ElementData { z: 27, symbol: "Co", name: "Cobalt", name_fr: "Cobalt", mass: 58.93319, electronegativity: 1.88, valences: &[2, 3], group: 9, period: 4, covalent_radius: 1.26, vdw_radius: 2.0, cpk: [240, 144, 160] },
    ElementData { z: 28, symbol: "Ni", name: "Nickel", name_fr: "Nickel", mass: 58.6934, electronegativity: 1.91, valences: &[2], group: 10, period: 4, covalent_radius: 1.24, vdw_radius: 1.63, cpk: [80, 208, 80] },
    ElementData { z: 29, symbol: "Cu", name: "Copper", name_fr: "Cuivre", mass: 63.546, electronegativity: 1.9, valences: &[1, 2], group: 11, period: 4, covalent_radius: 1.32, vdw_radius: 1.4, cpk: [200, 128, 51] },
    ElementData { z: 30, symbol: "Zn", name: "Zinc", name_fr: "Zinc", mass: 65.38, electronegativity: 1.65, valences: &[2], group: 12, period: 4, covalent_radius: 1.22, vdw_radius: 1.39, cpk: [125, 128, 176] },
    ElementData { z: 31, symbol: "Ga", name: "Gallium", name_fr: "Gallium", mass: 69.723, electronegativity: 1.81, valences: &[3], group: 13, period: 4, covalent_radius: 1.22, vdw_radius: 1.87, cpk: [194, 143, 143] },
    ElementData { z: 32, symbol: "Ge", name: "Germanium", name_fr: "Germanium", mass: 72.63, electronegativity: 2.01, valences: &[4], group: 14, period: 4, covalent_radius: 1.2, vdw_radius: 2.11, cpk: [102, 143, 143] },
    ElementData { z: 33, symbol: "As", name: "Arsenic", name_fr: "Arsenic", mass: 74.9216, electronegativity: 2.18, valences: &[3, 5], group: 15, period: 4, covalent_radius: 1.19, vdw_radius: 1.85, cpk: [189, 128, 227] },
    ElementData { z: 34, symbol: "Se", name: "Selenium", name_fr: "Sélénium", mass: 78.971, electronegativity: 2.55, valences: &[2, 4, 6], group: 16, period: 4, covalent_radius: 1.2, vdw_radius: 1.9, cpk: [255, 161, 0] },
    ElementData { z: 35, symbol: "Br", name: "Bromine", name_fr: "Brome", mass: 79.904, electronegativity: 2.96, valences: &[1], group: 17, period: 4, covalent_radius: 1.2, vdw_radius: 1.85, cpk: [166, 41, 41] },
    ElementData { z: 36, symbol: "Kr", name: "Krypton", name_fr: "Krypton", mass: 83.798, electronegativity: 3.0, valences: &[], group: 18, period: 4, covalent_radius: 1.16, vdw_radius: 2.02, cpk: [92, 184, 209] },
    ElementData { z: 37, symbol: "Rb", name: "Rubidium", name_fr: "Rubidium", mass: 85.4678, electronegativity: 0.82, valences: &[1], group: 1, period: 5, covalent_radius: 2.2, vdw_radius: 3.03, cpk: [112, 46, 176] },
    ElementData { z: 38, symbol: "Sr", name: "Strontium", name_fr: "Strontium", mass: 87.62, electronegativity: 0.95, valences: &[2], group: 2, period: 5, covalent_radius: 1.95, vdw_radius: 2.49, cpk: [0, 255, 0] },
    ElementData { z: 39, symbol: "Y", name: "Yttrium", name_fr: "Yttrium", mass: 88.90584, electronegativity: 1.22, valences: &[3], group: 3, period: 5, covalent_radius: 1.9, vdw_radius: 2.0, cpk: [148, 255, 255] },
    ElementData { z: 40, symbol: "Zr", name: "Zirconium", name_fr: "Zirconium", mass: 91.224, electronegativity: 1.33, valences: &[4], group: 4, period: 5, covalent_radius: 1.75, vdw_radius: 2.0, cpk: [148, 224, 224] },
    ElementData { z: 41, symbol: "Nb", name: "Niobium", name_fr: "Niobium", mass: 92.90637, electronegativity: 1.6, valences: &[3, 5], group: 5, period: 5, covalent_radius: 1.64, vdw_radius: 2.0, cpk: [115, 194, 201] },
    ElementData { z: 42, symbol: "Mo", name: "Molybdenum", name_fr: "Molybdène", mass: 95.95, electronegativity: 2.16, valences: &[2, 3, 4, 5, 6], group: 6, period: 5, covalent_radius: 1.54, vdw_radius: 2.0, cpk: [84, 181, 181] },
    ElementData { z: 43, symbol: "Tc", name: "Technetium", name_fr: "Technétium", mass: 98.0, electronegativity: 1.9, valences: &[7], group: 7, period: 5, covalent_radius: 1.47, vdw_radius: 2.0, cpk: [59, 158, 158] },
    ElementData { z: 44, symbol: "Ru", name: "Ruthenium", name_fr: "Ruthénium", mass: 101.07, electronegativity: 2.2, valences: &[2, 3, 4], group: 8, period: 5, covalent_radius: 1.46, vdw_radius: 2.0, cpk: [36, 143, 143] },
    ElementData { z: 45, symbol: "Rh", name: "Rhodium", name_fr: "Rhodium", mass: 102.9055, electronegativity: 2.28, valences: &[3], group: 9, period: 5, covalent_radius: 1.42, vdw_radius: 2.0, cpk: [10, 125, 140] },
    ElementData { z: 46, symbol: "Pd", name: "Palladium", name_fr: "Palladium", mass: 106.42, electronegativity: 2.2, valences: &[2, 4], group: 10, period: 5, covalent_radius: 1.39, vdw_radius: 1.63, cpk: [0, 105, 133] },
    ElementData { z: 47, symbol: "Ag", name: "Silver", name_fr: "Argent", mass: 107.8682, electronegativity: 1.93, valences: &[1], group: 11, period: 5, covalent_radius: 1.45, vdw_radius: 1.72, cpk: [192, 192, 192] },
    ElementData { z: 48, symbol: "Cd", name: "Cadmium", name_fr: "Cadmium", mass: 112.414, electronegativity: 1.69, valences: &[2], group: 12, period: 5, covalent_radius: 1.44, vdw_radius: 1.58, cpk: [255, 217, 143] },
    ElementData { z: 49, symbol: "In", name: "Indium", name_fr: "Indium", mass: 114.818, electronegativity: 1.78, valences: &[3], group: 13, period: 5, covalent_radius: 1.42, vdw_radius: 1.93, cpk: [166, 117, 115] },
    ElementData { z: 50, symbol: "Sn", name: "Tin", name_fr: "Étain", mass: 118.71, electronegativity: 1.96, valences: &[2, 4], group: 14, period: 5, covalent_radius: 1.39, vdw_radius: 2.17, cpk: [102, 128, 128] },
    ElementData { z: 51, symbol: "Sb", name: "Antimony", name_fr: "Antimoine", mass: 121.76, electronegativity: 2.05, valences: &[3, 5], group: 15, period: 5, covalent_radius: 1.39, vdw_radius: 2.06, cpk: [158, 99, 181] },
    ElementData { z: 52, symbol: "Te", name: "Tellurium", name_fr: "Tellure", mass: 127.6, electronegativity: 2.1, valences: &[2, 4, 6], group: 16, period: 5, covalent_radius: 1.38, vdw_radius: 2.06, cpk: [212, 122, 0] },
    ElementData { z: 53, symbol: "I", name: "Iodine", name_fr: "Iode", mass: 126.90447, electronegativity: 2.66, valences: &[1], group: 17, period: 5, covalent_radius: 1.39, vdw_radius: 1.98, cpk: [148, 0, 148] },
    ElementData { z: 54, symbol: "Xe", name: "Xenon", name_fr: "Xénon", mass: 131.293, electronegativity: 2.6, valences: &[], group: 18, period: 5, covalent_radius: 1.4, vdw_radius: 2.16, cpk: [66, 158, 176] },
    ElementData { z: 55, symbol: "Cs", name: "Caesium", name_fr: "Césium", mass: 132.90545, electronegativity: 0.79, valences: &[1], group: 1, period: 6, covalent_radius: 2.44, vdw_radius: 3.43, cpk: [87, 23, 143] },
    ElementData { z: 56, symbol: "Ba", name: "Barium", name_fr: "Baryum", mass: 137.327, electronegativity: 0.89, valences: &[2], group: 2, period: 6, covalent_radius: 2.15, vdw_radius: 2.68, cpk: [0, 201, 0] },
    ElementData { z: 57, symbol: "La", name: "Lanthanum", name_fr: "Lanthane", mass: 138.90547, electronegativity: 1.1, valences: &[3], group: 0, period: 6, covalent_radius: 2.07, vdw_radius: 2.0, cpk: [112, 212, 255] },
    ElementData { z: 58, symbol: "Ce", name: "Cerium", name_fr: "Cérium", mass: 140.116, electronegativity: 1.12, valences: &[3, 4], group: 0, period: 6, covalent_radius: 2.04, vdw_radius: 2.0, cpk: [255, 255, 199] },
    ElementData { z: 59, symbol: "Pr", name: "Praseodymium", name_fr: "Praséodyme", mass: 140.90766, electronegativity: 1.13, valences: &[3], group: 0, period: 6, covalent_radius: 2.03, vdw_radius: 2.0, cpk: [217, 255, 199] },
    ElementData { z: 60, symbol: "Nd", name: "Neodymium", name_fr: "Néodyme", mass: 144.242, electronegativity: 1.14, valences: &[3], group: 0, period: 6, covalent_radius: 2.01, vdw_radius: 2.0, cpk: [199, 255, 199] },
    ElementData { z: 61, symbol: "Pm", name: "Promethium", name_fr: "Prométhium", mass: 145.0, electronegativity: 1.13, valences: &[3], group: 0, period: 6, covalent_radius: 1.99, vdw_radius: 2.0, cpk: [163, 255, 199] },
    ElementData { z: 62, symbol: "Sm", name: "Samarium", name_fr: "Samarium", mass: 150.36, electronegativity: 1.17, valences: &[3], group: 0, period: 6, covalent_radius: 1.98, vdw_radius: 2.0, cpk: [143, 255, 199] },
    ElementData { z: 63, symbol: "Eu", name: "Europium", name_fr: "Europium", mass: 151.964, electronegativity: 1.2, valences: &[2, 3], group: 0, period: 6, covalent_radius: 1.98, vdw_radius: 2.0, cpk: [97, 255, 199] },
    ElementData { z: 64, symbol: "Gd", name: "Gadolinium", name_fr: "Gadolinium", mass: 157.25, electronegativity: 1.2, valences: &[3], group: 0, period: 6, covalent_radius: 1.96, vdw_radius: 2.0, cpk: [69, 255, 199] },
    ElementData { z: 65, symbol: "Tb", name: "Terbium", name_fr: "Terbium", mass: 158.92535, electronegativity: 1.1, valences: &[3], group: 0, period: 6, covalent_radius: 1.94, vdw_radius: 2.0, cpk: [48, 255, 199] },
    ElementData { z: 66, symbol: "Dy", name: "Dysprosium", name_fr: "Dysprosium", mass: 162.5, electronegativity: 1.22, valences: &[3], group: 0, period: 6, covalent_radius: 1.92, vdw_radius: 2.0, cpk: [31, 255, 199] },
    ElementData { z: 67, symbol: "Ho", name: "Holmium", name_fr: "Holmium", mass: 164.93033, electronegativity: 1.23, valences: &[3], group: 0, period: 6, covalent_radius: 1.92, vdw_radius: 2.0, cpk: [0, 255, 156] },
    ElementData { z: 68, symbol: "Er", name: "Erbium", name_fr: "Erbium", mass: 167.259, electronegativity: 1.24, valences: &[3], group: 0, period: 6, covalent_radius: 1.89, vdw_radius: 2.0, cpk: [0, 230, 117] },
    ElementData { z: 69, symbol: "Tm", name: "Thulium", name_fr: "Thulium", mass: 168.93422, electronegativity: 1.25, valences: &[3], group: 0, period: 6, covalent_radius: 1.9, vdw_radius: 2.0, cpk: [0, 212, 82] },
    ElementData { z: 70, symbol: "Yb", name: "Ytterbium", name_fr: "Ytterbium", mass: 173.045, electronegativity: 1.1, valences: &[2, 3], group: 0, period: 6, covalent_radius: 1.87, vdw_radius: 2.0, cpk: [0, 191, 56] },
    ElementData { z: 71, symbol: "Lu", name: "Lutetium", name_fr: "Lutécium", mass: 174.9668, electronegativity: 1.27, valences: &[3], group: 0, period: 6, covalent_radius: 1.87, vdw_radius: 2.0, cpk: [0, 171, 36] },
    ElementData { z: 72, symbol: "Hf", name: "Hafnium", name_fr: "Hafnium", mass: 178.49, electronegativity: 1.3, valences: &[4], group: 4, period: 6, covalent_radius: 1.75, vdw_radius: 2.0, cpk: [77, 194, 255] },
    ElementData { z: 73, symbol: "Ta", name: "Tantalum", name_fr: "Tantale", mass: 180.94788, electronegativity: 1.5, valences: &[5], group: 5, period: 6, covalent_radius: 1.7, vdw_radius: 2.0, cpk: [77, 166, 255] },
    ElementData { z: 74, symbol: "W", name: "Tungsten", name_fr: "Tungstène", mass: 183.84, electronegativity: 2.36, valences: &[6], group: 6, period: 6, covalent_radius: 1.62, vdw_radius: 2.0, cpk: [33, 148, 214] },
    ElementData { z: 75, symbol: "Re", name: "Rhenium", name_fr: "Rhénium", mass: 186.207, electronegativity: 1.9, valences: &[7], group: 7, period: 6, covalent_radius: 1.51, vdw_radius: 2.0, cpk: [38, 125, 171] },
    ElementData { z: 76, symbol: "Os", name: "Osmium", name_fr: "Osmium", mass: 190.23, electronegativity: 2.2, valences: &[4], group: 8, period: 6, covalent_radius: 1.44, vdw_radius: 2.0, cpk: [38, 102, 150] },
    ElementData { z: 77, symbol: "Ir", name: "Iridium", name_fr: "Iridium", mass: 192.217, electronegativity: 2.2, valences: &[3], group: 9, period: 6, covalent_radius: 1.41, vdw_radius: 2.0, cpk: [23, 84, 135] },
    ElementData { z: 78, symbol: "Pt", name: "Platinum", name_fr: "Platine", mass: 195.084, electronegativity: 2.28, valences: &[2, 4], group: 10, period: 6, covalent_radius: 1.36, vdw_radius: 1.72, cpk: [208, 208, 224] },
    ElementData { z: 79, symbol: "Au", name: "Gold", name_fr: "Or", mass: 196.966569, electronegativity: 2.54, valences: &[1, 3], group: 11, period: 6, covalent_radius: 1.36, vdw_radius: 1.66, cpk: [255, 209, 35] },
    ElementData { z: 80, symbol: "Hg", name: "Mercury", name_fr: "Mercure", mass: 200.592, electronegativity: 2.0, valences: &[1, 2], group: 12, period: 6, covalent_radius: 1.32, vdw_radius: 1.55, cpk: [184, 184, 208] },
    ElementData { z: 81, symbol: "Tl", name: "Thallium", name_fr: "Thallium", mass: 204.38, electronegativity: 1.62, valences: &[1, 3], group: 13, period: 6, covalent_radius: 1.45, vdw_radius: 1.96, cpk: [166, 84, 77] },
    ElementData { z: 82, symbol: "Pb", name: "Lead", name_fr: "Plomb", mass: 207.2, electronegativity: 2.33, valences: &[2, 4], group: 14, period: 6, covalent_radius: 1.46, vdw_radius: 2.02, cpk: [87, 89, 97] },
    ElementData { z: 83, symbol: "Bi", name: "Bismuth", name_fr: "Bismuth", mass: 208.9804, electronegativity: 2.02, valences: &[3, 5], group: 15, period: 6, covalent_radius: 1.48, vdw_radius: 2.07, cpk: [158, 79, 181] },
    ElementData { z: 84, symbol: "Po", name: "Polonium", name_fr: "Polonium", mass: 209.0, electronegativity: 2.0, valences: &[2, 4], group: 16, period: 6, covalent_radius: 1.4, vdw_radius: 1.97, cpk: [171, 92, 0] },
    ElementData { z: 85, symbol: "At", name: "Astatine", name_fr: "Astate", mass: 210.0, electronegativity: 2.2, valences: &[1], group: 17, period: 6, covalent_radius: 1.5, vdw_radius: 2.02, cpk: [117, 79, 69] },
    ElementData { z: 86, symbol: "Rn", name: "Radon", name_fr: "Radon", mass: 222.0, electronegativity: 2.2, valences: &[], group: 18, period: 6, covalent_radius: 1.5, vdw_radius: 2.2, cpk: [66, 130, 150] },
    ElementData { z: 87, symbol: "Fr", name: "Francium", name_fr: "Francium", mass: 223.0, electronegativity: 0.7, valences: &[1], group: 1, period: 7, covalent_radius: 2.6, vdw_radius: 3.48, cpk: [66, 0, 102] },
    ElementData { z: 88, symbol: "Ra", name: "Radium", name_fr: "Radium", mass: 226.0, electronegativity: 0.9, valences: &[2], group: 2, period: 7, covalent_radius: 2.21, vdw_radius: 2.83, cpk: [0, 125, 0] },
    ElementData { z: 89, symbol: "Ac", name: "Actinium", name_fr: "Actinium", mass: 227.0, electronegativity: 1.1, valences: &[3], group: 0, period: 7, covalent_radius: 2.15, vdw_radius: 2.0, cpk: [112, 171, 250] },
    ElementData { z: 90, symbol: "Th", name: "Thorium", name_fr: "Thorium", mass: 232.0377, electronegativity: 1.3, valences: &[4], group: 0, period: 7, covalent_radius: 2.06, vdw_radius: 2.0, cpk: [0, 186, 255] },
    ElementData { z: 91, symbol: "Pa", name: "Protactinium", name_fr: "Protactinium", mass: 231.03588, electronegativity: 1.5, valences: &[4, 5], group: 0, period: 7, covalent_radius: 2.0, vdw_radius: 2.0, cpk: [0, 161, 255] },
    ElementData { z: 92, symbol: "U", name: "Uranium", name_fr: "Uranium", mass: 238.02891, electronegativity: 1.38, valences: &[3, 4, 5, 6], group: 0, period: 7, covalent_radius: 1.96, vdw_radius: 1.86, cpk: [0, 143, 255] },
    ElementData { z: 93, symbol: "Np", name: "Neptunium", name_fr: "Neptunium", mass: 237.0, electronegativity: 1.36, valences: &[3, 4, 5, 6], group: 0, period: 7, covalent_radius: 1.9, vdw_radius: 2.0, cpk: [0, 128, 255] },
    ElementData { z: 94, symbol: "Pu", name: "Plutonium", name_fr: "Plutonium", mass: 244.0, electronegativity: 1.28, valences: &[3, 4], group: 0, period: 7, covalent_radius: 1.87, vdw_radius: 2.0, cpk: [0, 107, 255] },
    ElementData { z: 95, symbol: "Am", name: "Americium", name_fr: "Américium", mass: 243.0, electronegativity: 1.13, valences: &[3], group: 0, period: 7, covalent_radius: 1.8, vdw_radius: 2.0, cpk: [84, 92, 242] },
    ElementData { z: 96, symbol: "Cm", name: "Curium", name_fr: "Curium", mass: 247.0, electronegativity: 1.28, valences: &[3], group: 0, period: 7, covalent_radius: 1.69, vdw_radius: 2.0, cpk: [120, 92, 227] },
    ElementData { z: 97, symbol: "Bk", name: "Berkelium", name_fr: "Berkélium", mass: 247.0, electronegativity: 1.3, valences: &[3], group: 0, period: 7, covalent_radius: 1.68, vdw_radius: 2.0, cpk: [138, 79, 227] },
    ElementData { z: 98, symbol: "Cf", name: "Californium", name_fr: "Californium", mass: 251.0, electronegativity: 1.3, valences: &[3], group: 0, period: 7, covalent_radius: 1.68, vdw_radius: 2.0, cpk: [161, 54, 212] },
    ElementData { z: 99, symbol: "Es", name: "Einsteinium", name_fr: "Einsteinium", mass: 252.0, electronegativity: 1.3, valences: &[3], group: 0, period: 7, covalent_radius: 1.65, vdw_radius: 2.0, cpk: [179, 31, 212] },
    ElementData { z: 100, symbol: "Fm", name: "Fermium", name_fr: "Fermium", mass: 257.0, electronegativity: 1.3, valences: &[3], group: 0, period: 7, covalent_radius: 1.67, vdw_radius: 2.0, cpk: [179, 31, 186] },
    ElementData { z: 101, symbol: "Md", name: "Mendelevium", name_fr: "Mendélévium", mass: 258.0, electronegativity: 1.3, valences: &[2, 3], group: 0, period: 7, covalent_radius: 1.73, vdw_radius: 2.0, cpk: [179, 13, 166] },
    ElementData { z: 102, symbol: "No", name: "Nobelium", name_fr: "Nobélium", mass: 259.0, electronegativity: 1.3, valences: &[2, 3], group: 0, period: 7, covalent_radius: 1.76, vdw_radius: 2.0, cpk: [189, 13, 135] },
    ElementData { z: 103, symbol: "Lr", name: "Lawrencium", name_fr: "Lawrencium", mass: 266.0, electronegativity: 1.3, valences: &[3], group: 0, period: 7, covalent_radius: 1.61, vdw_radius: 2.0, cpk: [199, 0, 102] },
    ElementData { z: 104, symbol: "Rf", name: "Rutherfordium", name_fr: "Rutherfordium", mass: 267.0, electronegativity: 0.0, valences: &[], group: 4, period: 7, covalent_radius: 1.57, vdw_radius: 2.0, cpk: [204, 0, 89] },
    ElementData { z: 105, symbol: "Db", name: "Dubnium", name_fr: "Dubnium", mass: 268.0, electronegativity: 0.0, valences: &[], group: 5, period: 7, covalent_radius: 1.49, vdw_radius: 2.0, cpk: [209, 0, 79] },
    ElementData { z: 106, symbol: "Sg", name: "Seaborgium", name_fr: "Seaborgium", mass: 269.0, electronegativity: 0.0, valences: &[], group: 6, period: 7, covalent_radius: 1.43, vdw_radius: 2.0, cpk: [217, 0, 69] },
    ElementData { z: 107, symbol: "Bh", name: "Bohrium", name_fr: "Bohrium", mass: 270.0, electronegativity: 0.0, valences: &[], group: 7, period: 7, covalent_radius: 1.41, vdw_radius: 2.0, cpk: [224, 0, 56] },
    ElementData { z: 108, symbol: "Hs", name: "Hassium", name_fr: "Hassium", mass: 269.0, electronegativity: 0.0, valences: &[], group: 8, period: 7, covalent_radius: 1.34, vdw_radius: 2.0, cpk: [230, 0, 46] },
    ElementData { z: 109, symbol: "Mt", name: "Meitnerium", name_fr: "Meitnérium", mass: 278.0, electronegativity: 0.0, valences: &[], group: 9, period: 7, covalent_radius: 1.29, vdw_radius: 2.0, cpk: [235, 0, 38] },
    ElementData { z: 110, symbol: "Ds", name: "Darmstadtium", name_fr: "Darmstadtium", mass: 281.0, electronegativity: 0.0, valences: &[], group: 10, period: 7, covalent_radius: 1.28, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 111, symbol: "Rg", name: "Roentgenium", name_fr: "Röntgenium", mass: 282.0, electronegativity: 0.0, valences: &[], group: 11, period: 7, covalent_radius: 1.21, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 112, symbol: "Cn", name: "Copernicium", name_fr: "Copernicium", mass: 285.0, electronegativity: 0.0, valences: &[], group: 12, period: 7, covalent_radius: 1.22, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 113, symbol: "Nh", name: "Nihonium", name_fr: "Nihonium", mass: 286.0, electronegativity: 0.0, valences: &[], group: 13, period: 7, covalent_radius: 1.36, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 114, symbol: "Fl", name: "Flerovium", name_fr: "Flérovium", mass: 289.0, electronegativity: 0.0, valences: &[], group: 14, period: 7, covalent_radius: 1.43, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 115, symbol: "Mc", name: "Moscovium", name_fr: "Moscovium", mass: 290.0, electronegativity: 0.0, valences: &[], group: 15, period: 7, covalent_radius: 1.62, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 116, symbol: "Lv", name: "Livermorium", name_fr: "Livermorium", mass: 293.0, electronegativity: 0.0, valences: &[], group: 16, period: 7, covalent_radius: 1.75, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 117, symbol: "Ts", name: "Tennessine", name_fr: "Tennessine", mass: 294.0, electronegativity: 0.0, valences: &[], group: 17, period: 7, covalent_radius: 1.65, vdw_radius: 2.0, cpk: [200, 200, 200] },
    ElementData { z: 118, symbol: "Og", name: "Oganesson", name_fr: "Oganesson", mass: 294.0, electronegativity: 0.0, valences: &[], group: 18, period: 7, covalent_radius: 1.57, vdw_radius: 2.0, cpk: [200, 200, 200] },
];

/// Lookup by atomic number. Unknown numbers return the dummy element.
pub fn element(z: u8) -> &'static ElementData {
    ELEMENTS.get(z as usize).unwrap_or(&ELEMENTS[0])
}

/// Lookup by symbol (case-sensitive: "Cl", not "CL").
pub fn by_symbol(sym: &str) -> Option<&'static ElementData> {
    ELEMENTS.iter().find(|e| e.symbol == sym && e.z != 0)
}
