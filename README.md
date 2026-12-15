# Structura

[English](README.md) · [Français](README.fr.md) · [Español](README.es.md)

<p align="center"><img src="docs/img/icon.png" width="128" alt="Structura"></p>

<p align="center"><img src="docs/img/editor.png" alt="Structura editor: molecule palette, 2D canvas, properties inspector and mhchem equations"></p>

<p align="center"><img src="docs/img/3d.png" width="49%" alt="3D view: ball-and-stick model of D-glucose"> <img src="docs/img/lego.png" width="49%" alt="Lego mode: bricks with typed ports"></p>

**Structura** is a cross-platform desktop chemistry application (macOS, Windows, Linux) written entirely in Rust.

- **Molecules as Lego bricks.** Each fragment carries typed *ports* (nucleophile, electrophile, generic). Two compatible ports snap together: a condensation releases a small molecule (H₂O for a glycosidic, peptide, ester or phosphoester bond). Sugars, amino acids and nucleotides are built this way.
- **A 3D view and safe editing.** A full all-atom 3D model is computed and minimized, then exported to XYZ or PDB. The editors refuse edits that would violate valence (pentavalent carbon, divalent hydrogen, trivalent neutral oxygen...).
- **Probabilistic effects.** Structura estimates intra- and intermolecular interactions (hydrogen bonds, salt bridges, Van der Waals, π-stacking, hydrophobic effect) with Boltzmann probabilities, and ranks possible reactions by probability using activation energies and Eyring/Arrhenius rate constants.
- **Editable reaction rules.** Rules are written in SMIRKS in a text file (`crates/structura-sim/rules/biochem.rules`), with names in English, French and Spanish.
- **Reaction networks.** Antimony and SBML models are loaded, simulated with ODEs (deterministic) or SSA (Gillespie, stochastic), and exported.
- **A catalog of 611 molecules** (amino acids, drugs, sugars, lipids, nucleotides, vitamins...) from PubChem, and **online search** in PubChem, ChEMBL and ChEBI.
- **mhchem equations.** Equations are written in LaTeX `mhchem` syntax (`\ce{...}`), automatically balanced, and rendered as LaTeX, Unicode or rich text.
- **Import from Marvin JS and other editors.** Structura reads MRV (XML), MOL/SDF and SMILES, from a file, by drag and drop or from the clipboard. Ketcher, ChemDraw, JSME and PubChem work the same way.
- **The Structura-Pipe language.** A line-by-line scripting language to assemble molecules, predict reactions and run simulations, with a pipe operator: `x | f(args)` is equivalent to `f(x, args)`.
- **Three languages.** The interface is available in English (default), French and Spanish.

See [docs/USER_GUIDE.md](docs/USER_GUIDE.md) for the user guide, [docs/LANGUAGE.md](docs/LANGUAGE.md) for the language reference and [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) for the design.

> **Status.** The project is under development.

## Why these formats

Structura uses existing standards instead of inventing a chemistry language:

| purpose | standard |
|---|---|
| display and enter equations | mhchem (`\ce{...}`) |
| store and copy structures | SMILES |
| write reaction rules | SMIRKS |
| exchange and simulate kinetic networks | Antimony / SBML |
| exchange structures with other software | MOL/SDF, MRV, XYZ, PDB |

Structura-Pipe only links these standards together: it calls the corresponding functions and displays the results.

## Architecture

The project is a Cargo workspace. The core does not depend on the interface, and the same logic serves the GUI and the command line.

| crate | role | depends on |
|---|---|---|
| `structura-core` | molecular graph, periodic table, Lego bricks (`Brick`, `Port`, `Assembly::snap`), ring perception, formats (SMILES, MOL/SDF, MRV), 2D coordinates, 3D model (`geom3d`, XYZ/PDB export), valence checking, SMARTS/SMIRKS, brick library, 611-molecule catalog, languages (`Lang`) | — |
| `structura-sim` | descriptors, functional groups, non-covalent interactions, reaction rules (`RuleSet`, `rules/biochem.rules`), Eyring/Arrhenius kinetics, Gillespie simulation | core |
| `structura-lang` | mhchem equations (parsing, balancing, rendering), Structura-Pipe language, Antimony/SBML reaction networks (ODE and SSA) | core, sim |
| `structura-net` | online search and retrieval: PubChem, ChEMBL, ChEBI (name, formula, similarity, substructure) | core |
| `structura-app` | egui/eframe graphical interface, `structura` binary | all |
| `structura-cli` | command-line interface, `structura-cli` binary | all |

## Building

You need a recent Rust toolchain, installed with [rustup](https://rustup.rs). CI builds and tests the project on macOS, Windows and Linux.

### macOS

No extra system dependency is needed. Install the Xcode command line tools if you haven't already:

```sh
xcode-select --install
```

### Windows

Install the Visual Studio build tools ("Desktop development with C++" workload), required by rustup's default `x86_64-pc-windows-msvc` target.

### Linux (Debian, Ubuntu)

Install the libraries required by eframe (windowing) and rfd (file dialogs):

```sh
sudo apt-get update
sudo apt-get install -y \
  libxkbcommon-dev libgtk-3-dev libxcb-render0-dev \
  libxcb-shape0-dev libxcb-xfixes0-dev libssl-dev \
  libwayland-dev libxkbcommon-x11-dev pkg-config
```

### Run the GUI

```sh
cargo run --release
```

The workspace has a single default binary (`structura-app`), so the command above launches the GUI. The resulting binary is `target/release/structura`.

### Run the command line

```sh
cargo run --release -p structura-cli -- run examples/glycolysis.sp
```

Subcommands: `run <file.sp>`, `info`, `convert`, `balance`, `predict`. Run `cargo run --release -p structura-cli -- help` for full help.

### macOS bundle (.app)

```sh
scripts/bundle-macos.sh
```

The script builds the GUI and creates `target/release/bundle/Structura.app`, with an `Info.plist` (macOS 11 minimum) and an ad hoc signature.

### Tests

```sh
cargo build --release
cargo test --workspace
```

## Quick start

1. Launch the GUI (command above).
2. Open `examples/ethanol.mrv` by drag and drop: ethanol appears in 2D.
3. Open the **Properties** tab of the inspector for the formula and molar mass, and switch to **3D** mode to see the model.
4. In the equation editor, type `C2H5OH + O2 -> CO2 + H2O` and click **Balance**: `C2H5OH + 3 O2 -> 2 CO2 + 3 H2O`.
5. In the console, run `examples/lego_peptide.sp` to assemble the Gly-Ala-Ser tripeptide through peptide bonds.
6. In the **Network** tab, load `examples/glycolysis.ant` to simulate the preparatory phase of glycolysis.

Examples in the repository:

| file | content |
|---|---|
| `examples/glycolysis.sp` | preparatory phase of glycolysis (steps 1 to 4) |
| `examples/glycolysis.ant` | Antimony model of glycolysis (Michaelis-Menten kinetics) |
| `examples/network.sp` | loading, ODE and SSA simulation, SBML export |
| `examples/lego_peptide.sp` | Gly-Ala-Ser tripeptide |
| `examples/disaccharides.sp` | maltose, lactose, sucrose |
| `examples/balancing.sp` | mhchem equations and balancing, including redox |
| `examples/interactions.sp` | glucose–water interactions and pH-dependent salt bridge |
| `examples/glucose.mol`, `examples/ethanol.mrv`, `examples/glycolysis.smi` | import files |

## Online search and privacy

The **Online** tab of the palette queries PubChem, ChEMBL and ChEBI. Only the text you type (name, formula, SMILES for similarity or substructure) is sent to these public services, along with the CID of the molecule you pick in order to fetch it. No other user or document data is transmitted. Requests carry the name "Structura/0.1" in their header and PubChem is limited to 5 requests per second.

Catalog structures come from **PubChem (NCBI)**. PubChem data is in the public domain; its source should nonetheless be cited: "Structures from PubChem (https://pubchem.ncbi.nlm.nih.gov)". ChEMBL and ChEBI have their own terms of use, available on their websites.

## Continuous integration

- `.github/workflows/ci.yml`: tests (`cargo test --workspace`) and release build on Ubuntu, macOS and Windows, on every push and pull request;
- `.github/workflows/release.yml`: on every `v*` tag, builds the `structura` binary for Linux x86_64, Windows x86_64, macOS Apple Silicon and macOS Intel, then publishes the archives to the GitHub release.

## License

Structura is distributed under the **MIT** or **Apache-2.0** license, at your option. See [LICENSE-MIT](LICENSE-MIT) and [LICENSE-APACHE](LICENSE-APACHE).

## Credits

Structura's architecture (a headless core, a pipe-language crate, a CLI and a GUI on top) is inspired by [Sculta](https://github.com/wrong-nebula/sculta), a CAD kernel written in Rust. No Sculta code is reused: everything is written from scratch.
