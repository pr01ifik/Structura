# Structura — architecture

Structura is a cross-platform (macOS / Windows / Linux) desktop app, in pure Rust,
that models molecules as **Lego bricks** (fragments with typed connection ports),
predicts **probabilistic** intra- and intermolecular effects, and writes chemical
equations in **LaTeX mhchem** syntax (`\ce{...}`).

It borrows its *architecture* from Sculta (a headless Rust CAD engine): a small
core kernel crate, a separate language crate with a pipe language, a CLI, and a
front-end on top. No code is copied from Sculta (GPL); everything is written fresh.

## Crates

| crate | role | depends on |
|---|---|---|
| `structura-core` | molecular graph (`Molecule`, `Atom`, `Bond`), periodic table, Lego bricks (`Brick`, `Port`, `Assembly::snap`), ring perception, file formats (SMILES, MOL/SDF, Marvin MRV), 2D layout, 3D model (`geom3d`: embedding, force-field minimisation, XYZ/PDB export), valence checks (`valence`), SMARTS/SMIRKS (`smarts`, `smirks`), built-in brick library, 611-molecule PubChem catalog (`data/catalog.tsv`), UI language (`Lang`: EN/FR/ES) | — |
| `structura-sim` | descriptors, functional groups, non-covalent interactions with Boltzmann probabilities, reaction rules (`RuleSet`, loaded from `rules/biochem.rules`) + Eyring/Arrhenius kinetics, Gillespie stochastic simulation | core |
| `structura-lang` | mhchem equations (parse, balance, render), Structura-Pipe script language, reaction networks (`network`: Antimony and SBML I/O, ODE and SSA simulation) | core, sim |
| `structura-net` | online molecule search and retrieval: PubChem, ChEMBL, ChEBI (name, formula, similarity, substructure) | core |
| `structura-app` | egui/eframe GUI, binary `structura` | all |
| `structura-cli` | headless CLI, binary `structura-cli` (`run`, `info`, `convert`, `balance`, `predict`) | all |

Workspace note: `default-members` contains only `crates/structura-app`, so a bare
`cargo run --release` starts the GUI. The CLI is run with `-p structura-cli`.

The **public API contract** is the set of signatures already present in the stub
files (`lib.rs` of each crate and the modules they declare). Implementations may
ADD items but must not rename or remove existing ones.

## Molecular model (core)

* Hydrogens are implicit by default (`Molecule::implicit_h`), from element default
  valences, charge and radicals. `Atom::explicit_h` overrides.
* 2D coordinates in `Atom::pos`, ~1.5 units per bond. Y axis points **up**
  (chemistry convention); the GUI flips it.
* `z = 0` is a dummy atom / attachment point (`*` in SMILES, `R` in molfiles).

## Lego bricks

A `Brick` = molecule + `Port`s. Port kinds:

* `Nucleophile`: attach atom gives up one implicit H (an -OH, -NH2, -SH, phosphate O).
* `Electrophile`: attach atom keeps its bond, and its `leaving` atoms are removed
  (e.g. the O of the anomeric -OH, the OH of a carboxyl, the OH of phosphoric acid).
* `Generic`: plain bond, each side loses one H.

Nucleophile + Electrophile = condensation, releases H2O (glycosidic bond, ester,
peptide/amide, phosphoester, phosphoanhydride). `Assembly::snap` does it and
places the new piece geometrically.

Library bricks are defined by SMILES; port atom indices refer to the **order of
atoms in the SMILES string** (0-based, hydrogens implicit).

## Import from Marvin JS & co.

Marvin JS (ChemAxon) exports MRV (XML), MOL/SDF and SMILES. Structura imports all
three from a file, from drag-and-drop, or from the clipboard (copy in Marvin JS,
paste in Structura). `structura_core::io::import_auto` detects the format. The
same works with Ketcher, ChemDraw (MOL), JSME, PubChem downloads.

## Equations: mhchem

Syntax follows LaTeX's `mhchem` package:

```
\ce{C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O}
\ce{ATP + H2O <=> ADP + HPO4^2- + H+}
\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}
\ce{SO4^2-}   \ce{Fe^3+}   \ce{H2O(l)}   \ce{Ca(OH)2}   \ce{CuSO4.5H2O}
```

Arrows: `->`, `<-`, `<=>`, `<->`. Text above/below the arrow: `->[above][below]`.
Charges: `^2-`, `^{3+}`, `^+`. Coefficients: leading integers. Species that are
not formulas (ATP, G6P, Glc...) are resolved through the named-molecule library.

## Structura-Pipe (script language)

Line-oriented, `#` comments, inspired by Sculta-Pipe (`x | f(args)` ≡ `f(x, args)`).

```
# conditions
env temp=310.15 ph=7.4 enzymes=[hexokinase, phosphofructokinase]

glc  = named("D-Glucose")                     # from the named-molecule library
fru  = smiles("OCC1(O)OC(CO)C(O)C1O") as "D-Fructose"
atp  = named("ATP")
g6p  = react(glc, atp)                        # most probable outcome's main product
mal  = brick("glucose") | snap("O4", brick("glucose"), "C1")   # maltose (α-1,4)
info(g6p)                                     # descriptors
groups(g6p)                                   # functional groups
interact(glc, named("Water"))                 # non-covalent report
predict(glc, atp)                             # ranked reactions with probabilities
\ce{C6H12O6 + O2 -> CO2 + H2O}                # equation line: parsed + balanced
balance("C6H12O6 + O2 -> CO2 + H2O")
simulate(glc=1000, atp=1000, t=10)            # Gillespie run, prints final counts
export(g6p, "mol")                            # prints molfile text ("smiles","mol","mrv")
```

## Why these formats

Structura uses existing standards rather than inventing a chemistry language.
Each standard covers one job; Structura-Pipe only glues them together.

* **mhchem** (`\ce{...}`): how equations are displayed and typed. Human-readable, LaTeX-native.
* **SMILES**: how structures are stored in text and copied. Compact, widely supported.
* **SMIRKS**: how reaction rules are written (`structura-core::smirks`, rules in
  `crates/structura-sim/rules/biochem.rules`). Reactant and product templates with atom maps.
* **Antimony / SBML**: how kinetic reaction networks are exchanged and simulated
  (`structura-lang::network`). SBML is the interchange standard; Antimony is its text form.
* **MOL/SDF, MRV, XYZ, PDB**: structure files for other editors and viewers.

Structura-Pipe (see above) is glue: it calls these standards and prints results. It does not
define new chemical notation.

## Chemical validity (`valence`)

Editors refuse illegal edits instead of drawing them. `Molecule::try_edit` applies an edit
on a copy, checks the result with `valence_issues()`, and commits only if no atom exceeds its
maximum valence. Second-period elements follow the octet rule; heavier main-group elements
may expand it (P up to 5, S up to 6, Cl/Br/I up to 7). Metals, noble gases and dummy atoms
are not checked. Messages are localised (`ValenceIssue::message(lang)`).

## 3D model (`geom3d`)

`embed_3d(mol, seed)` builds an all-atom 3D model: hydrogens made explicit, 2D layout lifted
to 3D, then minimised with a small force field (bonds, angles, torsions, soft vdW repulsion)
using FIRE. Deterministic for a given seed. `write_xyz` and `write_pdb` export the model. The
GUI 3D view (`view3d.rs`) renders it with orbit, zoom and pan, and exports XYZ or PDB.

## Molecule catalog and named lookup

`data/catalog.tsv` holds 611 PubChem molecules in 11 categories: amino acids, drugs,
inorganic, lipids, metabolism, natural products, neurotransmitters and hormones, nucleotides,
solvents and reagents, sugars, vitamins. `library::catalog()`, `catalog_categories()` and
`search_catalog(query)` expose them. `named()` in Structura-Pipe resolves a name, a built-in
name, or a PubChem CID from the catalog.

Structures come from PubChem. PubChem data are public domain (NCBI). The catalog header
credits them as "Structures from PubChem (https://pubchem.ncbi.nlm.nih.gov), public domain data."

## Online search (`structura-net`)

Searches PubChem, ChEMBL and ChEBI by name, formula, similarity or substructure, and fetches
the selected hit (SMILES, 3D SDF from PubChem). Requests use a shared agent with a 15 s
timeout, a descriptive User-Agent, and a global limit of 5 requests/s to PubChem. Only the
text typed by the user (or the selected CID) is sent to these services. The app tab "En ligne"
(online) runs searches in background threads.

## SMARTS, SMIRKS and reaction rules

`smarts.rs` parses SMARTS queries and matches them on a molecule (`find_matches`, `has_match`).
`smirks.rs` parses reaction SMIRKS and applies them to reactants (`Smirks::parse`, `apply`);
`is_balanced` checks atom and charge balance of the result.

Reaction rules are data: `crates/structura-sim/rules/biochem.rules` is a text file, one block
per rule (`[rule_id]`, `key = value`), embedded in the binary as the built-in rule set. The
format (names in en/fr/es, enzymes, activation energies, ΔG°', SMIRKS, products, cofactors) is
documented at the top of the file. `RuleSet::builtin()` returns it, `RuleSet::parse(text)` reads
another rule file, `merge` combines sets, and `rules()`, `get(id)`, `to_text()` inspect or write
them. Curated whole-molecule glycolysis steps stay in Rust and take priority over file rules.

## Reaction networks (`structura-lang::network`)

`parse_antimony` / `parse_sbml` load a model; `write_antimony` / `write_sbml` export it
(SBML carries the `STRUCTURA_NS` namespace for Structura annotations). `simulate_ode` integrates
the mass-action or rate-law system; `simulate_ssa` runs Gillespie with counts derived from a
volume in litres (`AVOGADRO`). Rate laws are parsed by a small expression language (`expr.rs`).
`from_outcomes` builds a network from predicted reactions (`structura-sim`). Script commands:
`antimony`, `load`, `equations`, `simulate_network` (`method="ode"|"ssa"`), `export_network`.

## Localisation

The UI and the messages of the core crates are available in English (default), French and
Spanish. `structura_core::Lang` selects the language (`Lang::ALL`, `code()`); strings are
looked up in the app's translation table (`i18n_table.rs`) and crates return localised
messages through `lang.pick(...)` or the `tr!` macro. Structura-Pipe keywords have aliases in
the three languages (e.g. `named`, `nombrado`, `nom`; `react`, `reagir`, `réagir`, `reaccionar`).

## GUI (egui) layout

* Top bar: File (Open / Import / Paste from Marvin JS / Export), Edit, View, Help.
* Left: brick palette (Lego blocks, by category, searchable).
* Center: canvas. Two modes: **Lego** (bricks as coloured blocks with studs = ports;
  click a port, then a compatible port, to snap) and **Structure** (Marvin-like 2D
  editor: atom tools, bond tools, rings, charges, erase, select/move).
* Right: inspector tabs — Propriétés, Groupes, Interactions, Réactions, Simulation.
* Bottom: equation editor (mhchem, live render, balance) and script console.
* UI language: French.
