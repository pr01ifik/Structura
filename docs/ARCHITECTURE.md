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
| `structura-core` | molecular graph (`Molecule`, `Atom`, `Bond`), periodic table, Lego bricks (`Brick`, `Port`, `Assembly::snap`), ring perception, file formats (SMILES, MOL/SDF, Marvin MRV), 2D layout, built-in brick library | — |
| `structura-sim` | descriptors, functional groups, non-covalent interactions with Boltzmann probabilities, reaction rules + Eyring/Arrhenius kinetics, Gillespie stochastic simulation | core |
| `structura-lang` | mhchem equations (parse, balance, render), Structura-Pipe script language | core, sim |
| `structura-app` | egui/eframe GUI, binary `structura` | all |
| `structura-cli` | headless CLI, binary `structura-cli` | all |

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

## GUI (egui) layout

* Top bar: File (Open / Import / Paste from Marvin JS / Export), Edit, View, Help.
* Left: brick palette (Lego blocks, by category, searchable).
* Center: canvas. Two modes: **Lego** (bricks as coloured blocks with studs = ports;
  click a port, then a compatible port, to snap) and **Structure** (Marvin-like 2D
  editor: atom tools, bond tools, rings, charges, erase, select/move).
* Right: inspector tabs — Propriétés, Groupes, Interactions, Réactions, Simulation.
* Bottom: equation editor (mhchem, live render, balance) and script console.
* UI language: French.
