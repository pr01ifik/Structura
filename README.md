# Structura

**Structura** est une application de bureau écrite entièrement en Rust, multiplateforme (macOS, Windows, Linux), pour la chimie.

- **Des molécules comme des briques Lego.** Chaque fragment porte des *ports* typés (nucléophile, électrophile, générique). Deux ports compatibles s'assemblent : une condensation libère une petite molécule (H₂O pour une liaison glycosidique, peptidique, ester ou phosphoester). Les sucres, acides aminés et nucléotides se construisent ainsi.
- **Des effets probabilistes.** Structura estime les interactions intra- et intermoléculaires (liaisons hydrogène, ponts salins, Van der Waals, empilement π, effet hydrophobe) avec des probabilités de Boltzmann, et classe les réactions possibles selon leur probabilité, à partir d'énergies d'activation et de constantes d'Eyring/Arrhenius. Une simulation stochastique (Gillespie) suit l'évolution des effectifs.
- **Des équations en mhchem.** Les équations s'écrivent en syntaxe LaTeX `mhchem` (`\ce{...}`), sont équilibrées automatiquement et rendues en LaTeX, Unicode ou texte enrichi.
- **Un import depuis Marvin JS et les autres éditeurs.** Structura lit le MRV (XML), le MOL/SDF et le SMILES, par fichier, par glisser-déposer ou par le presse-papiers (copier dans Marvin JS, coller dans Structura). Ketcher, ChemDraw, JSME et PubChem fonctionnent de la même façon.
- **Le langage Structura-Pipe.** Un langage de script ligne par ligne pour assembler des molécules, prédire des réactions et lancer des simulations, avec un opérateur pipe : `x | f(args)` équivaut à `f(x, args)`.

L'interface est en français. Voir [docs/USER_GUIDE.md](docs/USER_GUIDE.md) pour le guide d'utilisation et [docs/LANGUAGE.md](docs/LANGUAGE.md) pour la référence du langage.

> **Statut.** Le projet est en cours de développement. L'architecture décrite ici est la cible ; voir [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Architecture

Le projet est un espace de travail Cargo. Le cœur est indépendant de l'interface, et la même logique sert la GUI et la ligne de commande.

| crate | rôle | dépend de |
|---|---|---|
| `structura-core` | graphe moléculaire (`Molecule`, `Atom`, `Bond`), tableau périodique, briques Lego (`Brick`, `Port`, `Assembly::snap`), perception des cycles, formats (SMILES, MOL/SDF, MRV), coordonnées 2D, bibliothèque de briques intégrée | — |
| `structura-sim` | descripteurs, groupes fonctionnels, interactions non covalentes, règles de réaction, cinétique (Eyring/Arrhenius), simulation de Gillespie | core |
| `structura-lang` | équations mhchem (analyse, équilibrage, rendu), langage Structura-Pipe | core, sim |
| `structura-app` | interface graphique egui/eframe, binaire `structura` | tous |
| `structura-cli` | interface en ligne de commande sans fenêtre, binaire `structura-cli` | tous |

## Compilation

Il faut une toolchain Rust récente, installée avec [rustup](https://rustup.rs). La CI compile et teste le projet sur macOS, Windows et Linux.

### macOS

Aucune dépendance système supplémentaire n'est nécessaire. Installez les outils de ligne de commande Xcode si ce n'est pas déjà fait :

```sh
xcode-select --install
```

### Windows

Installez les outils de compilation Visual Studio (charge de travail « Développement desktop en C++ »), requis par la cible par défaut `x86_64-pc-windows-msvc` de rustup.

### Linux (Debian, Ubuntu)

Installez les bibliothèques requises par eframe (fenêtrage) et rfd (boîtes de dialogue de fichiers) :

```sh
sudo apt-get update
sudo apt-get install -y \
  libxkbcommon-dev libgtk-3-dev libxcb-render0-dev \
  libxcb-shape0-dev libxcb-xfixes0-dev libssl-dev \
  libwayland-dev libxkbcommon-x11-dev pkg-config
```

### Compiler et lancer

Interface graphique :

```sh
cargo run --release -p structura-app
```

Le binaire produit est `target/release/structura`. Le paquet `structura-app` est désigné explicitement car le workspace contient deux binaires par défaut, et `cargo run` sans `-p` ne sait pas lequel lancer.

Ligne de commande : exécuter un script Structura-Pipe.

```sh
cargo run --release -p structura-cli -- examples/glycolysis.sp
```

Compilation de tout le workspace et tests :

```sh
cargo build --release
cargo test --workspace
```

## Utilisation rapide

Un parcours court, à partir du dépôt :

1. Lancer l'interface graphique (commande ci-dessus).
2. Ouvrir `examples/ethanol.mrv` par glisser-déposer : l'éthanol apparaît en 2D.
3. Ouvrir l'onglet **Propriétés** de l'inspecteur pour la formule et la masse molaire.
4. Dans l'éditeur d'équations, saisir `C2H5OH + O2 -> CO2 + H2O` et cliquer sur **Équilibrer** : `C2H5OH + 3 O2 -> 2 CO2 + 3 H2O`.
5. Dans la console, exécuter `examples/lego_peptide.sp` pour assembler le tripeptide Gly-Ala-Ser par liaisons peptidiques.

Les autres exemples sont décrits dans [docs/LANGUAGE.md](docs/LANGUAGE.md) :

| fichier | contenu |
|---|---|
| `examples/glycolysis.sp` | phase préparatoire de la glycolyse (étapes 1 à 4) |
| `examples/lego_peptide.sp` | tripeptide Gly-Ala-Ser |
| `examples/disaccharides.sp` | maltose, lactose, saccharose |
| `examples/balancing.sp` | équations mhchem et équilibrage, dont redox |
| `examples/interactions.sp` | interactions glucose–eau et pont salin selon le pH |
| `examples/glucose.mol`, `examples/ethanol.mrv`, `examples/glycolysis.smi` | exemples de fichiers d'import |

## Intégration continue

Le dépôt contient deux workflows GitHub Actions :

- `.github/workflows/ci.yml` : tests (`cargo test --workspace`) et build release sur Ubuntu, macOS et Windows, à chaque push et pull request ;
- `.github/workflows/release.yml` : à chaque tag `v*`, compile le binaire `structura` pour Linux x86_64, Windows x86_64, macOS Apple Silicon et macOS Intel, puis publie les archives dans la release GitHub.

## Licence

Structura est distribué sous licence **MIT** ou **Apache-2.0**, au choix. Voir [LICENSE-MIT](LICENSE-MIT) et [LICENSE-APACHE](LICENSE-APACHE).

## Crédits

L'architecture de Structura (un cœur headless, un crate de langage à pipe, une CLI et une interface par-dessus) s'inspire de [Sculta](https://github.com/wrong-nebula/sculta), un noyau de CAO écrit en Rust. Aucun code de Sculta n'est réutilisé : tout est écrit à partir de zéro.
