# Structura

[English](README.md) · **Français** · [Español](README.es.md)

<p align="center"><img src="docs/img/icon.png" width="128" alt="Structura"></p>

<p align="center"><img src="docs/img/editor.png" alt="Éditeur Structura : palette de molécules, canevas 2D, inspecteur de propriétés et équations mhchem"></p>

<p align="center"><img src="docs/img/3d.png" width="49%" alt="Vue 3D : modèle boules et bâtons du D-glucose"> <img src="docs/img/lego.png" width="49%" alt="Mode Lego : briques à ports typés"></p>

**Structura** est une application de bureau écrite entièrement en Rust, multiplateforme (macOS, Windows, Linux), pour la chimie.

- **Des molécules comme des briques Lego.** Chaque fragment porte des *ports* typés (nucléophile, électrophile, générique). Deux ports compatibles s'assemblent : une condensation libère une petite molécule (H₂O pour une liaison glycosidique, peptidique, ester ou phosphoester). Les sucres, acides aminés et nucléotides se construisent ainsi.
- **Une vue 3D et une édition sûre.** Un modèle 3D tout-atomes est calculé et minimisé, puis exporté en XYZ ou PDB. Les éditeurs refusent les modifications qui violeraient la valence (carbone pentavalent, hydrogène divalent, oxygène neutre trivalent...).
- **Des effets probabilistes.** Structura estime les interactions intra- et intermoléculaires (liaisons hydrogène, ponts salins, Van der Waals, empilement π, effet hydrophobe) par des probabilités de Boltzmann, et classe les réactions possibles selon leur probabilité, à partir d'énergies d'activation et de constantes d'Eyring/Arrhenius.
- **Des règles de réaction éditables.** Les règles sont écrites en SMIRKS dans un fichier texte (`crates/structura-sim/rules/biochem.rules`), avec des noms en anglais, français et espagnol.
- **Des réseaux réactionnels.** Les modèles Antimony et SBML sont chargés, simulés en ODE (déterministe) ou par SSA (Gillespie, stochastique), et exportés.
- **Un catalogue de 611 molécules** (acides aminés, médicaments, sucres, lipides, nucléotides, vitamines...) issu de PubChem, et une **recherche en ligne** dans PubChem, ChEMBL et ChEBI.
- **Des équations en mhchem.** Les équations s'écrivent en syntaxe LaTeX `mhchem` (`\ce{...}`), sont équilibrées automatiquement et rendues en LaTeX, Unicode ou texte enrichi.
- **Un import depuis Marvin JS et les autres éditeurs.** Structura lit le MRV (XML), le MOL/SDF et le SMILES, par fichier, par glisser-déposer ou par le presse-papiers. Ketcher, ChemDraw, JSME et PubChem fonctionnent de la même façon.
- **Le langage Structura-Pipe.** Un langage de script ligne par ligne pour assembler des molécules, prédire des réactions et lancer des simulations, avec un opérateur pipe : `x | f(args)` équivaut à `f(x, args)`.
- **Trois langues.** L'interface est disponible en anglais (par défaut), en français et en espagnol.

Voir [docs/USER_GUIDE.md](docs/USER_GUIDE.md) pour le guide d'utilisation, [docs/LANGUAGE.md](docs/LANGUAGE.md) pour la référence du langage et [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) pour la conception.

> **Statut.** Le projet est en cours de développement.

## Pourquoi ces formats

Structura utilise des standards existants plutôt que d'inventer un langage de chimie :

| usage | standard |
|---|---|
| afficher et saisir les équations | mhchem (`\ce{...}`) |
| stocker et copier les structures | SMILES |
| écrire les règles de réaction | SMIRKS |
| échanger et simuler les réseaux cinétiques | Antimony / SBML |
| échanger les structures avec d'autres logiciels | MOL/SDF, MRV, XYZ, PDB |

Structura-Pipe ne fait que relier ces standards entre eux : il appelle les fonctions correspondantes et affiche les résultats.

## Architecture

Le projet est un espace de travail Cargo. Le cœur ne dépend pas de l'interface, et la même logique sert la GUI et la ligne de commande.

| crate | rôle | dépend de |
|---|---|---|
| `structura-core` | graphe moléculaire, tableau périodique, briques Lego (`Brick`, `Port`, `Assembly::snap`), perception des cycles, formats (SMILES, MOL/SDF, MRV), coordonnées 2D, modèle 3D (`geom3d`, export XYZ/PDB), contrôle de valence, SMARTS/SMIRKS, bibliothèque de briques, catalogue de 611 molécules, langues (`Lang`) | — |
| `structura-sim` | descripteurs, groupes fonctionnels, interactions non covalentes, règles de réaction (`RuleSet`, fichier `rules/biochem.rules`), cinétique Eyring/Arrhenius, simulation de Gillespie | core |
| `structura-lang` | équations mhchem (analyse, équilibrage, rendu), langage Structura-Pipe, réseaux réactionnels Antimony/SBML (ODE et SSA) | core, sim |
| `structura-net` | recherche et récupération en ligne : PubChem, ChEMBL, ChEBI (nom, formule, similarité, sous-structure) | core |
| `structura-app` | interface graphique egui/eframe, binaire `structura` | tous |
| `structura-cli` | interface en ligne de commande, binaire `structura-cli` | tous |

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

### Lancer l'interface graphique

```sh
cargo run --release
```

Le workspace ne contient qu'un seul binaire par défaut (`structura-app`), donc la commande ci-dessus lance la GUI. Le binaire produit est `target/release/structura`.

### Lancer la ligne de commande

```sh
cargo run --release -p structura-cli -- run examples/glycolysis.sp
```

Sous-commandes : `run <fichier.sp>`, `info`, `convert`, `balance`, `predict`. Lancer `cargo run --release -p structura-cli -- help` pour l'aide complète.

### Paquet macOS (.app)

```sh
scripts/bundle-macos.sh
```

Le script compile la GUI et crée `target/release/bundle/Structura.app`, avec un `Info.plist` (macOS 11 minimum) et une signature ad hoc.

### Tests

```sh
cargo build --release
cargo test --workspace
```

## Utilisation rapide

1. Lancer l'interface graphique (commande ci-dessus).
2. Ouvrir `examples/ethanol.mrv` par glisser-déposer : l'éthanol apparaît en 2D.
3. Ouvrir l'onglet **Propriétés** de l'inspecteur pour la formule et la masse molaire, et passer en mode **3D** pour voir le modèle.
4. Dans l'éditeur d'équations, saisir `C2H5OH + O2 -> CO2 + H2O` et cliquer sur **Équilibrer** : `C2H5OH + 3 O2 -> 2 CO2 + 3 H2O`.
5. Dans la console, exécuter `examples/lego_peptide.sp` pour assembler le tripeptide Gly-Ala-Ser par liaisons peptidiques.
6. Dans l'onglet **Réseau**, charger `examples/glycolysis.ant` pour simuler la phase préparatoire de la glycolyse.

Les exemples du dépôt :

| fichier | contenu |
|---|---|
| `examples/glycolysis.sp` | phase préparatoire de la glycolyse (étapes 1 à 4) |
| `examples/glycolysis.ant` | modèle Antimony de la glycolyse (cinétique de Michaelis-Menten) |
| `examples/network.sp` | chargement, simulation ODE et SSA, export SBML |
| `examples/lego_peptide.sp` | tripeptide Gly-Ala-Ser |
| `examples/disaccharides.sp` | maltose, lactose, saccharose |
| `examples/balancing.sp` | équations mhchem et équilibrage, dont redox |
| `examples/interactions.sp` | interactions glucose–eau et pont salin selon le pH |
| `examples/glucose.mol`, `examples/ethanol.mrv`, `examples/glycolysis.smi` | fichiers d'import |

## Recherche en ligne et confidentialité

L'onglet **En ligne** de la palette interroge PubChem, ChEMBL et ChEBI. Seul le texte saisi (nom, formule, SMILES pour la similarité ou la sous-structure) est envoyé à ces services publics, ainsi que le numéro CID de la molécule choisie pour la récupérer. Aucune autre donnée de l'utilisateur ni du document n'est transmise. Les requêtes portent le nom « Structura/0.1 » dans leur en-tête et PubChem est limité à 5 requêtes par seconde.

Les structures du catalogue proviennent de **PubChem (NCBI)**. Les données PubChem sont dans le domaine public ; leur source doit néanmoins être citée : « Structures from PubChem (https://pubchem.ncbi.nlm.nih.gov) ». ChEMBL et ChEBI ont leurs propres conditions d'utilisation, à consulter sur leurs sites.

## Intégration continue

- `.github/workflows/ci.yml` : tests (`cargo test --workspace`) et build release sur Ubuntu, macOS et Windows, à chaque push et pull request ;
- `.github/workflows/release.yml` : à chaque tag `v*`, compile le binaire `structura` pour Linux x86_64, Windows x86_64, macOS Apple Silicon et macOS Intel, puis publie les archives dans la release GitHub.

## Licence

Structura est distribué sous licence **MIT** ou **Apache-2.0**, au choix. Voir [LICENSE-MIT](LICENSE-MIT) et [LICENSE-APACHE](LICENSE-APACHE).

## Crédits

L'architecture de Structura (un cœur headless, un crate de langage à pipe, une CLI et une interface par-dessus) s'inspire de [Sculta](https://github.com/wrong-nebula/sculta), un noyau de CAO écrit en Rust. Aucun code de Sculta n'est réutilisé : tout est écrit à partir de zéro.
