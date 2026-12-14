# Référence du langage Structura

Structura comprend deux langages de texte :

1. la **syntaxe mhchem** (paquet LaTeX `mhchem`) pour écrire les équations chimiques, entre `\ce{...}` ;
2. **Structura-Pipe**, un langage de script ligne par ligne pour assembler des molécules, prédire des réactions et lancer des simulations. C'est une colle : il appelle des standards (SMILES, SMIRKS, Antimony, SBML, MOL, MRV) sans définir de notation chimique propre.

Les deux peuvent figurer dans un même fichier `.sp` : une ligne qui commence par `\ce{` est une équation.

Ce document suit l'implémentation (`crates/structura-lang/src/script.rs`). Les messages d'erreur sont dans la langue de l'interface.

---

## 0. Lancer un script

Depuis la racine du dépôt :

```sh
cargo run --release -p structura-cli -- run examples/glycolysis.sp
```

Autres sous-commandes de `structura-cli` :

| commande | rôle |
|---|---|
| `run <fichier.sp>` | exécute un script |
| `info <smiles\|fichier>` | descripteurs d'une molécule |
| `convert <entrée> --to smiles\|mol\|mrv` | conversion de format |
| `balance "Fe + O2 -> Fe2O3"` | équilibrage d'une équation |
| `predict <smiles> <smiles>...` | réactions prédites entre réactifs |
| `help` | aide complète |

Options (selon la commande) : `--ph <valeur>`, `--temp <kelvin>`, `--enzyme <nom>` (répétable), `--to <format>` pour `convert`, `--json`.

Le chemin passé à `load(...)` est relatif au dossier courant : lancez la commande depuis la racine du dépôt.

---

## 1. Équations chimiques (mhchem)

### 1.1 Forme générale

```
\ce{C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O}
```

Le contenu peut aussi être donné seul : `C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`. La fonction `balance("...")` accepte cette forme texte.

### 1.2 Flèches

| Syntaxe | Signification |
|---|---|
| `->` | réaction vers la droite |
| `<-` | réaction vers la gauche |
| `<=>` | équilibre |
| `<->` | mésomérie (résonance) |

Un texte placé entre crochets, au-dessus et au-dessous de la flèche :

```
\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}
\ce{G6P <=>[phosphoglucoisomerase] F6P}
```

Le premier crochet est le texte **au-dessus** (souvent une enzyme) ; le second, facultatif, est le texte **au-dessous** (cofacteur ou condition).

### 1.3 Espèces

| Exemple | Rôle |
|---|---|
| `SO4^2-` | sulfate, charge 2- |
| `Fe^3+` | fer(III), charge 3+ |
| `H2O(l)` | état physique entre parenthèses : `(s)`, `(l)`, `(g)`, `(aq)` |
| `Ca(OH)2` | groupe entre parenthèses, indice après la parenthèse |
| `CuSO4.5H2O` | hydrate : le point sépare l'eau de cristallisation |

### 1.4 Charges et coefficients

- `^+`, `^-` pour une charge unitaire ; `^2-`, `^3+` pour une charge multiple ; `^{3+}` (accolades) est équivalent à `^3+`.
- Un entier devant une espèce est son coefficient : `6 O2`, `2 H2O`. Sans coefficient, il vaut 1.

### 1.5 Espèces nommées

Les noms qui ne sont pas des formules (`ATP`, `ADP`, `G6P`, `Glc`, `Fru`...) sont résolus par la fonction `named` (voir 2.4). Leur composition n'est connue que s'ils sont dans la bibliothèque ou le catalogue. Un équilibrage ne peut porter sur une espèce non résolue que si toutes les autres espèces sont des formules.

### 1.6 Équilibrage

L'équilibrage cherche les **plus petits entiers positifs** qui équilibrent atomes et charges. Il échoue s'il n'existe pas de solution.

```
balance("C6H12O6 + O2 -> CO2 + H2O")
```

donne `C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`.

```
balance("MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O")
```

donne `MnO4^- + 5 Fe^2+ + 8 H+ -> Mn^2+ + 5 Fe^3+ + 4 H2O` (les charges sont comptées).

### 1.7 Rendus

Une équation peut être affichée en mhchem (`\ce{...}`), en LaTeX sans mhchem (`\mathrm{...} \rightarrow ...`), en Unicode (`C₆H₁₂O₆ + 6 O₂ → 6 CO₂ + 6 H₂O`), ou en segments de texte enrichi pour l'interface.

---

## 2. Structura-Pipe

### 2.1 Grammaire

```
stmt   := 'env' clé=valeur ...           conditions (voir 2.2)
        | identifiant '=' expr           affectation ; la molécule est aussi gardée dans l'espace de travail
        | expr                           évaluée, résultat affiché
        | '\ce{...}'                     équation : analysée, équilibrée, affichée
expr   := primaire ('|' appel)* ['as' "Nom"]
```

Règles :

- `#` commence un commentaire jusqu'à la fin de la ligne. Dans un modèle Antimony, le commentaire est `//`.
- Chaînes entre guillemets doubles. Une chaîne entre triples guillemets (`"""..."""`) peut couvrir plusieurs lignes ; elle sert au texte Antimony.
- **Pipe** : `x | f(a, b)` équivaut à `f(x, a, b)`. La valeur à gauche devient le premier argument.
- **`as "Nom"`** donne un nom d'affichage à une expression (par exemple à un SMILES).
- Les variables sont conservées d'une exécution à l'autre dans l'espace de travail.

```
mal = brick("glucose") | snap("O4", brick("glucose"), "C1")
# équivaut à
mal = snap(brick("glucose"), "O4", brick("glucose"), "C1")
```

Les noms de fonctions et les mots-clés existent dans les trois langues (voir 2.5).

### 2.2 Environnement : `env`

```
env temp=310.15 ph=7.4 enzymes=[hexokinase, phosphofructokinase]
```

Chaque clé ne se modifie que pour les commandes qui suivent. Valeurs par défaut entre parenthèses.

| Clé (alias) | Valeur | Rôle |
|---|---|---|
| `temp` (`t`, `temperature`) | nombre, kelvin (310.15) | température |
| `temp_c` (`tempc`, `celsius`) | nombre, °C | température en degrés Celsius |
| `ph` (7.4) | nombre entre 0 et 14 | pH |
| `dielectric` (`epsilon`, 78.4) | nombre | constante diélectrique du solvant |
| `ionic` (`ionic_strength`, `i`, 0.15) | nombre ≥ 0, mol/L | force ionique |
| `mg` (`magnesium`, vrai) | `true`/`false`, `vrai`/`faux`, `oui`, `1`... | présence de Mg²⁺ (requis par les kinases avec ATP) |
| `enzymes` (`enzyme`) | liste ou nom seul | enzymes présentes ; elles abaissent l'énergie d'activation des règles qui les citent |
| `lang` (`langue`, `idioma`, `language`) | `en`, `fr`, `es` | langue de l'interface et des messages |

`env` sans clé inconnue : une clé non reconnue produit une erreur.

### 2.3 Fonctions : molécules et briques

Les arguments entre crochets sont facultatifs.

#### `smiles(texte)` → molécule

Lit un SMILES. Le nom par défaut est le texte lui-même ; `as` le remplace.

```
fru = smiles("OCC1(O)OC(CO)C(O)C1O") as "D-Fructose"
```

#### `named(nom)` → molécule

Résout un nom dans cet ordre : bibliothèque de molécules nommées ; alias intégrés (par exemple `ATP`) ; catalogue PubChem (611 molécules) par **nom exact** ou par **numéro CID** ; enfin, si un seul nom de la bibliothèque contient le texte donné, celui-ci.

```
glc = named("D-Glucose")
aspirine = named("2244")          # CID PubChem
```

#### `brick(id)` → assemblage

Prend une brique de la bibliothèque intégrée. L'identifiant peut être l'identifiant complet (`aa-glycine`), la forme courte (`glycine`, qui essaie aussi le préfixe `aa-`), ou le nom exact de la brique. Liste des briques : `bricks()`.

```
gly = brick("glycine")            # = brick("aa-glycine")
```

Ports courants : sucres `C1` (électrophile, carbone anomérique), `O2`, `O3`, `O4`, `O6` (nucléophiles) ; acides aminés `N-term` (nucléophile) et `C-term` (électrophile).

#### `snap(port_a, autre, port_b)` → assemblage

S'applique à un assemblage (appelé par pipe). Le port `port_a` de l'assemblage est lié au port `port_b` de `autre`. Les ports doivent être compatibles : un **nucléophile** avec un **électrophile**, ou deux **génériques**, ou un générique avec un nucléophile. La condensation retire les atomes partants et libère une molécule d'**H₂O** (le message « Condensation : H2O libéré(e). » est affiché).

```
dipep = brick("glycine") | snap("C-term", brick("alanine"), "N-term")
```

Erreurs typiques : `snap: no such port` (port inexistant), `snap: incompatible ports` (ports non compatibles).

#### `bricks()` → texte

Liste les briques disponibles, avec leur identifiant, leur nom, leur catégorie et leurs ports.

#### `formula(m)` → texte

Formule brute de la molécule (ordre de Hill), par exemple `C6H12O6`.

#### `mass(m)` → texte

Masse molaire, avec l'unité : `180.156 g/mol`.

#### `export(m, format)` → texte

Représentation textuelle de la molécule. Formats : `"smiles"` (alias `"smi"`), `"mol"` (alias `"molfile"`, molfile V2000), `"mrv"` (alias `"marvin"`, XML Marvin). Autre format : erreur.

```
export(g6p, "mol")
```

### 2.4 Fonctions : analyse et réactions

#### `info(m)` → texte

Descripteurs : formule, masse molaire, charge nette, atomes lourds, donneurs et accepteurs de liaisons hydrogène, liaisons rotatables, cycles, cycles aromatiques, TPSA, logP, moment dipolaire, violations de Lipinski.

#### `groups(m)` → texte

Groupes fonctionnels détectés, avec leur atome central. Alias : `groupes`, `grupos`.

#### `interact(a[, b])` → texte

Rapport d'interactions non covalentes entre `a` et `b`. Avec un seul argument, il s'agit des interactions **intramoléculaires**. Chaque interaction donne son type, son énergie (kJ/mol), sa probabilité de Boltzmann et une explication ; le rapport ajoute la probabilité de liaison et une constante de dissociation.

#### `react(a[, b])` → molécule

Produit principal de la voie la plus probable entre un ou deux réactifs. Si aucune réaction n'est prédite, erreur. La réaction retenue et sa probabilité sont affichées.

```
g6p = react(glc, atp)
```

#### `predict(a, b, ...)` → liste de réactions

Énumère les réactions possibles entre 1 à 8 réactifs et les classe par probabilité. Chaque voie donne la règle, l'équation, ΔG (kJ/mol), l'énergie d'activation, la constante de vitesse (Eyring, s⁻¹), K_eq et la probabilité parmi les voies concurrentes.

```
predict(glc, atp)
```

#### `balance("équation")` → équation

Équilibre une équation en texte simple et l'affiche (voir 1.6).

#### `simulate(nom=quantité, ..., t=s, seed=, samples=, steps=)` → simulation

Simulation stochastique de Gillespie des molécules de l'espace de travail. Chaque argument nommé donne le **nombre initial de molécules** d'une variable. Options :

| option | défaut | rôle |
|---|---|---|
| `t` (`time`, `temps`) | 10 | durée simulée, en secondes |
| `seed` (`graine`) | 42 | graine du générateur aléatoire |
| `samples` (`echantillons`) | 200 | nombre de points enregistrés |
| `steps` (`pas`) | 200000 | nombre maximal d'événements |

La sortie donne les effectifs finaux et le nombre de déclenchements de chaque règle.

```
simulate(glc=1000, atp=1000, t=10)
```

### 2.5 Fonctions : réseaux réactionnels

Un **réseau** est un modèle cinétique (Antimony ou SBML) avec des concentrations en mM, simulé en ODE (déterministe) ou SSA (stochastique).

#### `antimony("""...""")` → réseau

Analyse un modèle Antimony écrit dans le script.

#### `load(chemin)` → réseau

Charge un fichier `.ant`, `.antimony` (Antimony) ou `.sbml` / `.xml` (SBML). Le format est déduit de l'extension, sinon du contenu.

#### `equations(réseau)` → affichage

Affiche chaque réaction du réseau en mhchem.

#### `simulate_network(réseau, t=, samples=, method=, volume=, seed=)` → simulation

| option | défaut | rôle |
|---|---|---|
| `t` (`time`, `temps`, `tiempo`) | 10 | durée, en secondes |
| `samples` (`echantillons`, `muestras`) | 50 | nombre de points (minimum 2) |
| `method` (`methode`, `método`, `metodo`) | `"ode"` | `"ode"` (déterministe) ou `"ssa"` (stochastique) |
| `volume` (`volumen`) | 1e-15 | volume en litres, utilisé par SSA pour convertir mM en nombre de molécules |
| `seed` (`graine`, `semilla`) | 42 | graine (SSA) |

```
simulate_network(net, t=60, samples=60, method="ode")
simulate_network(net, t=10, samples=50, method="ssa", volume=1e-15)
```

#### `export_network(réseau, format)` → texte

Écrit le réseau au format `"antimony"` (alias `"ant"`) ou `"sbml"` (alias `"xml"`). Autre format : erreur.

#### `network(predict(...), nom=concentration, ...)` → réseau

Construit un réseau à partir des réactions prédites par `predict`. Chaque argument nommé donne la concentration initiale, en mM, d'une molécule. Alias : `reseau`, `red`, `to_network`.

```
net = network(predict(glc, atp), glc=5, atp=2)
```

#### `library()` → texte

Liste les molécules nommées disponibles pour `named`.

### 2.6 Mots-clés et alias dans les trois langues

Chaque fonction peut être appelée par son nom anglais ou par un alias français ou espagnol. Les formes suivantes sont équivalentes.

| anglais | français | espagnol |
|---|---|---|
| `named` | `nom` | `nombrado`, `nombre` |
| `brick` | `brique`, `bloque` | — |
| `bricks` | `briques`, `bloques` | — |
| `react` | `reagir`, `réagir` | `reaccionar` |
| `groups` | `groupes` | `grupos` |
| `interact` | `interactions` | `interactuar`, `interacciones` |
| `predict` | `predire`, `prédire` | `predecir` |
| `balance` | `equilibrer`, `équilibrer` | `equilibrar` |
| `export` | `exporter` | `exportar` |
| `formula` | `formule` | `fórmula` |
| `mass` | `masse` | `masa` |
| `simulate` | `simuler` | `simular` |
| `library` | `bibliotheque`, `bibliothèque` | `biblioteca` |
| `equations` | — | `ecuaciones` |
| `load` | `charger` | `cargar` |
| `export_network` | `export_net`, `exporter_reseau` | `exportar_red` |
| `simulate_network` | `simulate_net`, `simulate_reseau` | `simulate_red` |
| `network` | `reseau`, `red`, `to_network` | — |

Les options de `simulate`, `simulate_network` et `env` ont aussi des alias (voir les tableaux de 2.2 à 2.5). Les mots-clés `as` et `env` restent identiques. Les clés `lang` (`en`, `fr`, `es`) de `env` changent la langue de l'interface.

### 2.7 Erreurs

Une erreur indique la ligne et le message, dans la langue courante :

```
line 4: snap: no such port
```

L'exécution s'arrête à la première erreur.

### 2.8 Exemples fournis

| Fichier | Contenu |
|---|---|
| `examples/glycolysis.sp` | phase préparatoire de la glycolyse (étapes 1 à 4), avec `named`, `smiles`, `react`, `predict`, `simulate` |
| `examples/lego_peptide.sp` | tripeptide Gly-Ala-Ser par `snap` |
| `examples/disaccharides.sp` | maltose, lactose, saccharose par `snap` |
| `examples/balancing.sp` | équations mhchem et équilibrage, dont redox |
| `examples/interactions.sp` | interactions glucose–eau et pont salin selon le pH (`env`) |
| `examples/network.sp` | modèle Antimony, simulation ODE et SSA, export SBML |
| `examples/glycolysis.ant` | modèle Antimony de la glycolyse (cinétique de Michaelis-Menten) |

---

## 3. Fichier de règles de réaction (SMIRKS)

Les règles de réaction utilisées par `predict` et l'onglet Réactions sont dans `crates/structura-sim/rules/biochem.rules`. Le fichier est **intégré au programme** : après modification, il faut recompiler. Il peut aussi être lu à la volée par l'API (`RuleSet::parse`).

### 3.1 Structure

Un bloc par règle, introduit par `[identifiant]`. Les lignes sont `clé = valeur`. `#` commence un commentaire ; les lignes vides sont ignorées.

```
[phosphorylation_atp]
name.en = Phosphorylation of an alcohol by ATP
name.fr = Phosphorylation d'un alcool par l'ATP
name.es = Fosforilación de un alcohol por ATP
desc.en = Nucleophilic attack of the alcohol on the γ-phosphate of ATP (Mg²⁺).
class = Kinase
enzymes = hexokinase, glucokinase, fructokinase, galactokinase
ea_uncatalyzed = 110.0
ea_catalyzed = 48.0
delta_g0 = -16.7
smirks = [CH2;X4;!$(C([OH])O):1][OH:2].[P:4](=[O:5])([OH:6])([OH:3])[O:7][P:8](=[O:9])[O:10][P:11]>>[CH2:1][O:2][P:4](=[O:5])([OH:6])[OH:3].[OH:7][P:8](=[O:9])[O:10][P:11]
```

### 3.2 Clés

| clé | obligatoire | rôle |
|---|---|---|
| `name.en`, `name.fr`, `name.es` | oui (en au minimum) | nom affiché ; l'anglais sert de repli |
| `desc.en`, `desc.fr`, `desc.es` | non | description courte du mécanisme |
| `class` | oui | classe de réaction (par exemple `Kinase`, `Isomérase`) ; la classe `Kinase` nécessite Mg²⁺ pour être catalysée |
| `enzymes` | non | liste séparée par des virgules, noms exacts (sans distinction de casse) |
| `ea_uncatalyzed`, `ea_catalyzed` | oui | énergies d'activation, kJ/mol |
| `delta_g0` | oui | énergie libre standard ΔG°', kJ/mol |
| `smirks` | oui | transformation SMIRKS (voir 3.3) |
| `parent` | non | numéro du motif réactif dont la molécule donne les noms des produits |
| `prodN.en`, `prodN.fr`, `prodN.es` | non | nom du N-ième produit ; `{1}` et `{2}` désignent les noms des molécules des motifs 1 et 2 |
| `cofactor_in`, `cofactor_out` | non | cofacteurs consommés ou produits, par exemple `NAD+` / `NADH` |
| `extra_out` | non | petits produits supplémentaires, séparés par des virgules, par exemple `H+` |
| `product_exclude` | non, répétable | motif SMARTS : écarte les issues où un produit correspond |
| `catalysis_needs` | non | `phosphate` : les enzymes n'agissent que sur des substrats phosphorylés |
| `reversible = true` | non | crée aussi la règle `<id>_rev` avec les deux côtés échangés |

### 3.3 Format SMIRKS

- Chaque atome du motif réactif et des produits doit porter un **numéro de correspondance** `:n`, sauf s'il est supprimé.
- Un motif réactif `[OH2]` désigne l'eau du solvant (implicite) ; l'eau produite est retirée de la liste des produits.
- Les règles de Structura gardent la priorité sur les étapes de glycolyse codées en Rust (hexokinase, PFK-1, aldolase...).

### 3.4 Utiliser le jeu de règles en Rust

| fonction | rôle |
|---|---|
| `RuleSet::builtin()` | règles intégrées |
| `RuleSet::parse(texte)` | lit un autre fichier de règles |
| `merge(autre)` | fusionne deux jeux |
| `rules()`, `get(id)`, `to_text()` | inspection et écriture |

Les erreurs de règles indiquent la ligne et la nature de l'erreur (syntaxe, clé inconnue, SMIRKS invalide).
