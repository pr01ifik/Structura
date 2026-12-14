# Référence du langage Structura

Structura comprend deux langages de texte :

1. la **syntaxe mhchem** (LaTeX, paquet `mhchem`) pour écrire les équations chimiques, entre `\ce{...}` ;
2. **Structura-Pipe**, un langage de script ligne par ligne pour assembler des molécules à partir de briques, prédire des réactions et lancer des simulations.

Les deux peuvent apparaître dans un même fichier `.sp` : une ligne qui commence par `\ce{` est traitée comme une équation.

> **Statut.** Ce document décrit la syntaxe visée, telle qu'elle est définie dans `docs/ARCHITECTURE.md`. Les signatures des fonctions de Structura-Pipe sont celles de l'architecture ; les points non tranchés sont signalés par une note « à confirmer ».

---

## 1. Équations chimiques (mhchem)

### 1.1 Forme générale

Une équation s'écrit entre `\ce{...}` :

```
\ce{C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O}
```

Le contenu entre accolades peut aussi être donné seul (`C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`) ; `parse_equation` accepte les deux formes.

### 1.2 Flèches

| Syntaxe | Signification |
|---|---|
| `->` | réaction vers la droite (`Arrow::Forward`) |
| `<-` | réaction vers la gauche (`Arrow::Backward`) |
| `<=>` | équilibre (`Arrow::Equilibrium`) |
| `<->` | mésomérie / résonance (`Arrow::Resonance`) |

Un texte peut être placé au-dessus et au-dessous de la flèche, entre crochets :

```
\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}
\ce{G6P <=>[phosphoglucoisomerase] F6P}
```

- le premier crochet est le texte **au-dessus** (souvent une enzyme) ;
- le second, facultatif, est le texte **au-dessous** (souvent un cofacteur ou une condition).

### 1.3 Espèces : formules, états, hydrates

| Exemple | Rôle |
|---|---|
| `SO4^2-` | sulfate, charge 2- |
| `Fe^3+` | fer(III), charge 3+ |
| `H2O(l)` | état physique entre parenthèses : `(s)`, `(l)`, `(g)`, `(aq)` |
| `Ca(OH)2` | groupe entre parenthèses, indice après la parenthèse |
| `CuSO4.5H2O` | hydrate : le point sépare l'eau de cristallisation |

### 1.4 Charges

- `^+` et `^-` pour une charge unitaire ;
- `^2-`, `^3+` pour une charge multiple ;
- `^{3+}` (accolades) est accepté et équivalent à `^3+`.

### 1.5 Coefficients

Un entier placé devant une espèce est son coefficient stœchiométrique : `6 O2`, `2 H2O`. Sans coefficient, il vaut 1.

### 1.6 Espèces nommées

Les noms qui ne sont pas des formules (`ATP`, `ADP`, `G6P`, `Glc`, `Fru`...) sont résolus dans la bibliothèque de molécules nommées (`named_molecules()`). Leur composition n'est connue que si la bibliothèque la fournit. Un équilibrage portant sur une espèce non résolue n'est donc possible que si toutes les autres espèces sont des formules.

### 1.7 Équilibrage

`Equation::balance` cherche les **plus petits entiers positifs** qui équilibrent à la fois les atomes et la charge. Il échoue (`Err`) s'il n'existe pas de solution.

```
\ce{C6H12O6 + O2 -> CO2 + H2O}
balance("C6H12O6 + O2 -> CO2 + H2O")
```

Résultat : `C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`.

Un exemple d'oxydo-réduction en milieu acide, où les électrons ne sont pas écrits, est équilibré à partir des charges :

```
balance("MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O")
```

Résultat : `MnO4^- + 5 Fe^2+ + 8 H+ -> Mn^2+ + 5 Fe^3+ + 4 H2O`.

### 1.8 Rendus

Une équation équilibrée peut être affichée :

- en **mhchem** (`to_mhchem`) : `\ce{...}` ;
- en **LaTeX** sans mhchem (`to_latex`) : `\mathrm{...} \rightarrow ...` ;
- en **Unicode** avec indices et exposants (`to_unicode`) : `C₆H₁₂O₆ + 6 O₂ → 6 CO₂ + 6 H₂O` ;
- en **segments de texte** (`to_runs`) pour l'éditeur de la GUI.

---

## 2. Structura-Pipe

### 2.1 Règles générales

- Un fichier est lu **ligne par ligne**, de haut en bas.
- `#` commence un commentaire jusqu'à la fin de la ligne.
- Une affectation lie un résultat à un nom : `glc = named("D-Glucose")`.
- Les noms sont des identifiants : lettres, chiffres, `_`.
- Une ligne qui n'est pas une affectation et ne commence pas par `\ce{` est une **commande** ; ses sorties (texte, molécules, équations, réactions) sont affichées dans l'ordre.
- Le **pipe** `x | f(args)` est équivalent à `f(x, args)` : la valeur à gauche devient le premier argument.

```
mal = brick("glucose") | snap("O4", brick("glucose"), "C1")
# équivaut à
mal = snap(brick("glucose"), "O4", brick("glucose"), "C1")
```

### 2.2 Environnement : `env`

```
env temp=310.15 ph=7.4 enzymes=[hexokinase, phosphofructokinase]
```

| Clé | Type | Défaut | Signification |
|---|---|---|---|
| `temp` | nombre | 310.15 | température en kelvin (37 °C) |
| `ph` | nombre | 7.4 | pH |
| `enzymes` | liste | vide | enzymes présentes ; elles abaissent l'énergie d'activation des règles qui les citent |

`env` modifie l'environnement courant ; les commandes qui suivent l'utilisent (`predict`, `interact`, `simulate`...). Une nouvelle ligne `env` remplace la valeur de la clé indiquée. (À confirmer : l'implémentation prévoit aussi des clés pour la constante diélectrique, la force ionique et le Mg²⁺ — elles existent dans l'environnement Rust mais leur nom en script n'est pas encore fixé.)

### 2.3 Liste des fonctions

Les arguments entre crochets `[ ]` sont facultatifs. « Molécule » désigne un objet `Molecule` ; « assemblage » une brique en cours de construction.

#### `env(clé=valeur, ...)`

Définit les conditions physico-chimiques (voir 2.2).

```
env temp=310.15 ph=7.4
```

#### `named(nom)` → molécule

Charge une molécule de la bibliothèque nommée (`named_molecules()`).

```
glc = named("D-Glucose")
atp = named("ATP")
```

#### `smiles(texte) [as "nom"]` → molécule

Construit une molécule à partir d'un SMILES. `as "nom"` donne un nom d'affichage.

```
fru = smiles("OCC1(O)OC(CO)C(O)C1O") as "D-Fructose"
```

#### `brick(id)` → assemblage

Prend une brique de la bibliothèque intégrée (`builtin_bricks()`) : sucres, acides aminés, nucléotides, groupes fonctionnels. Les ports ont des noms (`C1`, `O4`, `N-term`, `C-term`...).

```
gly = brick("glycine")
```

#### `snap(port_a, autre, port_b)` → assemblage

Assemble `autre` sur l'assemblage courant : le port `port_a` de l'assemblage et le port `port_b` de `autre` forment une liaison. Les ports doivent être compatibles (nucléophile + électrophile, ou générique + générique/nucléophile). Pour une condensation, les atomes partants sont retirés et une molécule d'**H₂O** est libérée.

```
dipep = brick("glycine") | snap("C-term", brick("alanine"), "N-term")
```

#### `react(a, b)` → molécule

Renvoie le **produit principal** de la voie la plus probable entre les réactifs `a` et `b` (voir `predict`).

```
g6p = react(glc, atp)
```

#### `info(m)` → texte

Affiche les descripteurs de la molécule : formule, masse molaire, charge nette, nombre d'atomes lourds, donneurs et accepteurs de liaisons hydrogène, liaisons rotatables, cycles, cycles aromatiques, surface polaire (TPSA), logP estimé, moment dipolaire et violations de la règle de Lipinski.

```
info(g6p)
```

#### `groups(m)` → texte

Liste les groupes fonctionnels détectés (alcool primaire, cétone, acide carboxylique, ester, amide, phosphate monoester, etc.), avec leur atome central.

```
groups(f6p)
```

#### `interact(a, b)` → texte

Rapport des interactions non covalentes entre deux molécules : liaisons hydrogène, pont salin, Van der Waals, empilement π, effet hydrophobe, etc. Pour chaque interaction : énergie typique (kJ/mol), probabilité de Boltzmann, explication. Le rapport donne aussi la probabilité de liaison du complexe et une constante de dissociation estimée.

```
interact(glc, named("Water"))
```

#### `predict(a, b, ...)` → texte

Énumère les réactions possibles entre les réactifs et les classe par **probabilité**. Chaque voie indique : la règle utilisée, l'équation mhchem, ΔG (kJ/mol), l'énergie d'activation, la constante de vitesse (Eyring, s⁻¹), K_eq et la probabilité relative parmi les voies concurrentes.

```
predict(glc, atp)
```

#### `balance("équation")` → texte

Équilibre une équation écrite en texte simple et renvoie la forme équilibrée (voir 1.7).

```
balance("C6H12O6 + O2 -> CO2 + H2O")
```

#### `simulate(nom=n, ..., t=secondes)` → texte

Lance une simulation stochastique de Gillespie. Chaque argument nommé donne le nombre initial de molécules d'une espèce (le nom doit correspondre à une variable). `t` est la durée simulée, en secondes. La sortie donne les effectifs finaux et le nombre de déclenchements de chaque règle.

```
simulate(glc=1000, atp=1000, t=10)
```

#### `export(m, format)` → texte

Renvoie la représentation textuelle de la molécule. Formats : `"smiles"`, `"mol"` (molfile V2000), `"mrv"` (Marvin XML).

```
export(g6p, "mol")
```

### 2.4 Exemples

Une chaîne complète :

```
env temp=310.15 ph=7.4 enzymes=[hexokinase]
glc  = named("D-Glucose")
atp  = named("ATP")
g6p  = react(glc, atp)
\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}
predict(glc, atp)
simulate(glc=1000, atp=1000, t=10)
```

Les fichiers d'exemple du dépôt, dans le dossier `examples/` :

| Fichier | Contenu |
|---|---|
| `glycolysis.sp` | phase préparatoire de la glycolyse (étapes 1 à 4) |
| `lego_peptide.sp` | tripeptide Gly-Ala-Ser assemblé par `snap` |
| `disaccharides.sp` | maltose, lactose, saccharose par `snap` |
| `balancing.sp` | équations mhchem et équilibrage, dont redox |
| `interactions.sp` | interactions glucose–eau et pont salin acétate/ammonium selon le pH |

### 2.5 Erreurs

Une erreur donne le numéro de ligne et un message :

```
line 4: port "C-term" not found on brick "serine"
```

L'exécution s'arrête à la première erreur.
