# Guide d'utilisation de Structura

Ce guide décrit l'interface graphique de Structura (application `structura`). L'interface est en français.

> Les zones et onglets décrits ici suivent la disposition prévue dans `docs/ARCHITECTURE.md`. Certains détails (raccourcis, menus exacts) peuvent évoluer pendant le développement.

---

## 1. Vue d'ensemble

L'écran se découpe en cinq zones :

```
┌──────────────────────────────────────────────────────────────┐
│ Barre supérieure : Fichier · Édition · Affichage · Aide       │
├──────────┬───────────────────────────────────┬───────────────┤
│ Palette  │                                   │ Inspecteur    │
│ de       │   Zone de dessin                  │ Propriétés    │
│ briques  │   (mode Lego ou mode Structure)   │ Groupes       │
│          │                                   │ Interactions  │
│          │                                   │ Réactions     │
│          │                                   │ Simulation    │
├──────────┴───────────────────────────────────┴───────────────┤
│ Éditeur d'équations (mhchem)  │  Console de script           │
└──────────────────────────────────────────────────────────────┘
```

| Zone | Rôle |
|---|---|
| Barre supérieure | menus Fichier, Édition, Affichage, Aide |
| Gauche : palette | briques Lego par catégorie, avec recherche |
| Centre : zone de dessin | molécules, en mode Lego ou en mode Structure |
| Droite : inspecteur | cinq onglets d'analyse de la molécule sélectionnée |
| Bas : éditeur et console | équation mhchem, et console de script Structura-Pipe |

---

## 2. Barre supérieure

### Menu Fichier

- **Ouvrir** : charge un fichier de molécules (`.mrv`, `.mol`, `.sdf`, `.smi`).
- **Importer** : importe des molécules depuis un fichier, en détectant le format automatiquement.
- **Coller depuis Marvin JS** : lit le contenu du presse-papiers (MRV, molfile ou SMILES) et ajoute les molécules à la zone de dessin.
- **Exporter** : écrit la molécule courante en SMILES, en molfile ou en MRV.

### Menus Édition, Affichage, Aide

Les menus Édition, Affichage et Aide regroupent les commandes d'édition, les options d'affichage et la documentation. Leur contenu détaillé est fixé pendant le développement.

---

## 3. Palette de briques (gauche)

La palette liste les **briques Lego** de la bibliothèque intégrée, rangées par catégorie (par exemple « Sucres », « Acides aminés », « Groupes fonctionnels »). Le champ de recherche en haut filtre la liste par nom.

Pour utiliser une brique, on la fait glisser vers la zone de dessin, ou on la sélectionne puis on clique sur la zone de dessin.

---

## 4. Zone de dessin (centre)

La zone de dessin a deux modes, choisis par un bouton de bascule.

### 4.1 Mode Lego

En mode Lego, chaque brique apparaît comme un bloc coloré. Ses **ports** sont dessinés comme des tenons (« studs ») :

1. cliquer sur un port d'une brique ;
2. cliquer sur un port **compatible** d'une autre brique.

Les deux pièces s'assemblent et la liaison se forme. Si la liaison est une condensation, la petite molécule libérée (le plus souvent H₂O) est signalée. Les ports incompatibles ne réagissent pas.

Types de ports :

| Port | Rôle | Exemple |
|---|---|---|
| nucléophile | cède un doublet, perd un H | –OH, –NH₂, –SH, oxygène de phosphate |
| électrophile | garde sa liaison, perd les atomes partants | carbone anomérique, carboxyle, acide phosphorique |
| générique | liaison simple, chaque côté perd un H | liaison C–C |

Un nucléophile et un électrophile forment une condensation : liaison glycosidique, ester, liaison peptidique, phosphoester, liaison phosphoanhydride.

### 4.2 Mode Structure

Le mode Structure est un éditeur 2D de type MarvinSketch :

- **outils d'atomes** : choisir et placer un élément ;
- **outils de liaison** : simple, double, triple, aromatique ;
- **cycles** : insérer un cycle prédéfini ;
- **charges** : ajouter ou retirer une charge sur un atome ;
- **gomme** : supprimer un atome ou une liaison ;
- **sélection et déplacement** : sélectionner une partie de la molécule et la déplacer.

Les hydrogènes sont implicites : Structura les calcule à partir de la valence de chaque élément, de la charge et des radicaux. Ils n'ont donc pas besoin d'être dessinés.

---

## 5. Inspecteur (droite)

L'inspecteur analyse la molécule sélectionnée. Il comporte cinq onglets.

| Onglet | Contenu |
|---|---|
| **Propriétés** | formule brute, masse molaire, charge nette, atomes lourds, donneurs et accepteurs de liaisons hydrogène, liaisons rotatables, cycles, TPSA, logP estimé, moment dipolaire, règle de Lipinski |
| **Groupes** | groupes fonctionnels détectés, avec l'atome central de chacun |
| **Interactions** | interactions non covalentes avec une autre molécule (ou intramoléculaires) : type, énergie, probabilité de Boltzmann, explication ; probabilité de liaison et constante de dissociation |
| **Réactions** | réactions prédites avec les réactifs choisis : règle, équation, ΔG, énergie d'activation, probabilité parmi les voies concurrentes |
| **Simulation** | paramètres d'une simulation stochastique (nombres initiaux, durée) et courbes d'effectifs dans le temps |

Les probabilités dépendent de la température et du pH de l'environnement courant (`env` dans la console).

---

## 6. Éditeur d'équations (bas, à gauche)

L'éditeur accepte une équation en syntaxe mhchem (voir `docs/LANGUAGE.md`). Il affiche le rendu en direct, avec indices et exposants.

- **Équilibrer** : calcule les plus petits coefficients entiers qui équilibrent atomes et charges. Les coefficients sont mis à jour dans l'équation.
- Le rendu peut être copié en mhchem (`\ce{...}`), en LaTeX ou en Unicode.

Exemple : saisir `C6H12O6 + O2 -> CO2 + H2O`, puis Équilibrer, donne `C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`.

---

## 7. Console de script (bas, à droite)

La console exécute des lignes de Structura-Pipe et affiche leur résultat : texte, molécule nommée, équation ou liste de réactions. Une erreur indique le numéro de ligne.

```
glc = named("D-Glucose")
info(glc)
predict(glc, named("ATP"))
```

Pour exécuter un fichier `.sp` entier sans interface, utilisez la version en ligne de commande : `cargo run --release -p structura-cli -- examples/glycolysis.sp` (voir `docs/LANGUAGE.md`, section 2).

---

## 8. Importer depuis Marvin JS

Structura lit trois formats produits par Marvin JS : **MRV** (XML), **MOL/SDF** et **SMILES**. Le format est détecté automatiquement.

### Méthode 1 : copier-coller

1. Dans Marvin JS, dessinez la molécule.
2. Utilisez la fonction d'export de Marvin JS et choisissez le format **MRV** ou **SMILES** (ou copiez la structure).
3. Dans Structura : `Fichier > Coller depuis Marvin JS`.

### Méthode 2 : glisser-déposer

1. Exportez la molécule depuis Marvin JS vers un fichier `.mrv` (ou `.mol`, `.sdf`).
2. Faites glisser le fichier dans la fenêtre de Structura.

Le fichier `examples/ethanol.mrv` du dépôt permet d'essayer la fonction. Le fichier `examples/glucose.mol` contient le β-D-glucopyranose, et `examples/glycolysis.smi` une liste d'intermédiaires de la glycolyse.

Les coordonnées 2D sont recalculées si le fichier n'en contient pas.

Ketcher, ChemDraw (MOL), JSME et les téléchargements PubChem sont lus de la même façon.

---

## 9. Premier parcours

1. Lancer `structura` (voir le `README.md`).
2. Dans la palette, rechercher « glucose » et faire glisser la brique sur la zone de dessin.
3. Faire glisser une deuxième brique « glucose ». Cliquer sur le port `O4` de la première, puis sur le port `C1` de la seconde : la liaison glycosidique se forme, un H₂O est libéré.
4. Ouvrir l'onglet **Propriétés** de l'inspecteur : la formule du maltose apparaît (C₁₂H₂₂O₁₁).
5. Ouvrir l'onglet **Groupes** pour voir les groupes conservés.
6. Dans l'éditeur, saisir `C12H22O11 + H2O -> 2 C6H12O6` pour vérifier l'hydrolyse.

---

## 10. Problèmes courants

| Symptôme | Cause probable |
|---|---|
| Les ports ne se connectent pas | les deux ports ne sont pas compatibles (deux nucléophiles, par exemple) |
| « molécule nommée introuvable » | le nom n'est pas dans la bibliothèque ; utilisez `smiles(...)` |
| Équation impossible à équilibrer | il n'existe pas de solution en entiers positifs ; vérifiez les espèces |
| Import Marvin JS vide | le fichier exporté ne contient pas de structure ; réexportez en MRV |
