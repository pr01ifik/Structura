# Guide d'utilisation de Structura

Ce guide décrit l'interface graphique de Structura (application `structura`).

> Les zones et onglets décrits ici suivent la disposition de `docs/ARCHITECTURE.md`. Certains détails (raccourcis, libellés exacts des menus) peuvent évoluer pendant le développement.

---

## 1. Langue

L'interface existe en **anglais** (par défaut), en **français** et en **espagnol**. Le choix se fait dans la barre supérieure, par le bouton **Langue** (infobulle « Langue »). Les messages d'erreur et de validation suivent la langue choisie.

Les mots-clés de Structura-Pipe ont aussi des alias dans les trois langues (`named` / `nom` / `nombrado`, `react` / `réagir` / `reaccionar`...). Voir `docs/LANGUAGE.md`.

---

## 2. Vue d'ensemble

```
┌──────────────────────────────────────────────────────────────┐
│ Barre supérieure : Fichier · Édition · Affichage · Aide · Langue │
├──────────┬───────────────────────────────────┬───────────────┤
│ Palette  │                                   │ Inspecteur    │
│ briques, │   Zone de dessin                  │ Propriétés    │
│ catalogue│   Lego · Structure · 3D           │ Groupes       │
│ En ligne │                                   │ Interactions  │
│          │                                   │ Réactions     │
│          │                                   │ Simulation    │
├──────────┴───────────────────────────────────┴───────────────┤
│ Équations · Script · Réseau                                  │
└──────────────────────────────────────────────────────────────┘
```

| Zone | Rôle |
|---|---|
| Barre supérieure | menus Fichier, Édition, Affichage, Aide ; choix de la langue ; choix du mode de dessin |
| Gauche : palette | briques Lego, catalogue PubChem, recherche en ligne (onglet **En ligne**) |
| Centre : zone de dessin | molécules en mode Lego, Structure ou 3D |
| Droite : inspecteur | cinq onglets d'analyse de la molécule sélectionnée |
| Bas : onglets | **Équations** (mhchem), **Script** (console Structura-Pipe), **Réseau** (réactions cinétiques) |

---

## 3. Barre supérieure

### Menu Fichier

- **Ouvrir** (`Ctrl+O`) : charge un fichier de molécules (`.mrv`, `.mol`, `.sdf`, `.smi`), un script Structura-Pipe (`.sp`), un réseau (`.ant`, `.sbml`, `.xml`) ou un projet Structura (`.structura`).
- **Enregistrer le projet** (`Ctrl+S`) : enregistre le projet Structura (`.structura`).
- **Importer** : importe des molécules depuis un fichier, le format étant détecté automatiquement.
- **Coller depuis Marvin JS** : lit le presse-papiers (MRV, molfile ou SMILES) et ajoute les molécules.
- **Exporter** : écrit la molécule courante en SMILES, molfile ou MRV.

### Modes de dessin

Trois modes, choisis dans la barre supérieure : **Lego**, **Structure** et **🧊 3D** (voir section 4).

### Menus Édition, Affichage, Aide

Ils regroupent les commandes d'édition, les options d'affichage et la documentation.

---

## 4. Zone de dessin

### 4.1 Mode Lego

Chaque brique apparaît comme un bloc coloré. Ses **ports** sont dessinés comme des tenons :

1. cliquer sur un port d'une brique ;
2. cliquer sur un port **compatible** d'une autre brique.

Les deux pièces s'assemblent. Si la liaison est une condensation, la petite molécule libérée (le plus souvent H₂O) est signalée. Les ports incompatibles ne réagissent pas.

| Port | Rôle | Exemple |
|---|---|---|
| nucléophile | cède un doublet, perd un H | –OH, –NH₂, –SH, oxygène de phosphate |
| électrophile | garde sa liaison, perd les atomes partants | carbone anomérique, carboxyle, acide phosphorique |
| générique | liaison simple, chaque côté perd un H | liaison C–C |

Un nucléophile et un électrophile forment une condensation : liaison glycosidique, ester, liaison peptidique, phosphoester, liaison phosphoanhydride.

### 4.2 Mode Structure

Éditeur 2D de type MarvinSketch :

- **outils d'atomes** : choisir et placer un élément ;
- **outils de liaison** : simple, double, triple, aromatique ;
- **cycles** : insérer un cycle prédéfini ;
- **charges** : ajouter ou retirer une charge ;
- **gomme** : supprimer un atome ou une liaison ;
- **sélection et déplacement**.

Les hydrogènes sont implicites : Structura les calcule à partir de la valence de chaque élément, de la charge et des radicaux.

**Contrôle de valence.** Structura refuse les modifications qui donneraient à un atome une valence impossible (carbone pentavalent, hydrogène divalent, oxygène neutre trivalent...). Un message indique l'atome concerné, sa valence obtenue et la valence maximale. Les éléments de la deuxième période suivent strictement la règle de l'octet ; P, S et les halogènes peuvent dépasser l'octet jusqu'à leur valence maximale (P 5, S 6, Cl/Br/I 7). Les métaux et gaz nobles ne sont pas contrôlés.

### 4.3 Mode 3D

Le mode **🧊 3D** affiche un modèle tout-atomes de la molécule sélectionnée, hydrogènes compris :

- **orbite** : glisser avec le bouton principal de la souris ;
- **zoom** : molette ;
- **déplacement** : glisser avec le bouton secondaire.

Le calcul prend un instant (message « Calcul de la géométrie 3D… »), puis le modèle s'affiche.

Dans le panneau **Vue 3D**, les boutons **Exporter XYZ** et **Exporter PDB** enregistrent la géométrie dans un fichier. Le format XYZ ne contient que les éléments et les coordonnées ; le format PDB (HETATM et CONECT) contient aussi les liaisons.

---

## 5. Palette (gauche)

### 5.1 Briques

La palette liste les **briques Lego** de la bibliothèque intégrée, rangées par catégorie (sucres, acides aminés, nucléotides, groupes fonctionnels...). Le champ de recherche filtre par nom. Pour utiliser une brique, on la fait glisser vers la zone de dessin, ou on la sélectionne puis on clique dans la zone.

### 5.2 Catalogue PubChem

La palette propose aussi un **catalogue de 611 molécules** issues de PubChem, réparties en 11 catégories : acides aminés, médicaments, minéraux (inorganique), lipides, métabolisme, produits naturels, neurotransmetteurs et hormones, nucléotides, solvants et réactifs, sucres, vitamines. Choisir une catégorie puis une molécule pour l'ajouter à la zone de dessin.

Dans les scripts, la même molécule peut être appelée par son nom ou par son **CID** PubChem : `named("D-glucose")` ou `named("5793")`.

### 5.3 Recherche en ligne (onglet « En ligne »)

L'onglet **🌐 En ligne** cherche dans PubChem, ChEMBL et ChEBI :

- **nom** : recherche par nom ou synonyme ;
- **formule** : par formule brute ;
- **similarité** : molécules proches d'un SMILES donné ;
- **sous-structure** : molécules contenant un motif donné.

Choisir un résultat pour le récupérer : la molécule est ajoutée à la zone de dessin, comme une molécule importée. Les recherches tournent en arrière-plan : l'interface reste utilisable.

**Confidentialité.** Seul le texte que vous saisissez (nom, formule ou SMILES) est envoyé à ces services publics, ainsi que le numéro CID du résultat choisi. Le nom de l'application figure dans l'en-tête de la requête.

**Attribution.** Les structures PubChem sont dans le domaine public (NCBI) ; citez PubChem lorsque vous les réutilisez. ChEMBL et ChEBI ont leurs propres conditions d'utilisation.

---

## 6. Inspecteur (droite)

Cinq onglets analysent la molécule sélectionnée.

| Onglet | Contenu |
|---|---|
| **Propriétés** | formule brute, masse molaire, charge nette, atomes lourds, donneurs et accepteurs de liaisons hydrogène, liaisons rotatables, cycles, TPSA, logP estimé, moment dipolaire, règle de Lipinski |
| **Groupes** | groupes fonctionnels détectés, avec l'atome central de chacun |
| **Interactions** | interactions non covalentes avec une autre molécule : type, énergie, probabilité de Boltzmann, explication ; probabilité de liaison et constante de dissociation |
| **Réactions** | réactions prédites avec les réactifs choisis : règle, équation, ΔG, énergie d'activation, probabilité parmi les voies concurrentes |
| **Simulation** | paramètres d'une simulation stochastique (nombres initiaux, durée) et courbes d'effectifs |

L'onglet **Réactions** s'appuie sur les **règles de réaction** écrites en SMIRKS dans `crates/structura-sim/rules/biochem.rules` (fichier texte, un bloc par règle, avec noms en trois langues, enzymes, énergies d'activation et ΔG°'). Les étapes de glycolyse codées en Rust gardent la priorité sur ces règles. Le format est décrit dans l'en-tête du fichier. Ce fichier est intégré au programme : après modification, il faut recompiler Structura pour que les règles soient prises en compte.

Les probabilités dépendent de la température et du pH de l'environnement courant (`env` dans la console).

---

## 7. Onglet Équations (bas)

L'éditeur accepte une équation en syntaxe mhchem (voir `docs/LANGUAGE.md`) et affiche le rendu en direct, avec indices et exposants.

- **Équilibrer** : calcule les plus petits coefficients entiers qui équilibrent atomes et charges.
- Le rendu peut être copié en mhchem (`\ce{...}`), en LaTeX ou en Unicode.

Exemple : saisir `C6H12O6 + O2 -> CO2 + H2O`, puis Équilibrer, donne `C6H12O6 + 6 O2 -> 6 CO2 + 6 H2O`.

---

## 8. Onglet Script (bas)

La console exécute des lignes de Structura-Pipe et affiche le résultat : texte, molécule nommée, équation ou liste de réactions. Une erreur indique le numéro de ligne.

```
glc = named("D-Glucose")
info(glc)
predict(glc, named("ATP"))
```

Pour exécuter un fichier `.sp` entier sans interface, utilisez la ligne de commande :

```sh
cargo run --release -p structura-cli -- run examples/glycolysis.sp
```

---

## 9. Onglet Réseau (bas)

L'onglet **🕸 Réseau** travaille sur des **réseaux réactionnels cinétiques**, écrits en **Antimony** (texte) ou **SBML** (XML, standard d'échange).

1. **Charger** un fichier `.ant` (Antimony) ou `.sbml` / `.xml` (SBML), ou **coller** un modèle Antimony dans la zone de texte. Le bouton **Exemple** charge la glycolyse (phase préparatoire, cinétique de Michaelis-Menten) ; le fichier correspondant est `examples/glycolysis.ant`.
2. Vérifier les **équations** du réseau, écrites en mhchem.
3. **Simuler** :
   - **ODE** : intégration déterministe des concentrations (mM) au cours du temps ;
   - **SSA** : simulation stochastique (Gillespie) ; il faut indiquer le **volume** en litres, qui fixe le nombre de molécules.
4. **Exporter** le réseau : boutons **Exporter Antimony** et **Exporter SBML**.

Les réactions prédites dans l'onglet **Réactions** peuvent être envoyées vers ce réseau : le bouton « Ouvrir ces réactions dans l'onglet Réseau » crée le réseau avec 1 mM par réactif.

---

## 10. Importer depuis Marvin JS

Structura lit trois formats produits par Marvin JS : **MRV** (XML), **MOL/SDF** et **SMILES**. Le format est détecté automatiquement.

### Méthode 1 : copier-coller

1. Dans Marvin JS (ou Ketcher, JSME, ChemDraw), dessinez la molécule.
2. Exportez-la : menu **Fichier → Exporter** ou **« Copy as »**, au format **MRV**, **MOL** ou **SMILES**.
3. Dans Structura : **Fichier > Coller depuis Marvin JS**.

### Méthode 2 : glisser-déposer

1. Exportez la molécule depuis Marvin JS vers un fichier `.mrv` (ou `.mol`, `.sdf`).
2. Faites glisser le fichier dans la fenêtre de Structura.

Les fichiers `examples/ethanol.mrv`, `examples/glucose.mol` (β-D-glucopyranose) et `examples/glycolysis.smi` (intermédiaires de la glycolyse) permettent d'essayer l'import.

Les coordonnées 2D sont recalculées si le fichier n'en contient pas.

---

## 11. Paquet macOS

Sur macOS, le script `scripts/bundle-macos.sh` compile la GUI et crée `target/release/bundle/Structura.app`, que l'on peut glisser dans le dossier Applications. La signature est ad hoc : macOS peut demander une confirmation d'ouverture la première fois.

---

## 12. Premier parcours

1. Lancer `structura` (`cargo run --release`, voir le `README.md`).
2. Dans la palette, rechercher « glucose » et faire glisser la brique sur la zone de dessin.
3. Faire glisser une deuxième brique « glucose ». Cliquer sur le port `O4` de la première, puis sur le port `C1` de la seconde : la liaison glycosidique se forme, un H₂O est libéré.
4. Ouvrir l'onglet **Propriétés** : la formule du maltose apparaît (C₁₂H₂₂O₁₁).
5. Passer en mode **3D** pour voir le disaccharide.
6. Dans l'onglet **Équations**, saisir `C12H22O11 + H2O -> 2 C6H12O6` pour vérifier l'hydrolyse.

---

## 13. Problèmes courants

| Symptôme | Cause probable |
|---|---|
| Les ports ne se connectent pas | les deux ports ne sont pas compatibles (deux nucléophiles, par exemple) |
| Une modification est refusée | elle donnerait une valence impossible ; le message indique l'atome |
| « molécule nommée introuvable » | le nom n'est ni dans la bibliothèque ni dans le catalogue ; essayez le CID ou `smiles(...)` |
| Recherche en ligne sans résultat | vérifiez la connexion ; PubChem limite les requêtes à 5 par seconde |
| Équation impossible à équilibrer | pas de solution en entiers positifs ; vérifiez les espèces |
| Import Marvin JS vide | le fichier exporté ne contient pas de structure ; réexportez en MRV |
