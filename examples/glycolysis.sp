# Glycolyse - phase preparatoire (etapes 1 a 4)
#
# Reproduit la phase preparatoire de la glycolyse :
#   1a. glucose + ATP -> glucose-6-phosphate + ADP            (hexokinase)
#   1b. fructose + ATP -> fructose-6-phosphate + ADP          (hexokinase)
#   1c. glucose-1-phosphate -> glucose-6-phosphate            (phosphoglucomutase)
#   2.  G6P <=> F6P                                           (phosphoglucose isomerase)
#   3.  F6P + ATP -> fructose-1,6-bisphosphate + ADP          (phosphofructokinase)
#   4.  F1,6BP <=> DHAP + G3P                                 (aldolase)
#
# Lancer : cargo run --release -p structura-cli -- run examples/glycolysis.sp

# Conditions physiologiques : 37 C, pH 7,4, Mg2+ present pour les kinases
env temp=310.15 ph=7.4 enzymes=[hexokinase, phosphoglucomutase, phosphoglucoisomerase, phosphofructokinase, aldolase]

# Reactifs et cofacteurs, depuis la bibliotheque de molecules nommees
glc = named("D-Glucose")
fru = named("D-Fructose")
atp = named("ATP")

# Intermediaires, definis par SMILES (stereochimie indicative pour les sucres)
g1p  = smiles("OCC1OC(OP(=O)(O)O)C(O)C(O)C1O") as "G1P"
g6p  = smiles("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)OP(=O)(O)O") as "G6P"
f6p  = smiles("OCC1(O)OC(COP(=O)(O)O)C(O)C1O") as "F6P"
f16b = smiles("OP(=O)(O)OCC1(O)OC(COP(=O)(O)O)C(O)C1O") as "F16BP"
dhap = smiles("OCC(=O)COP(=O)(O)O") as "DHAP"
g3p  = smiles("O=CC(O)COP(=O)(O)O") as "G3P"

# --- Etape 1a : glucose + ATP -> G6P + ADP (hexokinase)
\ce{Glc + ATP ->[hexokinase][Mg^2+] G6P + ADP}
p1a = react(glc, atp)          # produit principal de la voie la plus probable
predict(glc, atp)              # classement des voies concurrentes
info(g6p)                      # descripteurs de G6P

# --- Etape 1b : fructose + ATP -> F6P + ADP (hexokinase)
\ce{Fru + ATP ->[hexokinase][Mg^2+] F6P + ADP}
p1b = react(fru, atp)

# --- Etape 1c : glucose-1-phosphate -> G6P (phosphoglucomutase)
\ce{G1P ->[phosphoglucomutase] G6P}

# --- Etape 2 : G6P <=> F6P (phosphoglucose isomerase, equilibre)
\ce{G6P <=>[phosphoglucoisomerase] F6P}
groups(f6p)                    # groupes fonctionnels de F6P

# --- Etape 3 : F6P + ATP -> F1,6BP + ADP (phosphofructokinase, irreversible)
\ce{F6P + ATP ->[phosphofructokinase][Mg^2+] F16BP + ADP}

# --- Etape 4 : F1,6BP <=> DHAP + G3P (aldolase)
\ce{F16BP <=>[aldolase] DHAP + G3P}
info(f16b)

# Simulation stochastique (Gillespie) : 1000 glucose et 1000 ATP pendant 10 s
simulate(glc=1000, atp=1000, t=10)
