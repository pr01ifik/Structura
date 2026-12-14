# Interactions non covalentes entre molecules, et effet du pH
#
# Les rapports sont des probabilites de Boltzmann calculees a la temperature
# et au pH de l'environnement courant (`env`).

env temp=310.15 ph=7.4

# 1. Glucose dans l'eau : liaisons hydrogene entre sucre et solvant
glc   = named("D-Glucose")
water = named("Water")
interact(glc, water)

# 2. Pont salin acetate / ammonium
acetate  = smiles("CC(=O)[O-]") as "acetate"
ammonium = smiles("[NH4+]") as "ammonium"

# a pH 7,4 : l'acetate est deprotone, le pont salin est favorable
interact(acetate, ammonium)

# a pH 4 (sous le pKa de l'acide acetique, 4,76) : l'acetate est proteine
# en acide acetique neutre, le pont salin devient beaucoup moins probable
env ph=4.0
interact(acetate, ammonium)
