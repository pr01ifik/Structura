# Disaccharides construits par snap (liaison O-glycosidique)
#
# La liaison glycosidique est une condensation : le port electrophile (C1
# anomerique) perd son groupe partant, le port nucleophile (O) perd un H.
# Un H2O est libere.

env temp=310.15 ph=7.4

# Maltose : alpha-D-Glc-(1->4)-D-Glc
maltose = brick("glucose") | snap("O4", brick("glucose"), "C1")

# Lactose : beta-D-Gal-(1->4)-D-Glc
lactose = brick("glucose") | snap("O4", brick("galactose"), "C1")

# Saccharose : alpha-D-Glc-(1<->2)-beta-D-Fru
sucrose = brick("glucose") | snap("C1", brick("fructose"), "O2")

info(maltose)
info(lactose)
info(sucrose)
groups(sucrose)               # aucun groupe aldehyde ou cetone libre attendu

# Hydrolyse du maltose : une molecule d'eau, deux glucoses
\ce{C12H22O11 + H2O -> 2 C6H12O6}
