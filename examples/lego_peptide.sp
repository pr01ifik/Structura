# Tripeptide Gly-Ala-Ser assemble par briques Lego
#
# Chaque acide amine est une brique avec deux ports : N-term (nucleophile,
# amine) et C-term (electrophile, carboxyle). Snapper C-term sur N-term forme
# une liaison peptidique et libere une molecule d'eau.

env temp=310.15 ph=7.4

gly = brick("glycine")
ala = brick("alanine")
ser = brick("serine")

# Gly-Ala : le C-term de la glycine se fixe sur le N-term de l'alanine
gly_ala = gly | snap("C-term", ala, "N-term")

# Gly-Ala-Ser : on continue sur le C-term libre de l'alanine
tri = gly_ala | snap("C-term", ser, "N-term")

info(tri)                     # formule, masse molaire, descripteurs
export(tri, "mol")            # molfile du tripeptide

# Bilan : 3 acides amines - 2 H2O
\ce{Gly + Ala + Ser -> GlyAlaSer + 2 H2O}
