# Equations mhchem : equilibrage automatique
#
# Chaque ligne \ce{...} est analysee, equilibree et affichee.
# balance("...") renvoie l'equation equilibree sous forme de texte.

# Combustion du glucose (non equilibree a l'entree)
\ce{C6H12O6 + O2 -> CO2 + H2O}
balance("C6H12O6 + O2 -> CO2 + H2O")

# Photosynthese, deja equilibree
\ce{6 CO2 + 6 H2O -> C6H12O6 + 6 O2}

# Combustion de l'ethanol
\ce{C2H5OH + O2 -> CO2 + H2O}

# Acide-base : acide acetique et ammoniac
\ce{CH3COOH + NH3 -> CH3COO^- + NH4^+}

# Precipitation du chlorure d'argent
\ce{Ag^+ + Cl^- -> AgCl(s)}

# Oxydo-reduction en milieu acide : MnO4^- oxyde Fe^2+
\ce{MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O}
balance("MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O")

# Oxydo-reduction : cuivre metallique et acide nitrique dilue
\ce{Cu + NO3^- + H+ -> Cu^2+ + NO + H2O}

# Hydrolyse de l'ATP (molecules nommees, necessite la bibliotheque)
\ce{ATP + H2O <=> ADP + HPO4^2- + H+}
