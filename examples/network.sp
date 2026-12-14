# Reaction networks : Antimony / SBML, ODE and SSA simulation
#
# Lancer : cargo run --release -p structura-cli -- run examples/network.sp
# (le chemin de load() est relatif au dossier courant : lancer depuis la racine du depot)

# 1. Charger un modele Antimony (glycolyse, phase preparatoire)
net = load("examples/glycolysis.ant")

# 2. Equations mhchem de chaque reaction
equations(net)

# 3. Simulation deterministe (ODE) puis stochastique (SSA, volume en litres)
simulate_network(net, t=60, samples=60, method="ode")
simulate_network(net, t=10, samples=50, method="ssa", volume=1e-15)

# 4. Export vers SBML (et Antimony)
export_network(net, "sbml")

# 5. Un petit reseau ecrit en ligne
mini = antimony("""
model mini()
  compartment c = 1;
  species A in c, B in c;
  A = 10; B = 0;
  k = 0.5;
  R1: A -> B; k*A;
end
""")
simulate_network(mini, t=10, samples=20)

# 6. Reseau issu de la prediction de reactions
env temp=310.15 enzymes=[hexokinase]
glc = named("D-Glucose")
atp = named("ATP")
pred = network(predict(glc, atp), glc=5, atp=2)
equations(pred)
simulate_network(pred, t=5, samples=20)
