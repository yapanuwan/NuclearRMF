include("../NuclearRMF.jl")

Z = 82
N = 126

# Parameter values calibrated by FSUGarnet for Pb-208
param = parameters("496.939473213388, 782.5, 763.0, 0.000001000, 110.349189097820, 187.694676506801, 192.927428365698, 0.091701236, 3.260178893447, -0.003551486718, 0.023499504053, 0.043376933644")

r_max = 20.0
divs = 400

s = system(Z, N, param, r_max, divs)

solve_system!(s; live_plots=false)
