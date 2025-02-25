include("../NuclearRMF.jl")

Z = 82
N = 126
r_max = 20.0
divs = 400

s = system(Z, N, r_max, divs)

solve_system!(s; monitor_plot=true)
