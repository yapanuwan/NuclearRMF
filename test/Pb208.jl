include("../NuclearRMF.jl")

s = system(82, 126, 20.0, 400)

solve_system(s; monitor_plot=true)
