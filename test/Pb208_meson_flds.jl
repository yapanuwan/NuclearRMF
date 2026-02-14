using DelimitedFiles, Plots
include("../mesons.jl")

# test data generated from Hartree.f
# format: x S(x) V(x) R(x) A(x)
bench_data = readdlm("test/Pb208FldsFSUGarnet.csv")
xs_bench = bench_data[:, 1]
Φ0_bench = bench_data[:, 2]
W0_bench = bench_data[:, 3]
B0_bench = bench_data[:, 4]
A0_bench = bench_data[:, 5]

plot(xs_bench, hcat(Φ0_bench, W0_bench, B0_bench, A0_bench), layout=4, label=["Φ0 benchmark" "W0 benchmark" "B0 benchmark" "A0 benchmark"])

# test data generated from Hartree.f
# format: x  Rhos(n)  Rhov(n)  Rhot(n)  Rhos(p)  Rhov(p)  Rhot(p)
test_data = readdlm("test/Pb208DensFSUGarnet.csv")
xs = test_data[:, 1]

N_p = 82
N_n = 126
param = parameters(read("test/Pb208ParamsFSUGarnet.txt", String))
r_max = maximum(xs)
divs = length(xs) - 1
s = system(N_p, N_n, param, r_max, divs)

s.ρ_sn = test_data[:, 2]
s.ρ_vn = test_data[:, 3]
s.ρ_sp = test_data[:, 5]
s.ρ_vp = test_data[:, 6]

(Φ0, W0, B0, A0) = solveMesonFields!(s, 200) # many iterations needed without an initial solution

plot!(xs, hcat(Φ0, W0, B0, A0), layout=4, label=["Φ0" "W0" "B0" "A0"])
xlabel!("r (fm)")