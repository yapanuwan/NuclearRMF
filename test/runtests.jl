# Test suite for NuclearRMF.
#
# TODO: Incorporate other testing scripts in the folder
#
# Run from the repository root:
#     julia --project=. test/runtests.jl
# To also run the full self-consistent ²⁰⁸Pb calculation (a few minutes):
#     NUCLEARRMF_FULL_TESTS=true julia --project=. test/runtests.jl
#
# Benchmarks compare against output of the Fortran code Hartree.f for the
# FSUGarnet parametrization (the CSV/TXT files in this folder).

using Test, DelimitedFiles

include(joinpath(@__DIR__, "..", "NuclearRMF.jl"))

const FULL_TESTS = lowercase(get(ENV, "NUCLEARRMF_FULL_TESTS", "false")) in ("1", "true", "yes")
const FSUGARNET = parameters(read(joinpath(@__DIR__, "Pb208ParamsFSUGarnet.txt"), String))

testdata(name) = joinpath(@__DIR__, name)

"System on the Hartree.f mesh with meson fields Φ0, W0, B0, A0 from a field file (columns r S V R A)."
function system_with_benchmark_fields(file, Z, N)
    d = readdlm(testdata(file))
    s = system(Z, N, parameters(), maximum(d[:, 1]), size(d, 1) - 1)
    s.Φ0, s.W0, s.B0, s.A0 = d[:, 2], d[:, 3], d[:, 4], d[:, 5]
    return s
end

"Benchmark levels of one species: Dict((κ, radial nodes) => binding energy in MeV)."
function benchmark_levels(file, p::Bool)
    d, _ = readdlm(testdata(file), ','; header=true)
    rows = d[d[:, 1] .== Int(p), :]
    return Dict((Int(r[2]), Int(r[4])) => Float64(r[6]) for r in eachrow(rows))
end

"Computed levels: Dict((κ, radial nodes) => (binding energy, occupancy)).
Within each κ the most bound level has 0 nodes, the next one 1, and so on."
function computed_levels(κs, Es, occ, p::Bool)
    M = p ? M_p : M_n
    levels = Dict{Tuple{Int,Int},Tuple{Float64,Int}}()
    for κ in unique(κs)
        idx = findall(==(κ), κs)
        for (n, i) in enumerate(idx[sortperm(Es[idx])])
            levels[(κ, n - 1)] = (M - Es[i], occ[i])
        end
    end
    return levels
end

"Number of particles carried by a vector density on the mesh of s."
particle_number(ρ_v, s) = simpsons_integrate(4π .* rs(s) .^ 2 .* ρ_v, Δr(s))

"Largest pointwise deviation relative to the peak of the reference curve."
rel_dev(x, ref) = maximum(abs.(x .- ref)) / maximum(abs.(ref))

"Check computed spectra of both species against a Hartree.f spectrum file."
function test_spectrum(s, spectrum_file)
    for p in (true, false)
        @testset "$(p ? "protons" : "neutrons")" begin
            κs, Es = findAllOrbitals(p, s)
            spec = fillNucleons(Z_or_N(s, p), κs, Es)
            levels = computed_levels(κs, Es, spec.occ, p)
            bench = benchmark_levels(spectrum_file, p)
            for ((κ, n), Ebind) in bench
                @test haskey(levels, (κ, n))
                @test get(levels, (κ, n), (NaN, 0))[1] ≈ Ebind atol = 0.005  # MeV
            end
            # the occupied orbitals are exactly the (fully filled) benchmark orbitals
            occupied = Set(k for (k, (_, o)) in levels if o > 0)
            @test occupied == Set(keys(bench))
            @test all(levels[k][2] == 2j_κ(k[1]) + 1 for k in occupied)
            @test sum(spec.occ) == Z_or_N(s, p)
        end
    end
end

@testset "NuclearRMF" begin

    @testset "Numerical tools" begin
        @test simpsons_integrate(sin.(range(0, π, length=101)), π / 100) ≈ 2 atol = 1e-7
        @test simpsons_integrate(range(0, 1, length=11) .^ 3, 0.1) ≈ 0.25 atol = 1e-12  # exact for cubics
        @test simpsons_integrate(ones(5), 0.5; coefficient=2.0) ≈ 4.0
        @test_throws AssertionError simpsons_integrate(ones(4), 0.1)                 # odd number of panels

        @test adaptive_simps(exp, 0.0, 1.0) ≈ ℯ - 1 rtol = 1e-6
        @test adaptive_simps(x -> x^2, 0.0, 3.0) ≈ 9.0 rtol = 1e-6
        @test adaptive_simps(exp, 1.0, 1.0) == 0.0

        @test bisection(x -> x^2 - 2, 0.0, 2.0) ≈ √2 atol = 1e-7
        @test_throws ErrorException bisection(x -> x^2 + 1, -1.0, 1.0)
        @test find_all_zeros(sin, 0.5, 10.0) ≈ [π, 2π, 3π] atol = 1e-7
        @test isempty(find_all_zeros(x -> x^2 + 1, -2.0, 2.0))
    end

    @testset "Quantum numbers and level filling" begin
        # κ = -1, +1, -2, +2  ->  s1/2, p1/2, p3/2, d3/2
        @test j_κ.([-1, 1, -2, 2]) == [1/2, 1/2, 3/2, 3/2]
        @test l_κ.([-1, 1, -2, 2]) == [0, 1, 1, 2]

        # ¹⁶O-like filling: s1/2 (2), p3/2 (4), p1/2 (2)
        @test fillNucleons(8, [-1, -2, 1], [900.0, 920.0, 925.0]).occ == [2, 4, 2]
        # a partly filled shell takes the remainder
        @test fillNucleons(5, [-1, -2, 1], [900.0, 920.0, 925.0]).occ == [2, 3, 0]
        # filling follows energy order, not input order
        @test fillNucleons(2, [-2, -1], [920.0, 900.0]).occ == [0, 2]
        @test_throws AssertionError fillNucleons(10, [-1], [900.0])
    end

    @testset "Parameters and mesh" begin
        @test FSUGARNET.m_ω == 782.5
        @test FSUGARNET.Λv ≈ 0.043376933644
        @test_throws AssertionError parameters("1, 2, 3")

        s = system(82, 126, FSUGARNET, 20.0, 400)
        @test A(s) == 208
        @test Z_or_N(s, true) == 82 && Z_or_N(s, false) == 126
        @test length(rs(s)) == 401 && first(rs(s)) == 0.0 && last(rs(s)) == 20.0
        @test Δr(s) ≈ 0.05
        @test all(length(f) == 401 for f in (s.Φ0, s.W0, s.B0, s.A0, s.ρ_sp, s.ρ_vp, s.ρ_sn, s.ρ_vn))
    end

    @testset "Woods-Saxon initial density is normalized" begin
        s = system(20.0, 400)
        @test particle_number(Woods_Saxon.(rs(s)), s) ≈ 1 rtol = 1e-6
        @test particle_number(Woods_Saxon.(rs(s); R=5.0, a=0.6), s) ≈ 1 rtol = 1e-6
    end

    @testset "Green's-function field solver" begin
        s = system(20.0, 400)
        b = 1.5
        src = exp.(-(rs(s) ./ b) .^ 2)   # Gaussian source

        # Poisson (massless): φ(r) = -ħc b³√π erf(r/b) / (4r), so φ(0) = -ħc b²/2
        # and φ(r ≫ b) = -ħc b³√π / (4r)
        φ = solveKG(0.0, src, s)
        @test φ[1] ≈ -ħc * b^2 / 2 rtol = 1e-4
        far = rs(s) .>= 6b
        @test φ[far] ≈ (-ħc * b^3 * √π / 4) ./ rs(s)[far] rtol = 1e-4

        # A nearly massless Klein-Gordon field reduces to the Poisson solution, including at r = 0
        @test solveKG(1e-3, src, s) ≈ φ rtol = 1e-4

        # A very heavy meson responds locally: φ ≈ -ħc src / (m/ħc)²
        m = 5000.0
        heavy = solveKG(m, src, s)
        inner = rs(s) .<= 2b
        @test heavy[inner] ≈ -ħc .* src[inner] ./ (m / ħc)^2 rtol = 1e-2
        @test heavy[1] ≈ heavy[2] rtol = 1e-2          # finite and continuous at r = 0
    end

    @testset "Benchmark: ¹⁶O spectrum from Hartree.f fields" begin
        test_spectrum(system_with_benchmark_fields("LinearFldsFSUGarnet.csv", 8, 8), "LinearSpectrum.csv")
    end

    @testset "Benchmark: ²⁰⁸Pb from Hartree.f fields" begin
        s = system_with_benchmark_fields("Pb208FldsFSUGarnet.csv", 82, 126)
        @testset "spectrum" begin
            test_spectrum(s, "Pb208Spectrum.csv")
        end

        dens = readdlm(testdata("Pb208DensFSUGarnet.csv"))  # r, ρs(n), ρv(n), ρt(n), ρs(p), ρv(p), ρt(p)
        @testset "densities" begin
            for p in (true, false)
                solveNucleonDensity!(p, s)
                ρ_s, ρ_v = p ? (s.ρ_sp, s.ρ_vp) : (s.ρ_sn, s.ρ_vn)
                bench_s, bench_v = p ? (dens[:, 5], dens[:, 6]) : (dens[:, 2], dens[:, 3])
                @test particle_number(ρ_v, s) ≈ Z_or_N(s, p) rtol = 1e-6
                @test rel_dev(ρ_v, bench_v) < 1e-3
                @test rel_dev(ρ_s, bench_s) < 1e-3
            end
        end
    end

    @testset "Benchmark: ²⁰⁸Pb meson fields from Hartree.f densities" begin
        dens = readdlm(testdata("Pb208DensFSUGarnet.csv"))
        flds = readdlm(testdata("Pb208FldsFSUGarnet.csv"))
        s = system(82, 126, FSUGARNET, maximum(dens[:, 1]), size(dens, 1) - 1)
        s.ρ_sn, s.ρ_vn, s.ρ_sp, s.ρ_vp = dens[:, 2], dens[:, 3], dens[:, 5], dens[:, 6]
        Φ0, W0, B0, A0 = solveMesonFields!(s, 200)  # many iterations without a starting solution
        @test rel_dev(Φ0, flds[:, 2]) < 1e-4
        @test rel_dev(W0, flds[:, 3]) < 1e-4
        @test rel_dev(B0, flds[:, 4]) < 1e-4
        # Hartree.f writes A(0) ≈ 0 for the Coulomb field (an artifact on its side;
        # the potential is ≈ 25.7 MeV there), so r = 0 is left out of this comparison
        @test rel_dev(A0[2:end], flds[2:end, 5]) < 1e-4
    end

    if FULL_TESTS
        @testset "Full self-consistent ²⁰⁸Pb (FSUGarnet)" begin
            flds = readdlm(testdata("Pb208FldsFSUGarnet.csv"))
            dens = readdlm(testdata("Pb208DensFSUGarnet.csv"))
            s = system(82, 126, FSUGARNET, 20.0, 400)
            solve_system!(s; print_E=false)
            @test rel_dev(s.Φ0, flds[:, 2]) < 1e-3
            @test rel_dev(s.W0, flds[:, 3]) < 1e-3
            @test rel_dev(s.B0, flds[:, 4]) < 5e-3   # B0 is small, so its relative error is larger
            @test rel_dev(s.ρ_vp, dens[:, 6]) < 1e-3
            @test rel_dev(s.ρ_vn, dens[:, 3]) < 1e-3
            @test particle_number(s.ρ_vp, s) ≈ 82 rtol = 1e-6
            @test particle_number(s.ρ_vn, s) ≈ 126 rtol = 1e-6
            @test 7.8 < total_E(s) / A(s) < 7.95   # ²⁰⁸Pb binding energy per nucleon, ≈ 7.87 MeV
            @test 0.12 < R_skin(s) < 0.2           # FSUGarnet neutron skin, ≈ 0.16 fm
        end
    else
        @info "Skipping the full self-consistent ²⁰⁸Pb test; set NUCLEARRMF_FULL_TESTS=true to run it."
    end
end
