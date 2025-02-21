using PolyLog, Plots
include("nucleons.jl")
include("mesons.jl")

"Total binding energy of the system"
total_E(s::system, Es_p, occs_p, Es_n, occs_n) = sum(occs_p .* (M_p .- Es_p)) + sum(occs_n .* (M_n .- Es_n)) - meson_E(s)

"Normalized Woods-Saxon form used for constructing an initial solution"
Woods_Saxon(r::Float64; R::Float64=7.0, a::Float64=0.5) = -1 / (8π * a^3 * reli3(-exp(R / a)) * (1 + exp((r - R) / a)))

"Run the full program by self-consistent solution of nucleon and meson densities"
function solve_system(s::system; reinitialize_densities=true, monitor_print=true, monitor_plot=false)
    if reinitialize_densities
        dens_guess = Woods_Saxon.(rs(s))
        @. s.ρ_sp = s.Z * dens_guess
        @. s.ρ_vp = s.Z * dens_guess
        @. s.ρ_sn = s.N * dens_guess
        @. s.ρ_vn = s.N * dens_guess
    end

    if monitor_plot
        p = plot(legends=false, size=(1024, 768), layout=(2, 4), title=["ρₛₚ" "ρᵥₚ" "ρₛₙ" "ρᵥₙ" "Φ₀" "W₀" "B₀" "A₀"])
    end

    previous_E_per_A = NaN

    while true
        # mesons
        @time "Meson fields" solveMesonFields!(s, isnan(previous_E_per_A) ? 50 : 15)

        # protons
        @time "Proton spectrum" (κs_p, Es_p) = findAllOrbitals(true, s)
        occs_p = fillNucleons(s.Z, κs_p, Es_p)
        @time "Proton densities" (s.ρ_sp, s.ρ_vp) = calculateNucleonDensity(κs_p, Es_p, occs_p, true, s)

        # neutrons
        @time "Neutron spectrum" (κs_n, Es_n) = findAllOrbitals(false, s)
        occs_n = fillNucleons(s.N, κs_n, Es_n)
        @time "Neutron densities" (s.ρ_sn, s.ρ_vn) = calculateNucleonDensity(κs_n, Es_n, occs_n, false, s)

        if monitor_plot
            for s in p.series_list
                s.plotattributes[:linecolor] = :gray
            end
            plot!(p, rs(s), hcat(s.ρ_sp, s.ρ_vp, s.ρ_sn, s.ρ_vn, s.Φ0, s.W0, s.B0, s.A0), linecolor=:red)
            display(p)
        end

        E_per_A = total_E(s, Es_p, occs_p, Es_n, occs_n) / A(s)
        monitor_print && println("Total binding E per nucleon = $E_per_A")

        # check convergence
        abs(previous_E_per_A - E_per_A) < 0.0001 && break
        previous_E_per_A = E_per_A
    end
end
