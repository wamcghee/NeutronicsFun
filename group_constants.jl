#=
Collapse ACE tables into the group constants of a diffusion solver.

Conventions
    Energies are in eV, cross sections in barns.
    E_grid holds the group boundaries in DESCENDING order. Group g lies between
    E_grid[g] (top) and E_grid[g+1] (bottom), so group 1 is the highest energy
    and S[i, j] with j > i is a transfer to a lower energy. Every array over
    groups is in that order. The energies inside an ACE table are ascending.
    Averages use a 1/E flux with no self-shielding. If a temperature is given,
    the last group is thermal and uses a Maxwellian flux instead.

Block names in the comments (NU, LAND, AND, LDLW, DLW) are from the ACE format
specification, https://github.com/NuclearData/ACEFormat
=#

module group_constants

using ..ACEReader

export group_average, nu_bar, micro_group_xs

# Fission is not scattering: its neutrons are counted in NF
const FISSION_MTS = (18, 19, 20, 21, 38)

const BOLTZMANN_EV_PER_K = 8.617333262e-5    # CODATA 2018


function group_average(E, sigma, groups, T_thermal = nothing)
    #=
    Average of sigma in each group, weighted with the flux.

    :param E: ascending energies in eV. Must include every group boundary
    :param sigma: value at each energy
    :param groups: descending group boundaries in eV
    :param T_thermal: neutron temperature in K of the last group, or nothing
    to use a 1/E flux there too
    :return: Vector of averages, highest energy group first
    =#
    # Flux per unit log(E), which is E * flux. Only its shape matters.
    slowing_down(e) = 1.0                                               # 1/E
    maxwellian(e) = e^2 * exp(-e / (BOLTZMANN_EV_PER_K * T_thermal))    # E*exp(-E/kT)

    averages = zeros(length(groups) - 1)
    for g in eachindex(averages)
        flux = g == length(averages) && !isnothing(T_thermal) ? maxwellian : slowing_down
        first = searchsortedfirst(E, groups[g+1])
        last = searchsortedfirst(E, groups[g])
        total_flux = 0.0
        for k = first:last-1
            du = log(E[k+1] / E[k])
            averages[g] += (sigma[k] * flux(E[k]) + sigma[k+1] * flux(E[k+1])) / 2 * du
            total_flux += (flux(E[k]) + flux(E[k+1])) / 2 * du
        end
        averages[g] /= total_flux
    end
    return averages
end


function integration_grid(table::ACETable, E_grid, points_per_group)
    #=
    The table's own energies, the group boundaries, and evenly spaced points in
    log(E). The extra points resolve scattering just above a group boundary.
    Returned in ascending order, like the table's energies.
    =#
    inside = filter(E -> E_grid[end] < E < E_grid[1], table.energy)
    extra = [exp.(range(log(E_grid[g+1]), log(E_grid[g]), length=points_per_group+1))[2:end-1]
             for g = 1:length(E_grid)-1]
    return sort!(unique!(vcat(inside, E_grid, extra...)))
end


function linear_interp(x, y, x0)
    # Linear interpolation, constant beyond the ends
    x0 <= x[1] && return y[1]
    x0 >= x[end] && return y[end]
    k = searchsortedlast(x, x0)
    return y[k] + (y[k+1] - y[k]) * (x0 - x[k]) / (x[k+1] - x[k])
end


#=
Neutrons per fission
=#

function nu_bar(table::ACETable, E)
    #=
    Average number of neutrons per fission, prompt plus delayed (NU block).

    :param table: ACETable of a fissionable nuclide
    :param E: Vector of energies in eV
    :return: Vector of nu-bar at each energy
    =#
    xss = table.xss
    start = table.jxs[2]
    start > 0 || error("$(table.zaid) has no nu-bar data")
    # A negative first value is minus the length of the prompt data, which
    # comes first. The total follows it.
    if xss[start] < 0
        start += Int(-xss[start]) + 1
    end

    if xss[start] == 1      # polynomial in energy (MeV)
        n = Int(xss[start+1])
        return [evalpoly(e / 1e6, xss[start+2 : start+1+n]) for e in E]
    end
    # Otherwise tabulated: 2, NR, (NR interpolation pairs), NE, energies, values
    xss[start+1] == 0 || error("$(table.zaid): only linear nu-bar tables are supported")
    n = Int(xss[start+2])
    energies = xss[start+3 : start+2+n] .* 1e6
    values = xss[start+3+n : start+2+2n]
    return [linear_interp(energies, values, e) for e in E]
end


#=
Distributions of scattered neutrons

A Distribution holds, for a list of incident energies, the tabulated probability
density of x. x is the scattering cosine in the center of mass frame for elastic
and discrete level scattering, and the outgoing energy (eV) for everything else.
=#

struct Tabulated
    x::Vector{Float64}
    pdf::Vector{Float64}
    cdf::Vector{Float64}
    linear::Bool            # pdf is linear between points, otherwise a histogram
end

struct Distribution
    E::Vector{Float64}
    tables::Vector{Tabulated}
end

const ISOTROPIC = Tabulated([-1.0, 1.0], [0.5, 0.5], [0.0, 1.0], true)

function read_tabulated(xss, start, x_scale)
    # Layout: interpolation flag, N, x(N), pdf(N), cdf(N)
    flag = Int(xss[start])
    flag in (1, 2) || error("unsupported interpolation flag $flag in a distribution")
    n = Int(xss[start+1])
    column(i) = xss[start+2+i*n : start+1+(i+1)*n]
    return Tabulated(column(0) .* x_scale, column(1) ./ x_scale, column(2), flag == 2)
end

function cumulative(t::Tabulated, x)
    # Probability of a value below x
    x <= t.x[1] && return 0.0
    x >= t.x[end] && return 1.0
    k = searchsortedlast(t.x, x)
    dx = x - t.x[k]
    slope = t.linear ? (t.pdf[k+1] - t.pdf[k]) / (t.x[k+1] - t.x[k]) : 0.0
    return t.cdf[k] + t.pdf[k] * dx + slope * dx^2 / 2
end

function interp_incident(f, d::Distribution, E)
    # Evaluate f(table) at incident energy E, linearly between the tables
    E <= d.E[1] && return f(d.tables[1])
    E >= d.E[end] && return f(d.tables[end])
    k = searchsortedlast(d.E, E)
    w = (E - d.E[k]) / (d.E[k+1] - d.E[k])
    return (1 - w) * f(d.tables[k]) + w * f(d.tables[k+1])
end

function angular_distribution(table::ACETable, position)
    #=
    Read the scattering cosine distribution (LAND and AND blocks).

    :param position: 1 for elastic, i+1 for the i-th reaction in the MTR list
    =#
    xss = table.xss
    LAND, AND = table.jxs[8], table.jxs[9]
    offset = Int(xss[LAND+position-1])
    offset == 0 && return Distribution([0.0], [ISOTROPIC])
    offset > 0 || error("$(table.zaid): no separate angular distribution")
    start = AND + offset - 1
    n = Int(xss[start])
    energies = xss[start+1 : start+n] .* 1e6
    locators = Int.(xss[start+n+1 : start+2n])
    any(>(0), locators) &&
        error("$(table.zaid): 32-bin angular distributions are not supported")
    tables = [L == 0 ? ISOTROPIC : read_tabulated(xss, AND - L - 1, 1.0) for L in locators]
    return Distribution(energies, tables)
end

function energy_distribution(table::ACETable, position)
    #=
    Read the outgoing energy distribution (LDLW and DLW blocks).

    Laws 4, 44 and 61 are tables that start the same way. 44 and 61 add angular
    data, which is not needed here. Law 9 is an evaporation spectrum. Outgoing
    energies in the center of mass frame are used as they are; the shift to the
    lab frame is of order E/A^2.

    :param position: i for the i-th reaction in the MTR list
    :return: function (E, E_out) -> probability of leaving with less than E_out
    =#
    xss = table.xss
    LDLW, DLW = table.jxs[10], table.jxs[11]
    start = DLW + Int(xss[LDLW+position-1]) - 1
    next_law, law = Int(xss[start]), Int(xss[start+1])
    (next_law == 0 && law in (4, 9, 44, 61)) ||
        error("$(table.zaid): energy law $law (next law at $next_law) is not supported")

    # Incident energies, after the NR interpolation pairs
    start = DLW + Int(xss[start+2]) - 1
    start += 1 + 2 * Int(xss[start])
    n = Int(xss[start])
    energies = xss[start+1 : start+n] .* 1e6
    values = xss[start+n+1 : start+2n]

    if law == 9
        temperatures = values .* 1e6
        U = xss[start+2n+1] * 1e6       # the most a neutron can keep is E - U
        # Integral of x*exp(-x), where x is E_out / temperature
        integral(x) = 1 - (1 + x) * exp(-x)
        return (E, E_out) -> begin
            E_out >= E - U && return 1.0
            T = linear_interp(energies, temperatures, E)
            return integral(E_out / T) / integral((E - U) / T)
        end
    end

    d = Distribution(energies, [read_tabulated(xss, DLW + Int(L) - 1, 1e6) for L in values])
    return (E, E_out) -> interp_incident(t -> cumulative(t, E_out), d, E)
end


#=
Scattering
=#

function two_body_cosine(E, E_out, A, Q)
    #=
    Center of mass cosine that gives a lab energy of E_out after elastic (Q = 0)
    or discrete level (Q < 0) scattering from a nucleus at rest.
    :param A: mass of the nucleus in neutron masses
    =#
    r = A * sqrt(max(0.0, 1 + (A + 1) / A * Q / E))     # CM speed ratio out/in
    # The tiny number only matters exactly at the threshold, where r = 0
    return (E_out / E * (A + 1)^2 - 1 - r^2) / (2r + 1e-12)
end

function mean_lab_cosine(t::Tabulated, A)
    # Average lab cosine for elastic scattering, from the CM distribution
    lab(mu) = (1 + A * mu) / sqrt(1 + A^2 + 2A * mu)
    n = 200
    mus = range(-1, 1, length=n+1)
    c = cumulative.(Ref(t), mus)
    return sum((c[k+1] - c[k]) * lab((mus[k] + mus[k+1]) / 2) for k = 1:n)
end

function add_scattering!(scatter, E, sigma, probability_below, E_grid)
    #=
    Add one reaction to scatter[k, h], the cross section at E[k] for scattering
    into group h. Neutrons that end below the last boundary of E_grid are kept in
    the last group.

    :param probability_below: function (E, E_out) -> probability of leaving with
    less energy than E_out
    =#
    for k in eachindex(E)
        sigma[k] > 0 || continue
        below = 0.0
        for h = size(scatter, 2):-1:1       # from the lowest energy up
            # Group 1 takes what is left
            up_to = h == 1 || E_grid[h] >= E[k] ? 1.0 :
                    probability_below(E[k], E_grid[h])
            scatter[k, h] += sigma[k] * (up_to - below)
            below = up_to
            below == 1.0 && break
        end
    end
end

function scattering_by_energy(table::ACETable, E, E_grid)
    #=
    Cross section at each E for scattering into each group of E_grid: elastic,
    discrete levels, continuum inelastic, and others that emit neutrons.
    (n,2n) and similar count as one neutron out, so that absorption plus
    scattering equals the total cross section.
    =#
    scatter = zeros(length(E), length(E_grid) - 1)
    A = table.AWR

    two_body(d, Q) = (E_in, E_out) -> begin
        mu = two_body_cosine(E_in, E_out, A, Q)
        mu <= -1 ? 0.0 : mu >= 1 ? 1.0 : interp_incident(t -> cumulative(t, mu), d, E_in)
    end

    elastic = table.reactions[2]
    add_scattering!(scatter, E, interpolate_xs(elastic, E),
                    two_body(angular_distribution(table, 1), 0.0), E_grid)

    # The first NXS(5) reactions in the MTR list are the ones that emit neutrons
    for i = 1:table.nxs[5]
        MT = Int(table.xss[table.jxs[3]+i-1])
        MT in FISSION_MTS && continue
        reaction = table.reactions[MT]
        sigma = interpolate_xs(reaction, E)
        any(>(0), sigma) || continue        # threshold is above the group structure
        if 51 <= MT <= 90
            below = two_body(angular_distribution(table, i + 1), reaction.Q)
        else
            below = energy_distribution(table, i)
        end
        add_scattering!(scatter, E, sigma, below, E_grid)
    end
    return scatter
end


function micro_group_xs(table::ACETable, E_grid; T_thermal = nothing,
                        points_per_group = 2000)
    #=
    Microscopic group cross sections of one nuclide, in barns.

    :param table: ACETable of the nuclide
    :param E_grid: descending group boundaries in eV
    :param T_thermal: neutron temperature in K if the last group is thermal
    :return: named tuple, group 1 being the highest energy
        TR[i]    transport: total - (mean elastic scattering cosine) * elastic
        A[i]     absorption: fission plus every reaction that emits no neutron
        NF[i]    neutrons per fission times fission
        S[i, j]  scattering from group i into group j
    =#
    G = length(E_grid) - 1
    issorted(E_grid, rev = true) || throw(ArgumentError("E_grid must be descending"))
    table.energy[1] <= E_grid[end] && E_grid[1] <= table.energy[end] ||
        throw(ArgumentError("E_grid goes beyond the data of $(table.zaid)"))
    E = integration_grid(table, E_grid, points_per_group)
    sigma(MT) = interpolate_xs(table.reactions[MT], E)
    average(values) = group_average(E, values, E_grid, T_thermal)

    angles = angular_distribution(table, 1)
    mean_cosines = [mean_lab_cosine(t, table.AWR) for t in angles.tables]
    mu_bar = [linear_interp(angles.E, mean_cosines, e) for e in E]
    transport = sigma(1) .- mu_bar .* sigma(2)

    # MT 101 in an ACE file does not include fission
    absorption = sigma(101)
    nu_fission = zeros(length(E))
    if haskey(table.reactions, 18)
        fission = sigma(18)
        absorption += fission
        nu_fission = nu_bar(table, E) .* fission
    end

    scatter = scattering_by_energy(table, E, E_grid)
    S = zeros(G, G)
    for h = 1:G
        S[:, h] = average(scatter[:, h])
    end

    return (TR = average(transport),
            A = average(absorption),
            NF = average(nu_fission),
            S = S)
end

end # module
