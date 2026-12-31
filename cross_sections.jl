#=
Macroscopic group cross sections of materials
=#

module cross_sections

using ..materials
using ..group_constants

export GroupXS, macro_group_xs, load_xs


struct GroupXS
    #=
    Group constants of one material. Group 1 is the highest energy.

    D: diffusion coefficients (cm)
    A: absorption, including fission (1/cm)
    NF: neutrons per fission times fission (1/cm)
    S: S[i, j] is scattering from group i into group j (1/cm)
    =#
    D::Vector{Float64}
    A::Vector{Float64}
    NF::Vector{Float64}
    S::Matrix{Float64}
end


function macro_group_xs(material::Material, E_grid)
    #=
    Group constants of a material, summed over its nuclides. The last group is
    thermal, at the temperature of the material.

    :param material: Material struct
    :param E_grid: descending group boundaries in eV
    :return: GroupXS
    =#
    nE = length(E_grid) - 1
    TR = zeros(nE)
    A = zeros(nE)
    NF = zeros(nE)
    S = zeros(nE, nE)

    for (nuclide, atomic_dens) in zip(material.nuclides, material.atomic_dens)
        println("  ", nuclide)
        micro = micro_group_xs(get_xs(nuclide, material.temperature), E_grid,
                               T_thermal = material.temperature)

        # atoms/cm^3 * barns * 1e-24 cm^2/barn = 1/cm
        dens = atomic_dens * 1e-24
        TR .+= dens * micro.TR
        A .+= dens * micro.A
        NF .+= dens * micro.NF
        S .+= dens * micro.S
    end
    return GroupXS(1 ./ (3 * TR), A, NF, S)
end


function load_xs(E_grid, material_table = Material_Table)
    #=
    Group constants of every defined material.

    :param E_grid: descending group boundaries in eV
    :return: Dict of material ID to GroupXS, e.g. XS_Table["fuel"].S[1, 2]
    =#
    XS_Table = Dict{String, GroupXS}()
    for (ID, material) in material_table
        println(ID)
        XS_Table[ID] = macro_group_xs(material, E_grid)
    end
    return XS_Table
end

end # module
