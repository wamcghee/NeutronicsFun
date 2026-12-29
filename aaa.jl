using DelimitedFiles
include("./ACEReader.jl")
using .ACEReader
include("./read_xsdir.jl")
using .xsdir_reader
include("./materials.jl")
using .materials
include("./group_constants.jl")
using .group_constants

gas_dens_MPa = 10 * (300/865) * 6.022e23 / 22.4 / 1000

BF3 = define_Material(
    ID = "BF3",
    number_density = 4 * gas_dens_MPa,
    nuclides = ["B-nat", "F-nat"],
    atomic_fracs = [1.0, 3.0]
    )

graphite = define_Material(
    ID = "graphite",
    density = 1.7,
    nuclides = ["C-12"],
    atomic_fracs = [1.0]
    )

fuel = define_Material(
    ID = "fuel",
    density = 10.0,
    nuclides = ["U-nat"],
    atomic_fracs = [1.0]
    )


# Group boundaries in eV, ascending. Groups are numbered from the top down:
# group 1 is the highest energy, so "S_i->j" is scattering to a lower energy.
# The last group is thermal. Above 0.625 eV a room temperature Maxwellian has
# almost no neutrons, so scattering up out of the thermal group is left out.
# Raise E_thermal if the materials are much hotter than that.
E_thermal = 0.625
E_grid = vcat(1e-5, E_thermal, exp10.(0:7))
E_grid_n = length(E_grid) - 1
# XS_Table[material ID][type], e.g. XS_Table["fuel"]["S_1->2"]
# D is in cm, the others are macroscopic cross sections in 1/cm
XS_Table = Dict()

XS_types = xsdir_ZAID = String[]
for i = 1:E_grid_n
	push!(XS_types, string("D_", i))
end
for i = 1:E_grid_n
	push!(XS_types, string("A_", i))
end
for i = 1:E_grid_n-1
	for j = i+1:E_grid_n
		push!(XS_types, string("S_", i, "->", j))
	end
end
for i = 1:E_grid_n
	push!(XS_types, string("NF_", i))
end


for (ID, material) in Material_Table

	# Macroscopic cross sections, summed over the nuclides
	TR = zeros(E_grid_n)
	A = zeros(E_grid_n)
	NF = zeros(E_grid_n)
	S = zeros(E_grid_n, E_grid_n)

	for i = 1:length(material.nuclides)
		# Load cross sections
		xs = get_xs(material.nuclides[i], material.temperature)
		micro = micro_group_xs(xs, E_grid, T_thermal = material.temperature)

		# atoms/cm^3 * barns * 1e-24 cm^2/barn = 1/cm
		dens = material.atomic_dens[i] * 1e-24
		TR .+= dens * micro.TR
		A .+= dens * micro.A
		NF .+= dens * micro.NF
		S .+= dens * micro.S
	end

	D = 1 ./ (3 * TR)

	table = Dict{String, Float64}()
	for i = 1:E_grid_n
		table["D_$i"] = D[i]
		table["A_$i"] = A[i]
		table["NF_$i"] = NF[i]
		for j = i+1:E_grid_n
			table["S_$i->$j"] = S[i, j]
		end
	end
	XS_Table[ID] = table

end
