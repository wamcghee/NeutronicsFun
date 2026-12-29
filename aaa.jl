using DelimitedFiles
include("./ACEReader.jl")
using .ACEReader
include("./read_xsdir.jl")
using .xsdir_reader
include("./materials.jl")
using .materials

function group_average(E, sigma, groups)
end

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


E_grid_n = 8
E_grid = exp10.(range(-1,stop=7,length=E_grid_n+1))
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
	
	for i = 1:length(material.nuclides)
		# Load cross sections
		xs = get_xs(material.nuclides[i], material.temperature)
		#E, elastic =  xs_arrays(xs, 2)
		elastic_group = group_xs(xs.reactions[2], E_grid)
		disappear_group = group_xs(xs.reactions[101], E_grid)
		if 18 in keys(xs.reactions)
			fission_group = group_xs(xs.reactions[18], E_grid)
			group_nu_bar = ones(size(elastic_group)) * 2.3
		else
			fission_group = zeros(size(elastic_group))
			group_nu_bar = zeros(size(elastic_group))
		end

	end
		
end
