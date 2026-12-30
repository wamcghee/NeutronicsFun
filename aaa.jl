using DelimitedFiles
include("./ACEReader.jl")
using .ACEReader
include("./read_xsdir.jl")
using .xsdir_reader
include("./materials.jl")
using .materials
include("./group_constants.jl")
using .group_constants
include("./geometry.jl")
using .geometry
using PyPlot

gas_dens_MPa = 10 * (300/865) * 6.022e23 / 22.4 / 1000

# Material definitions
println("Material definition")

BF3 = define_Material(
	ID = "BF3",
	number_density = 4 * gas_dens_MPa,
	nuclides = ["B-nat", "F-nat"],
	atomic_fracs = [1.0, 3.0],
	color = [10, 200, 120]
	)
println("BF3 done")

graphite = define_Material(
	ID = "graphite",
	density = 1.7,
	nuclides = ["C-12"],
	atomic_fracs = [1.0],
	color = [50, 50, 50]
	)
println("graphite done")

fuel = define_Material(
	ID = "fuel",
	density = 10.0,
	nuclides = ["U-nat"],
	atomic_fracs = [1.0],
	color = [220, 50, 50]
	)
println("fuel done")


println("Loading cross sections")
# Group boundaries in eV, ascending. Groups are numbered from the top down:
# group 1 is the highest energy, so "S_i->j" is scattering to a lower energy.
# The last group is thermal. Above 0.625 eV a room temperature Maxwellian has
# almost no neutrons, so scattering up out of the thermal group is left out.
# Raise E_thermal if the materials are much hotter than that.
E_thermal = 0.625
E_grid = vcat(1e-5, E_thermal, exp10.(0:3.5:7))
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


# Pull in cross sections

for (ID, material) in Material_Table
	println(ID)
	
	# Macroscopic cross sections, summed over the nuclides
	TR = zeros(E_grid_n)
	A = zeros(E_grid_n)
	NF = zeros(E_grid_n)
	S = zeros(E_grid_n, E_grid_n)

	for i = 1:length(material.nuclides)
		println(material.nuclides[i])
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

# Geometry definition
println("Defining geometry")

x_min = -100.0
x_max = 100.0
y_min = -100.0
y_max = 100.0
z_min = -100.0
z_max = 100.0


r_core = 60.0
pitch = 20.0
r_pin = 5.0


pin_list_surf = String[]
pin_list_cell = String[]
for x = -r_core:pitch:r_core
	for y = -r_core:pitch:r_core
		if (x^2 + y^2) < r_core^2
			define_Surface(
				"pin_$(x)_$(y)_surf",
				"cyl",
				[x, y, r_pin, -r_core, r_core],
				[]
			)
			define_Cell(
				"pin_$(x)_$(y)_cell",
				["pin_$(x)_$(y)_surf"],
				[],
				"material",
				"fuel",
				[]
			)
			push!(pin_list_surf, "pin_$(x)_$(y)_surf")
			push!(pin_list_cell, "pin_$(x)_$(y)_cell")
		end

	end
end

define_Surface(
	"mod",
	"box",
	[x_min, x_max, y_min, y_max, z_min, z_max],
	[]
	)

define_Cell(
	"mod_cell",
	["mod"],
	pin_list_surf,
	"material",
	"graphite",
	[]
	)

define_Cell(
	"outside",
	[],
	["mod"],
	"material",
	"outside",
	[]
	)

define_Universe(
	"Root",
	[pin_list_cell; ["mod_cell"]; ["outside"]],
	[]
	)

println("Making plot 1")
figure()
plot_universe("Root", "z", 0, x_min, x_max, 400, y_min, y_max, 400)
println("Making plot 2")
figure()
plot_universe("Root", "x", -10, y_min, y_max, 100, z_min, z_max, 100)

x_grid = vcat(
	collect(x_min:5:-r_core), 
	collect(-r_core:2:r_core), 
	collect(r_core:5:x_max))
y_grid = vcat(
	collect(y_min:5:-r_core), 
	collect(-r_core:2:r_core), 
	collect(r_core:5:y_max))
z_grid = vcat(
	collect(z_min:5:-r_core), 
	collect(-r_core:2:r_core), 
	collect(r_core:5:z_max))

nx = length(x_grid)-1
ny = length(y_grid)-1
nz = length(z_grid)-1
nE = length(E_grid)-1

dx = diff(x_grid)
dy = diff(y_grid)
dz = diff(z_grid)

x_point = x_grid[1:end-1] + dx/2
y_point = y_grid[1:end-1] + dy/2
z_point = z_grid[1:end-1] + dz/2

function matrix_idx(xi, yi, zi, Ei)
	return Ei + (zi - 1)*nE + (yi - 1)*nE*nz + (xi - 1)*nE*nz*ny
end

Ai_indexes = Int64[]
Aj_indexes = Int64[]
A_values = Float64[]
Mi_indexes = Int64[]
Mj_indexes = Int64[]
M_values = Float64[]

function set_A(i, j, value)
	push!(Ai_indexes, i)
	push!(Aj_indexes, j)
	push!(A_values, value)
end

function set_M(i, j, value)
	push!(Mi_indexes, i)
	push!(Mj_indexes, j)
	push!(M_values, value)
end


println("Writing matrices")
for xi = 1:nx
	x = (x_grid[xi] + x_grid[xi+1])
	for yi = 1:ny
		for zi = 1:nz
			# Determine material
			cell_ID = get_cell_ID("Root", x_point[xi], y_point[yi], z_point[zi])
            material_ID = Cell_Table[cell_ID].fill
			for Ei = 1:nE
				x = XS_Table[material_ID]["D_$Ei"]
				idx = matrix_idx(xi, yi, zi, Ei)
				set_A(matrix_idx(xi, yi, zi, Ei), matrix_idx(xi, yi, zi, Ei), 1)
			end
		end
	end
	println(xi/nx)
end

A = sparse(Ai_indexes, Aj_indexes, A_values)
dropzeros!(A)
M = sparse(Mi_indexes, Mj_indexes, M_values)
dropzeros!(M)

#=
    for bin = 1:bins(zone)
            n = n + 1;
            A(n, n) = dxs(n)*(A1 + S12); % Diagonal, fast
            A(n + bins_total, n + bins_total) = dxs(n)*A2; % Diagonal, thermal
            A(n + bins_total, n) = -dxs(n)*S12; % Scattering into thermal
            M(n, n) = dxs(n)*NF1; % Fast fission
            M(n, n + bins_total) = dxs(n)*NF2; % Thermal fission
            D(n) = D1/dxs(n); % Diffusion, fast
            D(n + bins_total) = D2/dxs(n); % Diffusion, thermal
        end        
    end
=#