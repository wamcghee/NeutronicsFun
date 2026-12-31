include("./neutronics.jl")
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
# Group boundaries in eV, descending. Group g is between E_grid[g] and
# E_grid[g+1], so group 1 is the highest energy.
# The last group is thermal. Above 0.625 eV a room temperature Maxwellian has
# almost no neutrons, so scattering up out of the thermal group is left out.
# Raise E_thermal if the materials are much hotter than that.
E_thermal = 0.625
E_grid = vcat(exp10.(7:-3.5:0), E_thermal, 1e-5)
# XS_Table[material ID], e.g. XS_Table["fuel"].S[1, 2] for scattering from group
# 1 to 2. Also .D, .A and .NF. D is in cm, the others are in 1/cm
XS_Table = load_xs(E_grid)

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


println("Building mesh")

x_grid = vcat(
	collect(x_min:5:-r_core-5), 
	collect(-r_core:2:r_core-2), 
	collect(r_core:5:x_max))
y_grid = vcat(
	collect(y_min:5:-r_core-5), 
	collect(-r_core:2:r_core-2), 
	collect(r_core:5:y_max))
z_grid = vcat(
	collect(z_min:5:-r_core-5), 
	collect(-r_core:2:r_core-2), 
	collect(r_core:5:z_max))

problem_mesh = Mesh(x_grid, y_grid, z_grid)

# Albedo of each outer face: 1.0 = reflective, 0.0 = vacuum, -1.0 = zero flux
albedo = Dict(
	"x-" => 1.0,
	"x+" => 1.0,
	"y-" => 1.0,
	"y+" => 1.0,
	"z-" => 1.0,
	"z+" => 1.0)

# Flux[x, y, z, g], group 1 is the highest energy
k, Flux = solve_diffusion(problem_mesh, "Root", XS_Table, albedo = albedo)
