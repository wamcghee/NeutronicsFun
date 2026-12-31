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
using SparseArrays
using LinearAlgebra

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

nx = length(x_grid)-1
ny = length(y_grid)-1
nz = length(z_grid)-1
nE = length(E_grid)-1

dx = diff(x_grid)
dy = diff(y_grid)
dz = diff(z_grid)

Ax = [y * z for y in dy, z in dz];
Ay = [x * z for x in dx, z in dz];
Az = [x * y for x in dx, y in dy];

x_point = x_grid[1:end-1] + dx/2
y_point = y_grid[1:end-1] + dy/2
z_point = z_grid[1:end-1] + dz/2


println("Getting materials in mesh")
material_mesh = [
	Cell_Table[get_cell_ID("Root", x, y, z)
	].fill for x in x_point, y in y_point, z in z_point]

println("Getting diffusion coefficients")
Dx_mesh = [XS_Table[material_mesh[x, y, z]]["D_$Ei"]*Ax[y,z]/dx[x] for x in 1:nx, y in 1:ny, z in 1:nz, Ei in 1:nE]
Dy_mesh = [XS_Table[material_mesh[x, y, z]]["D_$Ei"]*Ay[x,z]/dy[y] for x in 1:nx, y in 1:ny, z in 1:nz, Ei in 1:nE]
Dz_mesh = [XS_Table[material_mesh[x, y, z]]["D_$Ei"]*Az[x,y]/dz[z] for x in 1:nx, y in 1:ny, z in 1:nz, Ei in 1:nE]

Dx_hat_mesh = zeros(nx+1, ny, nz, nE)
Dx_hat_mesh[2:end-1, :, :, :] = 
	(2*Dx_mesh[1:end-1,:,:,:].*Dx_mesh[2:end,:,:,:]) ./ (Dx_mesh[1:end-1,:,:,:].+Dx_mesh[2:end,:,:,:])
Dy_hat_mesh = zeros(nx, ny+1, nz, nE)
Dy_hat_mesh[:, 2:end-1, :, :] = 
	(2*Dy_mesh[:,1:end-1,:,:].*Dy_mesh[:,2:end,:,:]) ./ (Dy_mesh[:,1:end-1,:,:].+Dy_mesh[:,2:end,:,:])
Dz_hat_mesh = zeros(nx, ny, nz+1, nE)
Dz_hat_mesh[:, :, 2:end-1, :] = 
	(2*Dz_mesh[:,:,1:end-1,:].*Dz_mesh[:,:,2:end,:]) ./ (Dz_mesh[:,:,1:end-1,:].+Dz_mesh[:,:,2:end,:])


# Albedo of each outer face: 1.0 = reflective, 0.0 = vacuum, -1.0 = zero flux
albedo = Dict(
	"x-" => 1.0, 
	"x+" => 1.0, 
	"y-" => 1.0, 
	"y+" => 1.0, 
	"z-" => 1.0, 
	"z+" => 1.0)

# Coupling between a boundary cell's center and the outside
function boundary_coupling(D_mesh, Area, beta)
	return 1 ./ (1 ./ (2*D_mesh) .+ (2*(1 + beta)/(1 - beta)) ./ Area)
end

Dx_hat_mesh[1, :, :, :]   = boundary_coupling(Dx_mesh[1, :, :, :],   Ax, albedo["x-"])
Dx_hat_mesh[end, :, :, :] = boundary_coupling(Dx_mesh[end, :, :, :], Ax, albedo["x+"])
Dy_hat_mesh[:, 1, :, :]   = boundary_coupling(Dy_mesh[:, 1, :, :],   Ay, albedo["y-"])
Dy_hat_mesh[:, end, :, :] = boundary_coupling(Dy_mesh[:, end, :, :], Ay, albedo["y+"])
Dz_hat_mesh[:, :, 1, :]   = boundary_coupling(Dz_mesh[:, :, 1, :],   Az, albedo["z-"])
Dz_hat_mesh[:, :, end, :] = boundary_coupling(Dz_mesh[:, :, end, :], Az, albedo["z+"])

println("Building utilities for matrix")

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
	for yi = 1:ny
		for zi = 1:nz
			# Determine material
			material_ID = material_mesh[xi, yi, zi]

			for Ei = 1:nE
				idx = matrix_idx(xi, yi, zi, Ei)
				V = dx[xi]*Ax[yi, zi]
				
				# A diagonal
				value = 0
				value += V*(XS_Table[material_ID]["A_$Ei"] + sum([XS_Table[material_ID]["S_$(Ei)->$(Ej)"] for Ej = Ei+1:nE]; init=0.0))
				value += Dx_hat_mesh[xi,yi,zi,Ei] + Dx_hat_mesh[xi+1,yi,zi,Ei] + Dy_hat_mesh[xi,yi,zi,Ei] + Dy_hat_mesh[xi,yi+1,zi,Ei] + Dz_hat_mesh[xi,yi,zi,Ei] + Dz_hat_mesh[xi,yi,zi+1,Ei]
				set_A(idx, idx, value)

				# x-
				if xi > 1
					set_A(idx, matrix_idx(xi-1, yi, zi, Ei), -Dx_hat_mesh[xi, yi, zi, Ei])
				end
				# x+
				if xi < nx
					set_A(idx, matrix_idx(xi+1, yi, zi, Ei), -Dx_hat_mesh[xi+1, yi, zi, Ei])
				end

				# y-
				if yi > 1
					set_A(idx, matrix_idx(xi, yi-1, zi, Ei), -Dy_hat_mesh[xi, yi, zi, Ei])
				end
				# y+
				if yi < ny
					set_A(idx, matrix_idx(xi, yi+1, zi, Ei), -Dy_hat_mesh[xi, yi+1, zi, Ei])
				end

				# z-
				if zi > 1
					set_A(idx, matrix_idx(xi, yi, zi-1, Ei), -Dz_hat_mesh[xi, yi, zi, Ei])
				end
				# z+
				if zi < nz
					set_A(idx, matrix_idx(xi, yi, zi+1, Ei), -Dz_hat_mesh[xi, yi, zi+1, Ei])
				end

				# Downscattering
				for Ej = Ei+1 : nE
					set_A(matrix_idx(xi, yi, zi, Ej), idx, -V*XS_Table[material_ID]["S_$(Ei)->$(Ej)"])
				end

				# Fission
				set_M(matrix_idx(xi, yi, zi, 1), idx, V*XS_Table[material_ID]["NF_$(Ei)"])

			end
		end
	end
	println(xi/nx)
end

println("Generating sparse matrices")
A = sparse(Ai_indexes, Aj_indexes, A_values)
dropzeros!(A)
set_M(size(A)[1], size(A)[2], 0.0)
M = sparse(Mi_indexes, Mj_indexes, M_values)


println("Solving")

function solve_k(A, M; w = 1.85, tol = 1e-5, max_iter = 2000)
	# Splitting A = L + U. w = 1 is Gauss-Seidel, 1 < w < 2 over-relaxes (SOR)
	D = Diagonal(A)
	L = tril(A, -1) + D/w
	U = triu(A, 1) + (1 - 1/w)*D

	Phi = ones(size(A, 1))
	MPhi = M*Phi
	k = 1.0
	for iter = 1:max_iter
		Phi_new = L \ (MPhi/k - U*Phi)
		MPhi_new = M*Phi_new
		k_new = k * sum(MPhi_new)/sum(MPhi)

		k_conv = abs(k_new/k - 1)
		Phi_conv = norm(Phi_new - Phi)/norm(Phi_new)
		Phi, MPhi, k = Phi_new, MPhi_new, k_new
		iter % 50 == 0 && println("Iteration $iter: k = $k, flux change = $Phi_conv")
		if k_conv < tol && Phi_conv < tol
			println("Converged after $iter iterations: k = $k")
			return k, Phi
		end
	end
	error("Not converged after $max_iter iterations")
end

k, Phi = solve_k(A, M)

Flux = permutedims(reshape(Phi, (nE, nz, ny, nx)), (4, 3, 2, 1))
