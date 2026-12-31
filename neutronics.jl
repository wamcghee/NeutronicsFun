#=
Loads every module of the solver. Include this file at the top of a problem.
The order matters: each module uses the ones above it.
=#

include("./ACEReader.jl")           # read ACE files
using .ACEReader
include("./read_xsdir.jl")          # find ACE files
using .xsdir_reader
include("./materials.jl")           # define materials
using .materials
include("./group_constants.jl")     # nuclides: group cross sections
using .group_constants
include("./cross_sections.jl")      # materials: group cross sections
using .cross_sections
include("./geometry.jl")            # define and search the geometry
using .geometry
include("./plotting.jl")            # plot the geometry
using .plotting
include("./mesh.jl")                # rectangular mesh
using .mesh
include("./eigen_solver.jl")        # solve for k and the flux
using .eigen_solver
include("./Diffusion.jl")           # diffusion matrices
using .Diffusion
