#=
Tests of the geometry, matrices and solver. They use made up cross sections, so
no nuclear data is needed.

Run with:   julia test_diffusion.jl
=#

using Test
using SparseArrays
using LinearAlgebra

include("./geometry.jl")
using .geometry
include("./mesh.jl")
using .mesh
include("./eigen_solver.jl")
using .eigen_solver
include("./Diffusion.jl")
using .Diffusion

# Same fields as GroupXS, which needs the nuclear data library to load
struct TestXS
    D::Vector{Float64}
    A::Vector{Float64}
    NF::Vector{Float64}
    S::Matrix{Float64}
end

faces = ("x-", "x+", "y-", "y+", "z-", "z+")
all_faces(beta) = Dict(face => beta for face in faces)

# A box of moderator with an off-center fuel cylinder, and a nested universe
define_Surface("box", "box", [0, 10, 0, 12, 0, 14])
define_Surface("pin", "cyl", [3, 4, 2, 1, 9])
define_Surface("half", "pz", [5])
define_Cell("bottom", ["half"], [], "material", "fuel")
define_Cell("top", [], ["half"], "material", "absorber")
define_Universe("split", ["bottom", "top"], [])
define_Cell("pin", ["pin"], [], "universe", "split")
define_Cell("rest", ["box"], ["pin"], "material", "moderator")
define_Universe("Root", ["pin", "rest"], [])

XS = Dict(
    "fuel"      => TestXS([1.5, 0.4], [0.01, 0.10], [0.012, 0.18], [0 0.02; 0 0]),
    "absorber"  => TestXS([1.0, 0.2], [0.02, 0.90], [0.0, 0.0],    [0 0.01; 0 0]),
    "moderator" => TestXS([1.2, 0.8], [0.0, 0.0003], [0.0, 0.0],   [0 0.03; 0 0]))

test_mesh = Mesh([0:1:6; 8; 10], 0:1:12, [0:0.5:8; 10:2:14])

@testset "diffusion" begin

    @testset "material map" begin
        x, y, z = cell_centers(test_mesh)
        IDs, map = material_map("Root", x, y, z)
        one_by_one = [Cell_Table[get_cell_ID("Root", a, b, c)].fill for a in x, b in y, c in z]
        @test IDs[map] == one_by_one
        @test sort(IDs) == ["absorber", "fuel", "moderator"]
        # The nesting lists every universe on the way down
        @test get_cell_ID("Root", 3, 4, 2, true) == ("bottom", [("Root", "pin"), ("split", "bottom")])
        # Outside the box there is no cell
        @test_throws ArgumentError material_map("Root", [20.0], y, z)
    end

    @testset "surfaces" begin
        inside(type, params, point) = surface_inside(define_Surface("test", type, params), point...)
        for (i, type) in enumerate(("px", "py", "pz"))
            @test inside(type, [2], [j == i ? 1.9 : 9.0 for j = 1:3])
            @test !inside(type, [2], [j == i ? 2.1 : -9.0 for j = 1:3])
        end
        @test inside("planeEQ", [1, 1, 0, -2], (0.9, 0.9, 5)) && !inside("planeEQ", [1, 1, 0, -2], (1.1, 1.1, 5))
        @test inside("cyl", [0, 0, 1], (0, 1, 1e6)) && !inside("cyl", [0, 0, 1], (0.8, 0.8, 0))
        # A changed surface is noticed by the next lookup
        define_Surface("half", "pz", [1.5])
        @test get_cell_ID("Root", 3, 4, 2) == "top"
        define_Surface("half", "pz", [5])
        @test get_cell_ID("Root", 3, 4, 2) == "bottom"
    end

    @testset "neutron balance" begin
        IDs, map = material_map("Root", cell_centers(test_mesh)...)
        A, M = build_matrices(test_mesh, IDs, map, XS, all_faces(1.0))
        dx, dy, dz = cell_widths(test_mesh)
        nx, ny, nz = size(test_mesh)
        # With no leakage, neutrons only disappear by absorption
        absorbed = [dx[i]*dy[j]*dz[k]*XS[IDs[map[i,j,k]]].A[g]
                    for g = 1:2, k = 1:nz, j = 1:ny, i = 1:nx]
        @test isapprox(vec(sum(A, dims=1)), vec(absorbed), atol = 1e-10)
        # Diffusion within a group is symmetric
        @test issymmetric(A[1:2:end, 1:2:end]) && issymmetric(A[2:2:end, 2:2:end])
        # The columns were written with their rows in order
        @test A == sparse(findnz(A)..., size(A)...)
    end

    define_Cell("all fuel", ["box"], [], "material", "fuel")
    define_Universe("Fuel", ["all fuel"], [])

    @testset "infinite medium" begin
        k, Flux = solve_diffusion(test_mesh, "Fuel", XS, albedo = all_faces(1.0), tol = 1e-9)
        # Group 1: (A1 + S12) phi1 = source, group 2: A2 phi2 = S12 phi1
        ratio = 0.02 / 0.10
        @test k ≈ (0.012 + 0.18 * ratio) / (0.01 + 0.02) rtol = 1e-6
        @test all(isapprox.(Flux[:, :, :, 2] ./ Flux[:, :, :, 1], ratio, rtol = 1e-5))
    end

    @testset "bare box" begin
        # One group, zero flux on the faces: k = NF / (A + D * buckling)
        one_group = Dict("fuel" => TestXS([1.5], [0.05], [0.4], zeros(1, 1)))
        fine = Mesh(0:0.5:10, 0:0.5:12, 0:0.5:14)
        k, Flux = solve_diffusion(fine, "Fuel", one_group, albedo = all_faces(-1.0), tol = 1e-8)
        buckling = (pi/10)^2 + (pi/12)^2 + (pi/14)^2
        @test k ≈ 0.4 / (0.05 + 1.5 * buckling) rtol = 2e-3
        @test all(Flux .> 0)
        # Leakage grows from reflective to vacuum to zero flux
        k_vacuum, _ = solve_diffusion(fine, "Fuel", one_group, albedo = all_faces(0.0))
        @test k < k_vacuum < 0.4 / 0.05
    end
end
