#=
Multigroup neutron diffusion on a rectangular mesh, as the eigenvalue problem

    A * Phi = (1/k) * M * Phi

A holds the losses (leakage, absorption, scattering out) minus scattering in,
and M holds fission. Each row is the balance of one group in one cell,
integrated over the cell's volume.

Group 1 is the highest energy. Neutrons only scatter down, and all fission
neutrons are born in group 1.
=#

module Diffusion

using SparseArrays
using ..geometry
using ..mesh
using ..eigen_solver

export build_matrices, solve_diffusion


function resistance(beta)
    #=
    Resistance of an outer face with albedo beta: flux at the face divided by the
    net current out. 1.0 = reflective (infinite), 0.0 = vacuum, -1.0 = zero flux
    =#
    return 2 * (1 + beta) / (1 - beta)
end


function face_couplings(D, material, widths, axis, beta_low, beta_high)
    #=
    Leakage per cm^2 through the faces normal to one axis, for a unit difference
    in flux. The half cells on both sides of a face, or the half cell and the
    boundary, act as resistances in series.

    :param D: D[g, m], diffusion coefficient of group g in material m
    :param material: material number of each cell
    :param widths: widths of the cells along the axis
    :param axis: 1, 2 or 3
    :param beta_low, beta_high: albedo of the outer faces
    :return: coupling[g, x, y, z] of the face on the low side of each cell. There
    is one more face than cells along the axis
    =#
    n = size(material, axis)
    step = CartesianIndex(ntuple(==(axis), 3))
    coupling = zeros(size(D, 1), (size(material) .+ Tuple(step))...)
    for face in CartesianIndices(axes(coupling)[2:4])
        i = face[axis]                          # the face between cells i-1 and i
        for g in axes(D, 1)
            below = i == 1 ? resistance(beta_low) :
                    widths[i-1] / (2 * D[g, material[face - step]])
            above = i == n + 1 ? resistance(beta_high) :
                    widths[i] / (2 * D[g, material[face]])
            coupling[g, face] = 1 / (below + above)
        end
    end
    return coupling
end


function build_matrices(m::Mesh, IDs, material, XS_Table, albedo)
    #=
    Build A and M. The unknowns are ordered by group, then z, then y, then x, so
    Phi can be reshaped to [g, z, y, x].

    Every column has the same pattern, and its rows are known in ascending order.
    The sparse matrices are therefore written directly, without listing the
    entries and sorting them afterwards.

    :param m: Mesh
    :param IDs, material: material of each cell, from material_map
    :param XS_Table: Dict of material ID to GroupXS
    :param albedo: Dict of outer face ("x-", "x+", "y-", ...) to albedo
    :return: sparse matrices A, M
    =#
    nx, ny, nz = size(m)
    dx, dy, dz = cell_widths(m)
    for ID in IDs
        haskey(XS_Table, ID) || throw(ArgumentError("No cross sections for material $ID."))
    end
    xs = [XS_Table[ID] for ID in IDs]
    nE = length(xs[1].D)

    # As arrays over [group, material]
    D = reduce(hcat, [mat.D for mat in xs])
    NF = reduce(hcat, [mat.NF for mat in xs])
    S = [mat.S for mat in xs]
    # Absorption, plus scattering to lower groups
    removal = [mat.A[g] + sum(mat.S[g, g+1:nE]) for g = 1:nE, mat in xs]

    Cx = face_couplings(D, material, dx, 1, albedo["x-"], albedo["x+"])
    Cy = face_couplings(D, material, dy, 2, albedo["y-"], albedo["y+"])
    Cz = face_couplings(D, material, dz, 3, albedo["z-"], albedo["z+"])

    # Distance between the unknowns of neighboring cells
    step_z = nE
    step_y = nE * nz
    step_x = nE * nz * ny
    N = nE * nz * ny * nx

    # Each column has at most the diagonal, 6 neighbors and nE-1 lower groups
    A = ColumnWriter(N, N * (7 + nE - 1))
    M = ColumnWriter(N, N)

    idx = 0
    for x = 1:nx, y = 1:ny, z = 1:nz
        mat = material[x, y, z]
        V = dx[x] * dy[y] * dz[z]
        Ax, Ay, Az = dy[y] * dz[z], dx[x] * dz[z], dx[x] * dy[y]
        for g = 1:nE
            idx += 1
            x_low, x_high = Ax * Cx[g, x, y, z], Ax * Cx[g, x+1, y, z]
            y_low, y_high = Ay * Cy[g, x, y, z], Ay * Cy[g, x, y+1, z]
            z_low, z_high = Az * Cz[g, x, y, z], Az * Cz[g, x, y, z+1]

            # Where neutrons of this cell and group go, in order of row
            x > 1 && add!(A, idx - step_x, -x_low)
            y > 1 && add!(A, idx - step_y, -y_low)
            z > 1 && add!(A, idx - step_z, -z_low)
            add!(A, idx, V * removal[g, mat] + x_low + x_high + y_low + y_high + z_low + z_high)
            for g2 = g+1:nE                     # downscattering
                add!(A, idx + g2 - g, -V * S[mat][g, g2])
            end
            z < nz && add!(A, idx + step_z, -z_high)
            y < ny && add!(A, idx + step_y, -y_high)
            x < nx && add!(A, idx + step_x, -x_high)
            end_column!(A, idx)

            # Fission neutrons start in group 1 of the same cell
            add!(M, idx - g + 1, V * NF[g, mat])
            end_column!(M, idx)
        end
    end
    return sparse(A), sparse(M)
end


#=
Writes a square sparse matrix column by column, in the format that
SparseMatrixCSC uses. Rows must be added in ascending order.
=#
mutable struct ColumnWriter
    count::Int                  # entries so far
    const colptr::Vector{Int}   # where each column starts
    const rows::Vector{Int}
    const values::Vector{Float64}
end

ColumnWriter(N, max_entries) =
    ColumnWriter(0, ones(Int, N + 1), zeros(Int, max_entries), zeros(max_entries))

function add!(w::ColumnWriter, row, value)
    value == 0 && return
    w.count += 1
    w.rows[w.count] = row
    w.values[w.count] = value
    return
end

end_column!(w::ColumnWriter, column) = (w.colptr[column+1] = w.count + 1)

function SparseArrays.sparse(w::ColumnWriter)
    N = length(w.colptr) - 1
    return SparseMatrixCSC(N, N, w.colptr, resize!(w.rows, w.count), resize!(w.values, w.count))
end


function solve_diffusion(m::Mesh, uniID::String, XS_Table; albedo, options...)
    #=
    Find k and the flux of a geometry.

    :param m: Mesh
    :param uniID: universe that fills the mesh
    :param XS_Table: Dict of material ID to GroupXS, from load_xs
    :param albedo: Dict of outer face ("x-", "x+", "y-", "y+", "z-", "z+") to
    albedo. 1.0 = reflective, 0.0 = vacuum, -1.0 = zero flux
    :param options: passed on to solve_k (w, tol, max_iter)
    :return k: multiplication factor
    :return Flux: Flux[x, y, z, g], group 1 is the highest energy. Its scale is
    arbitrary
    =#
    println("Getting materials in mesh")
    IDs, material = material_map(uniID, cell_centers(m)...)
    println("Building matrices")
    A, M = build_matrices(m, IDs, material, XS_Table, albedo)
    println("Solving")
    k, Phi = solve_k(A, M; options...)

    nx, ny, nz = size(m)
    Flux = permutedims(reshape(Phi, :, nz, ny, nx), (4, 3, 2, 1))
    return k, Flux
end

end # module
