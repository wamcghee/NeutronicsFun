module geometry

export Trans, Trans_Table, define_Trans,
    Surface, Surface_Table, define_Surface,
    Cell, Cell_Table, define_Cell,
    Universe, Universe_Table, define_Universe, ROOT_UNIVERSE,
    get_cell_ID, material_map, absolute_position,
    surface_distance, surface_inside, surface_bounds

#=
--------------------------------------------------------------------------------
Transformations
--------------------------------------------------------------------------------
=#
mutable struct Trans
    type::String
    params::Vector{Float64}
end

const Trans_Table = Dict{String, Trans}()

function define_Trans(
    ID::String,
    type::String,
    params::Vector
    )
    trans = Trans(type, convert.(Float64, params))
    Trans_Table[ID] = trans
    return trans
end


#=
--------------------------------------------------------------------------------
Surfaces
--------------------------------------------------------------------------------
=#

mutable struct Surface
    type::Symbol        # :cyl for "cyl". Symbols are much faster to compare
    params::Vector{Float64}
    trans::Vector{String}
end

const Surface_Table = Dict{String, Surface}()

function define_Surface(
    ID::String,
    type::String,
    params::Vector,
    trans::Vector = []
    )
    surf = Surface(Symbol(type), convert.(Float64, params), trans)
    Surface_Table[ID] = surf
    forget_resolved_cells()
    return surf
end


#=
--------------------------------------------------------------------------------
Cells
--------------------------------------------------------------------------------
=#

mutable struct Cell
    surfs_within::Vector{String}
    surfs_outside::Vector{String}
    fill_type::String
    fill::String
    trans::Vector{String}
end

const Cell_Table = Dict{String, Cell}()

function define_Cell(
    ID::String,
    surfs_within::Vector,
    surfs_outside::Vector,
    fill_type::String,
    fill::String,
    trans::Vector = []
    )
    cell = Cell(surfs_within, surfs_outside, fill_type, fill, trans)
    Cell_Table[ID] = cell
    forget_resolved_cells()
    return cell
end

#=
--------------------------------------------------------------------------------
Universes
--------------------------------------------------------------------------------
=#

mutable struct Universe
    cells::Vector{String}
    trans::Vector{String}
end

const Universe_Table = Dict{String, Universe}()

function define_Universe(
    ID::String,
    cells::Vector,
    trans::Vector
    )
    universe = Universe(cells, trans)
    Universe_Table[ID] = universe
    forget_resolved_cells()
    return universe
end

ROOT_UNIVERSE = "Root"


#=
--------------------------------------------------------------------------------
Resolved cells

Looking up every surface by name at every point is slow. The first time a
universe is searched, its cells are stored here with their surfaces in place of
the names. Each surface is kept with its bounds, so that a point far from it is
ruled out quickly. Defining a surface, cell or universe clears the store, so
definitions can come in any order. Use the define functions to make changes:
editing a Surface or Cell directly is not noticed.
--------------------------------------------------------------------------------
=#

struct BoundedSurface
    low::NTuple{3, Float64}
    high::NTuple{3, Float64}
    surf::Surface
end

function BoundedSurface(surfID::String)
    surf = Surface_Table[surfID]
    low, high = surface_bounds(surf)
    # Slightly larger, to be safe from rounding
    return BoundedSurface(Tuple(low .- 1e-9 .* (1 .+ abs.(low))),
                          Tuple(high .+ 1e-9 .* (1 .+ abs.(high))), surf)
end

function surface_inside(b::BoundedSurface, x, y, z)
    # & instead of && avoids branches, which is faster here
    near = (b.low[1] <= x) & (x <= b.high[1]) &
           (b.low[2] <= y) & (y <= b.high[2]) &
           (b.low[3] <= z) & (z <= b.high[3])
    return near && surface_inside(b.surf, x, y, z)
end

struct ResolvedCell
    ID::String
    surfs_within::Vector{BoundedSurface}
    surfs_outside::Vector{BoundedSurface}
    fills_universe::Bool
    fill::String
end

# The Dict is replaced and never changed, so threads can read it without a lock
const Resolved_Table = Ref(Dict{String, Vector{ResolvedCell}}())
const Resolved_Lock = ReentrantLock()

function forget_resolved_cells()
    lock(Resolved_Lock) do
        Resolved_Table[] = Dict{String, Vector{ResolvedCell}}()
    end
end

function resolved_cells(uniID::String)
    # The cells of a universe, with their surfaces
    stored = get(Resolved_Table[], uniID, nothing)
    return isnothing(stored) ? resolve_cells(uniID) : stored
end

function resolve_cells(uniID::String)
    haskey(Universe_Table, uniID) ||
        throw(ArgumentError("No universe named $uniID is defined."))
    resolve(ID, cell) = ResolvedCell(ID,
                                     BoundedSurface.(cell.surfs_within),
                                     BoundedSurface.(cell.surfs_outside),
                                     cell.fill_type != "material",
                                     cell.fill)
    lock(Resolved_Lock) do
        cells = [resolve(ID, Cell_Table[ID]) for ID in Universe_Table[uniID].cells]
        Resolved_Table[] = merge(Resolved_Table[], Dict(uniID => cells))
        return cells
    end
end


#=
--------------------------------------------------------------------------------
Utility functions
--------------------------------------------------------------------------------
=#

function get_cell_ID(
    uniID::String,
    x::Number,
    y::Number,
    z::Number,
    track_nesting::Bool = false,
    nesting::Union{Nothing, Vector{Any}} = nothing)
    #=
    Find the cell at a point. The first cell in the universe's list that contains
    the point is used, searching inside it if it is filled with a universe.

    :param uniID: universe to look in
    :param track_nesting: also return the (universe, cell) pairs passed through
    :return: cell ID, or (cell ID, nesting)
    =#
    if track_nesting && isnothing(nesting)
        nesting = Any[]
    end

    # Check each cell in the universe
    for cell in resolved_cells(uniID)
        inside_cell(cell, x, y, z) || continue

        # Add universe and cell to nesting
        if track_nesting
            push!(nesting, (uniID, cell.ID))
        end
        # Base case, fill is material
        if !cell.fills_universe
            return track_nesting ? (cell.ID, nesting) : cell.ID
        end
        # Recursive case, fill is another universe
        # Transform coordinates
        point = undo_transformations(Universe_Table[cell.fill].trans, x, y, z)
        return get_cell_ID(cell.fill, point..., track_nesting, nesting)
    end

    # Tell user if a void exists.
    throw(ArgumentError("No cell at position $x, $y, $z in universe $uniID."))
end

function undo_transformations(transIDs, x, y, z)
    # Apply transformations in reverse order to the coordinates
    for idx = length(transIDs):-1:1
        x, y, z = transform(Trans_Table[transIDs[idx]], -1, x, y, z)
    end
    return x, y, z
end

function inside_cell(cell::ResolvedCell, x, y, z)
    for surf in cell.surfs_within
        surface_inside(surf, x, y, z) || return false
    end
    for surf in cell.surfs_outside
        surface_inside(surf, x, y, z) && return false
    end
    return true
end


#-------------------------------------------------------------------------------

function surface_mask(surf::Surface, x, y, z)
    #=
    Marks the points of a grid that are inside a surface. Only the points within
    the bounds of the surface are tested, so small surfaces are cheap.

    :param x, y, z: ascending coordinates of the grid points along each axis
    :return: BitArray{3}, true where (x[i], y[j], z[k]) is inside
    =#
    low, high = surface_bounds(surf)
    # One extra point on each side guards against rounding in the bounds
    function near(points, lo, hi)
        first = max(1, searchsortedfirst(points, lo) - 1)
        last = min(length(points), searchsortedlast(points, hi) + 1)
        return first:last
    end
    mask = falses(length(x), length(y), length(z))
    for k in near(z, low[3], high[3]), j in near(y, low[2], high[2]), i in near(x, low[1], high[1])
        mask[i, j, k] = surface_inside(surf, x[i], y[j], z[k])
    end
    return mask
end


function material_map(uniID::String, x, y, z)
    #=
    Find the material at every point of a grid. Gives the same answer as calling
    get_cell_ID at each point, but tests each surface once for the whole grid and
    combines the results, instead of searching the cells again at every point.

    :param uniID: universe to look in
    :param x, y, z: ascending coordinates of the grid points along each axis
    :return IDs: Vector of the material IDs that were found
    :return map: Array of integers, IDs[map[i, j, k]] is at (x[i], y[j], z[k])
    =#
    # One type for every kind of input, so Julia compiles the search only once
    x, y, z = Vector{Float64}.((x, y, z))
    all(issorted, (x, y, z)) || throw(ArgumentError("Grid points must be ascending."))
    IDs = String[]
    map = zeros(Int, length(x), length(y), length(z))
    masks = Dict{String, BitArray{3}}()
    fill_universe!(map, IDs, masks, uniID, trues(size(map)), x, y, z)
    return IDs, map
end

function fill_universe!(map, IDs, masks, uniID, region, x, y, z)
    # Set map at the points of region, all of which are in universe uniID
    haskey(Universe_Table, uniID) ||
        throw(ArgumentError("No universe named $uniID is defined."))
    mask(surfID) = get!(() -> surface_mask(Surface_Table[surfID], x, y, z), masks, surfID)

    # As in get_cell_ID, the first cell in the list that contains a point wins
    remaining = copy(region)
    for cellID in Universe_Table[uniID].cells
        cell = Cell_Table[cellID]
        inside = copy(remaining)
        for surfID in cell.surfs_within
            inside .&= mask(surfID)
        end
        for surfID in cell.surfs_outside
            inside .&= .!mask(surfID)
        end
        any(inside) || continue

        if cell.fill_type == "material"
            map[inside] .= material_number!(IDs, cell.fill)
        elseif isempty(Universe_Table[cell.fill].trans)
            fill_universe!(map, IDs, masks, cell.fill, inside, x, y, z)
        else
            # The points are no longer on a grid once transformed
            for I in findall(inside)
                found = get_cell_ID(uniID, x[I[1]], y[I[2]], z[I[3]])
                map[I] = material_number!(IDs, Cell_Table[found].fill)
            end
        end
        remaining .&= .!inside
    end

    # Tell user if a void exists.
    if any(remaining)
        i, j, k = Tuple(findfirst(remaining))
        throw(ArgumentError("No cell at position $(x[i]), $(y[j]), $(z[k]) in universe $uniID."))
    end
end

function material_number!(IDs, ID)
    # Position of ID in IDs, adding it if it is new
    n = findfirst(==(ID), IDs)
    isnothing(n) || return n
    push!(IDs, ID)
    return length(IDs)
end


#-------------------------------------------------------------------------------

function absolute_position(nesting, x, y, z, u = 10, v = 10, w = 10)
    if u == 10
        include_vector = false
    else
        include_vector = true
    end
    # Get cell and universe information
    for idx = length(nesting):-1:1
        uniID, cellID = nesting[idx]
        universe = Universe_Table[uniID]
        cell = Cell_Table[cellID]
        # Perform cell transformations
        for idx = 1:length(cell.trans)
            transID = cell.trans[idx]
            trans = Trans_Table[transID]
            x, y, z, u, v, w = transform(trans, 1, x, y, z, u, v, w)
        end
        # Perform univese transformations
        for idx = 1:length(universe.trans)
            transID = universe.trans[idx]
            trans = Trans_Table[transID]
            x, y, z, u, v, w = transform(trans, 1, x, y, z, u, v, w)
        end
    end
    # Return results
    if include_vector
        return x, y, z, u, v, w
    else
        return x, y, z
    end
end


#=
--------------------------------------------------------------------------------
Surface Bounds
--------------------------------------------------------------------------------
=#

function surface_bounds(surf::Surface)
    #=
    Corners of a box that holds everything inside the surface. Sides that are not
    bounded, or not known, are infinite.

    :return: [x, y, z] of the low corner, [x, y, z] of the high corner
    =#
    low = [-Inf, -Inf, -Inf]
    high = [Inf, Inf, Inf]

    # Transformations won't really work for extrema due to rotations...
    if !isempty(surf.trans)
        return low, high
    end

    if surf.type == :px
        high[1] = surf.params[1]
    elseif surf.type == :py
        high[2] = surf.params[1]
    elseif surf.type == :pz
        high[3] = surf.params[1]
    elseif surf.type == :box
        x1, x2, y1, y2, z1, z2 = surf.params
        low = [min(x1, x2), min(y1, y2), min(z1, z2)]
        high = [max(x1, x2), max(y1, y2), max(z1, z2)]
    elseif surf.type == :cylz || surf.type == :cyl
        x0, y0, r = surf.params
        low[1:2] = [x0 - r, y0 - r]
        high[1:2] = [x0 + r, y0 + r]
        if length(surf.params) == 5
            low[3], high[3] = surf.params[4:5]
        end
    end
    return low, high
end


#=
--------------------------------------------------------------------------------
Surface Distance
--------------------------------------------------------------------------------
=#

function solve_quadratic(A::Number, B::Number, C::Number)
    s = sqrt(B^2 - 4*A*C)
    d = 2*A
    return (-B-s)/d, (-B+s)/d
end


function surface_distance(surf::Surface, x, y, z, u, v, w)

    # Do all transformations in reverse order to the coordinates
    for idx = length(surf.trans):-1:1
        transID = surf.trans[idx]
        trans = Trans_Table[transID]
        x, y, z, u, v, w = transform(trans, -1, x, y, z, u, v, w)
    end

    #---------------------------------------------------------------------------
    if surf.type == :inf
        return Inf

    #---------------------------------------------------------------------------
    elseif surf.type == :px
        X = surf.params[1]
        d = (X - x) / u
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == :py
        Y = surf.params[1]
        d = (Y - y) / v
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == :pz
        Z = surf.params[1]
        d = (Z - z) / w
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == :planeEQ
        A, B, C, D = surf.params
        d = -(D + A*x + B*y + C*z) / (A*u + B*v + C*w)
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == :planePts
        x1, y1, z1, x2, y2, z2, x3, y3, z3 = surf.params
        A = y2*z3 - y3*z2 - y1*(z3 - z2) + z1*(y3 - y2)
        B = z2*x3 - z3*x2 - z1*(x3 - x2) + x1*(z3 - z2)
        C = x2*y3 - x3*y2 - x1*(y3 - y2) + y1*(x3 - x2)
        D = -A*x1 - B*x2 - C*x3
        d = -(D + A*x + B*y + C*z) / (A*u + B*v + C*w)
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == :box
        x1, x2, y1, y2, z1, z2 = surf.params
        dx1 = (x1 - x) / u
        dx2 = (x2 - x) / u
        dy1 = (y1 - y) / v
        dy2 = (y2 - y) / v
        dz1 = (z1 - z) / w
        dz2 = (z2 - z) / w
        distances = [dx1, dx2, dy1, dy2, dz1, dz2]
        distances = ifelse.(distances .< 0, Inf, distances)
        return minimum(distances)

    #---------------------------------------------------------------------------
    elseif surf.type == :cylz || surf.type == :cyl
        if length(surf.params) == 3
            x0, y0, r = surf.params
            z0 = -Inf
            z1 = Inf
        elseif length(surf.params) == 5
            x0, y0, r, z0, z1 = surf.params
        end
        dz1 = (z1 - z) / w
        dz0 = (z0 - z) / w
        A = u^2 + v^2
        B = 2 * (u*(x-x0) + v*(y-y0))
        C = (x - x0)^2 + (y - y0)^2 - r^2
        dr1, dr2 = solve_quadratic(A, B, C)
        distances = [dr1, dr2, dz1, dz0]
        distances = ifelse.(distances .< 0, Inf, distances)
        return minimum(distances)
    end

end


#=
--------------------------------------------------------------------------------
Surface Inside
--------------------------------------------------------------------------------
=#

function surface_inside(surf::Surface, x::Number, y::Number, z::Number)
    # Most surfaces have no transformations, and checking first keeps them fast
    if isempty(surf.trans)
        return inside_untransformed(surf, x, y, z)
    end
    return inside_untransformed(surf, undo_transformations(surf.trans, x, y, z)...)
end

function inside_untransformed(surf::Surface, x::Number, y::Number, z::Number)

    #---------------------------------------------------------------------------
    if surf.type == :inf
        return true

    #---------------------------------------------------------------------------
    elseif surf.type == :px
        X = surf.params[1]
        return x <= X

    #---------------------------------------------------------------------------
    elseif surf.type == :py
        Y = surf.params[1]
        return y <= Y

    #---------------------------------------------------------------------------
    elseif surf.type == :pz
        Z = surf.params[1]
        return z <= Z

    #---------------------------------------------------------------------------
    elseif surf.type == :planeEQ
        A, B, C, D = surf.params
        val = A*x + B*y + C*z + D
        return (val <= 0)

    #---------------------------------------------------------------------------
    elseif surf.type == :planePts
        x1, y1, z1, x2, y2, z2, x3, y3, z3 = surf.params
        A = y2*z3 - y3*z2 - y1*(z3 - z2) + z1*(y3 - y2)
        B = z2*x3 - z3*x2 - z1*(x3 - x2) + x1*(z3 - z2)
        C = x2*y3 - x3*y2 - x1*(y3 - y2) + y1*(x3 - x2)
        D = -A*x1 - B*x2 - C*x3
        val = A*x + B*y + C*z + D
        return (val <= 0)

    #---------------------------------------------------------------------------
    elseif surf.type == :box
        x1, x2, y1, y2, z1, z2 = surf.params
        # X bounds
        if (x1 > x2)
            if x > x1
                return false
            elseif x < x2
                return false
            end
        else
            if x < x1
                return false
            elseif x > x2
                return false
            end
        end
        # Y bounds
        if (y1 > y2)
            if y > y1
                return false
            elseif y < y2
                return false
            end
        else
            if y < y1
                return false
            elseif y > y2
                return false
            end
        end
        # Z bounds
        if (z1 > z2)
            if z > z1
                return false
            elseif z < z2
                return false
            end
        else
            if z < z1
                return false
            elseif z > z2
                return false
            end
        end
        return true

    #---------------------------------------------------------------------------
    elseif surf.type == :cylz || surf.type == :cyl
        if length(surf.params) == 3
            x0, y0, r = surf.params
            z0 = -Inf
            z1 = Inf
        elseif length(surf.params) == 5
            x0, y0, r, z0, z1 = surf.params
        end
        if z > z1
            return false
        elseif z < z0
            return false
        elseif (x - x0)^2 + (y - y0)^2 > r^2
            return false
        end
        return true
    end

end

#=
--------------------------------------------------------------------------------
End module
--------------------------------------------------------------------------------
=#
end # module