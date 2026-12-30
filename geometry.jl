module geometry

using ..materials
using PyPlot

export Trans, Trans_Table, define_Trans,
    Surface, Surface_Table, define_Surface,
    Cell, Cell_Table, define_Cell,
    Universe, Universe_Table, define_Universe, ROOT_UNIVERSE,
    get_cell_ID, plot_universe, absolute_position,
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

Trans_Table = Dict()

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
    type::String
    params::Vector{Float64}
    trans::Vector{String}
end

Surface_Table = Dict()

function define_Surface(
    ID::String,
    type::String,
    params::Vector,
    trans::Vector = []
    )
    surf = Surface(type, convert.(Float64, params), trans)
    Surface_Table[ID] = surf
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

Cell_Table = Dict()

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

Universe_Table = Dict()

function define_Universe(
    ID::String,
    cells::Vector,
    trans::Vector
    )
    universe = Universe(cells, trans)
    Universe_Table[ID] = universe
    return universe
end

ROOT_UNIVERSE = "Root"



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
    nesting::Vector{Any} = [])

    # Check that universe exists
    if ~haskey(Universe_Table, uniID)
        throw(ArgumentError("No universe named $uniID is defined.\n $nesting"))
        return nothing
    end

    # Get universe information
    universe = Universe_Table[uniID]

    # Check each cell in the universe
    for cellID in universe.cells
        cell = Cell_Table[cellID]
        inside = true

        # Check inside surfaces
        for surfID in cell.surfs_within
            surf = Surface_Table[surfID]
            if ! surface_inside(surf, x, y, z)
                inside = false
                break
            end
        end
        # Check outside surfaces
        for surfID in cell.surfs_outside
            surf = Surface_Table[surfID]
            if surface_inside(surf, x, y, z)
                inside = false
                break
            end
        end

        # Return the contents of the cell
        if inside
            # Add universe and cell to nesting
            if track_nesting
                push!(nesting, (uniID, cellID))
            end
            # Base case, fill is material
            if cell.fill_type == "material"
                if track_nesting
                    return cell_ID, nesting
                else
                    return cellID
                end
            # Recursive case, fill is another universe
            else
                # Transform coordinates
                new_uni = Universe_Table[cell.fill]
                for idx = length(new_uni.trans):-1:1
                    transID = new_uni.trans[idx]
                    trans = Trans_Table[transID]
                    x, y, z = transform(trans, -1, x, y, z)
                end
                if track_nesting
                    return get_cell_ID(cell.fill, x, y, z, true, nesting)
                else
                    return get_cell_ID(cell.fill, x, y, z)
                end
            end
        end
    end

    # Tell user if a void exists.
    throw(ArgumentError("No cell at position $x, $y, $z in universe $uniID."))
end


#-------------------------------------------------------------------------------

function cross_product(u, v)
    a = u[2]*v[3] - u[3]*v[2]
    b = -u[1]*v[3] + u[3]*v[1]
    c = u[1]*v[2] - u[2]*v[1]
    return [a b c]
end


#-------------------------------------------------------------------------------

function plot_universe(
    uniID::String,
    axis0::Any,
    axis0_pos::Number,
    axis1_min::Number,
    axis1_max::Number,
    axis1_res::Number,
    axis2_min::Number,
    axis2_max::Number,
    axis2_res::Number)

    axis1_grid = collect(axis1_min : (axis1_max - axis1_min) / axis1_res : axis1_max)
    axis2_grid = collect(axis2_min : (axis2_max - axis2_min) / axis2_res : axis2_max)
    image = zeros(Int64, axis2_res, axis1_res, 3)

    if axis0 == "x"
        axis0 = [1 0 0]
        axis1 = [0 1 0]
        axis2 = [0 0 1]
    elseif axis0 == "y"
        axis0 = [0 1 0]
        axis1 = [1 0 0]
        axis2 = [0 0 1]
    elseif axis0 == "z"
        axis0 = [0 0 1]
        axis1 = [1 0 0]
        axis2 = [0 1 0]
    elseif length(axis0) != 3
        throw(ArgumentError("Axis must be string x, y, z, or a vetor of length 3."))
    elseif (axis0.==0) != [1 0 1]
        axis0 = axis0 / (axis0[1]^2 + axis0[2]^2 + axis0[3]^2)^0.5
        axis1 = cross_product(axis0, [0 1 0])
        axis2 = cross_product(axis0, axis1)
    else
        axis0 = axis0 / (axis0[1]^2 + axis0[2]^2 + axis0[3]^2)^0.5
        axis1 = cross_product(axis0, [1 0 0])
        axis2 = cross_product(axis0, axis1)
    end

    for i = 1:axis2_res
        println(i / axis2_res)
        for j = 1:axis1_res
            point = axis0*axis0_pos + axis1*axis1_grid[j] + axis2*axis2_grid[i]
            cell_ID = get_cell_ID(uniID, point[1], point[2], point[3])
            material_ID = Cell_Table[cell_ID].fill
            image[i, j, :] = Material_Table[material_ID].color
        end
    end

    #return image
    imshow(image, extent = [axis1_min, axis1_max, axis2_min, axis2_max])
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

    #---------------------------------------------------------------------------
    if surf.type == "inf"
        xL = -Inf
        yL = -Inf
        zL = -Inf
        xH = Inf
        yH = Inf
        zH = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "px"
        X = params[1]
        xL = X
        yL = -Inf
        zL = -Inf
        xH = X
        yH = Inf
        zH = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "py"
        Y = params[1]
        xL = -Inf
        yL = Y
        zL = -Inf
        xH = Inf
        yH = Y
        zH = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "pz"
        Z = params[1]
        xL = -Inf
        yL = -Inf
        zL = Z
        xH = Inf
        yH = Inf
        zH = Z

    #---------------------------------------------------------------------------
    elseif surf.type == "planeEQ"
        xL = -Inf
        yL = -Inf
        zL = -Inf
        xH = Inf
        yH = Inf
        zH = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "planePts"
        xL = -Inf
        yL = -Inf
        zL = -Inf
        xH = Inf
        yH = Inf
        zH = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "box"
        x1, x2, y1, y2, z1, z2 = surf.params
        x1 = -Inf
        y1 = -Inf
        z1 = -Inf
        x2 = Inf
        y2 = Inf
        z2 = Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "cylz" || surf.type == "cyl"
        if length(surf.params) == 3
            x0, y0, r = surf.params
            z0 = -Inf
            z1 = Inf
        elseif length(surf.params) == 5
            x0, y0, r, z0, z1 = surf.params
        end
        xL = x0 - r
        yL = y0 - r
        zL = z0 - r
        xH = x0 + r
        yH = y0 + r
        zH = z0 + r
    end

    #---------------------------------------------------------------------------
    # Transformations won't realy work for extrema due to rotations...
    return [xL, yL, zL], [xH, yH, zH]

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
    if surf.type == "inf"
        return Inf

    #---------------------------------------------------------------------------
    elseif surf.type == "px"
        X = params[1]
        d = (X - x) / u
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == "py"
        Y = params[1]
        d = (Y - y) / v
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == "pz"
        Z = params[1]
        d = (Z - z) / w
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == "planeEQ"
        A, B, C, D = params
        d = -(D + A*x + B*y + C*z) / (A*u + B*v + C*w)
        if d < 0
            return Inf
        else
            return d
        end

    #---------------------------------------------------------------------------
    elseif surf.type == "planePts"
        x1, y1, z1, x2, y2, z2, x3, y3, z3 = params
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
    elseif surf.type == "box"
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
    elseif surf.type == "cylz" || surf.type == "cyl"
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

    # Do all transformations in reverse order to the coordinates
    for idx = length(surf.trans):-1:1
        transID = surf.trans[idx]
        trans = Trans_Table[transID]
        x, y, z = transform(trans, -1, x, y, z)
    end

    #---------------------------------------------------------------------------
    if surf.type == "inf"
        return true

    #---------------------------------------------------------------------------
    elseif surf.type == "px"
        X = params[1]
        return x <= X

    #---------------------------------------------------------------------------
    elseif surf.type == "py"
        Y = params[1]
        return y <= Y

    #---------------------------------------------------------------------------
    elseif surf.type == "pz"
        Z = params[1]
        return z <= Z

    #---------------------------------------------------------------------------
    elseif surf.type == "planeEQ"
        A, B, C, D = params
        val = A*x + B*y + C*z + D
        return (val <= 0)

    #---------------------------------------------------------------------------
    elseif surf.type == "planePts"
        x1, y1, z1, x2, y2, z2, x3, y3, z3 = params
        A = y2*z3 - y3*z2 - y1*(z3 - z2) + z1*(y3 - y2)
        B = z2*x3 - z3*x2 - z1*(x3 - x2) + x1*(z3 - z2)
        C = x2*y3 - x3*y2 - x1*(y3 - y2) + y1*(x3 - x2)
        D = -A*x1 - B*x2 - C*x3
        val = A*x + B*y + C*z + D
        return (val <= 0)

    #---------------------------------------------------------------------------
    elseif surf.type == "box"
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
    elseif surf.type == "cylz" || surf.type == "cyl"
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