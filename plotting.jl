#=
Pictures of the geometry
=#

module plotting

using ..materials
using ..geometry
using PyPlot

export plot_universe

# Color of anything that is not a defined material, such as "outside"
const NO_COLOR = [255, 255, 255]

material_color(ID) = haskey(Material_Table, ID) ? Material_Table[ID].color : NO_COLOR


function cross_product(u, v)
    a = u[2]*v[3] - u[3]*v[2]
    b = -u[1]*v[3] + u[3]*v[1]
    c = u[1]*v[2] - u[2]*v[1]
    return [a b c]
end


function pixel_centers(low, high, n)
    width = (high - low) / n
    return [low + (i - 0.5)*width for i = 1:n]
end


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
    #=
    Plot a slice through the geometry, colored by material.

    :param uniID: universe to plot
    :param axis0: normal of the slice. "x", "y", "z", or a vector of length 3
    :param axis0_pos: position of the slice along axis0
    :param axis1_min, axis1_max, axis1_res: range and pixels, horizontal axis
    :param axis2_min, axis2_max, axis2_res: range and pixels, vertical axis
    =#
    points1 = pixel_centers(axis1_min, axis1_max, axis1_res)
    points2 = pixel_centers(axis2_min, axis2_max, axis2_res)
    IDs, material = slice_map(uniID, axis0, axis0_pos, points1, points2)
    image = color_image(material_color.(IDs), reshape(material, axis1_res, axis2_res))
    imshow(image, extent = [axis1_min, axis1_max, axis2_min, axis2_max], origin = "lower")
end


function slice_map(uniID, axis0, axis0_pos, points1, points2)
    # Material IDs in the slice, and which one is at each pixel
    if axis0 == "x"
        return material_map(uniID, [axis0_pos], points1, points2)
    elseif axis0 == "y"
        return material_map(uniID, points1, [axis0_pos], points2)
    elseif axis0 == "z"
        return material_map(uniID, points1, points2, [axis0_pos])
    elseif axis0 isa AbstractString || length(axis0) != 3
        throw(ArgumentError("Axis must be string x, y, z, or a vector of length 3."))
    end
    return tilted_slice(uniID, axis0, axis0_pos, points1, points2)
end


function color_image(colors, material)
    # The rows of an image are its vertical axis, which is the second of material
    return [colors[material[j, i]][c]
            for i in axes(material, 2), j in axes(material, 1), c = 1:3]
end


function tilted_slice(uniID, axis0, axis0_pos, points1, points2)
    # A slice that is not along the grid axes has to be searched point by point
    axis0 = reshape(collect(axis0), 1, 3)
    if (axis0.==0) != [1 0 1]
        axis0 = axis0 / (axis0[1]^2 + axis0[2]^2 + axis0[3]^2)^0.5
        axis1 = cross_product(axis0, [0 1 0])
    else
        axis0 = axis0 / (axis0[1]^2 + axis0[2]^2 + axis0[3]^2)^0.5
        axis1 = cross_product(axis0, [1 0 0])
    end
    axis2 = cross_product(axis0, axis1)

    found = [begin
        point = axis0*axis0_pos + axis1*a + axis2*b
        Cell_Table[get_cell_ID(uniID, point[1], point[2], point[3])].fill
    end for a in points1, b in points2]
    IDs = unique(found)
    return IDs, Int.(indexin(found, IDs))
end

end # module
