#=
Rectangular mesh
=#

module mesh

export Mesh, cell_widths, cell_centers


struct Mesh
    # Positions of the cell faces along each axis in cm, ascending
    x::Vector{Float64}
    y::Vector{Float64}
    z::Vector{Float64}

    function Mesh(x, y, z)
        for faces in (x, y, z)
            length(faces) > 1 && all(diff(faces) .> 0) ||
                throw(ArgumentError("Mesh faces must be ascending, without repeats."))
        end
        return new(x, y, z)
    end
end

# Number of cells along each axis
Base.size(m::Mesh) = (length(m.x) - 1, length(m.y) - 1, length(m.z) - 1)

# Widths and centers of the cells along each axis, as (x, y, z)
cell_widths(m::Mesh) = diff.((m.x, m.y, m.z))
cell_centers(m::Mesh) = map(faces -> (faces[1:end-1] + faces[2:end]) / 2, (m.x, m.y, m.z))

end # module
