module xsdir_reader

using DelimitedFiles
#isdefined(@__MODULE__, :ACEReader) || include("./ACEReader.jl")
using ..ACEReader

export symbol_to_Z, Z_to_symbol, temp_to_suffix, suffix_to_temp, XSDIR, read_xsdir




#=
Handle elemental symbols
=#

symbol_path = "./atomic_symbols.txt"
symbols = readdlm(symbol_path, '\t', Any, '\n')

symbol_to_Z = Dict{String, Int}(
   symbols[i, 2] => symbols[i, 1] for i = 1:size(symbols)[1]
   )

Z_to_symbol = Dict{Int, String}(
    symbols[i, 1] => symbols[i, 2] for i = 1:size(symbols)[1]
    )

#=
Convert the temperature suffixes for the nuclear data library
=#

temperature_suffix_path = "./temperature_suffix.txt"
temperature_suffix = readdlm(temperature_suffix_path, ' ', Any, '\n')

function temp_to_suffix(T::Number)
    i = findfirst(x -> x == T, temperature_suffix[:,2])
    if isnothing(i)
        throw(ArgumentError("No temperature $T in $temperature_suffix_path."))
    else
        return temperature_suffix[i, 1]
    end
end

function suffix_to_temp(suffix)
    i = findfirst(x -> x == suffix, temperature_suffix[:,1])
    if isnothing(i)
        throw(ArgumentError("""No temperature for "$suffix" in $temperature_suffix_path."""))
    else
        return temperature_suffix[i, 2]
    end
end


#=
Create a structure for holding the cross section directory
=#

struct XSDIR
    ZAID::Vector{String}
    mass::Vector{Float64}
    path::Vector{String}
    T::Vector{Float64}
    Z::Vector{Int}
    A::Vector{Int}
    symbol::Vector{String}
    alias1::Vector{String}
    alias2::Vector{String}
end

function read_xsdir(xs_path::String)
    
    raw_xsdir = readdlm(xs_path, ' ', Any, '\n')

    xsdir_ZAID = String[]
    xsdir_mass = Float64[]
    xsdir_path = String[]
    xsdir_T = Float64[]
    xsdir_Z = Int[]
    xsdir_A = Int[]
    xsdir_symbol = String[]
    xsdir_alias1 = String[]
    xsdir_alias2 = String[]

    for i = 1:size(raw_xsdir)[1]

        push!(xsdir_ZAID, raw_xsdir[i, 1])
        push!(xsdir_mass, raw_xsdir[i, 2])
        push!(xsdir_path, string(join(
            split(xs_path, '/')[1:end-1], '/'), 
            '/', 
            raw_xsdir[i, 3],
            ))

        suffix = raw_xsdir[i, 1][end-2 : end]
        T = suffix_to_temp(suffix)
        push!(xsdir_T, T)

        Z = parse(Int64, raw_xsdir[i, 1][1:end-7])%1000
        push!(xsdir_Z, Z)
        A = parse(Int64, raw_xsdir[i, 1][end-6:end-4])
        push!(xsdir_A, A)
        symb = Z_to_symbol[Z]
        push!(xsdir_symbol, symb)
        push!(xsdir_alias1, string(symb, A))
        push!(xsdir_alias2, string(symb, "-", A))

    end

    return XSDIR(
        xsdir_ZAID,
        xsdir_mass,
        xsdir_path,
        xsdir_T,
        xsdir_Z,
        xsdir_A,
        xsdir_symbol,
        xsdir_alias1,
        xsdir_alias2,
    )
end

end # module