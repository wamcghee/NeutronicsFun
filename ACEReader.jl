#=
ACEReader.jl
============

Read continuous-energy neutron cross sections from ACE files (for example
LANL's Lib81, https://nucleardata.lanl.gov/ace/lib81/) and return them as
plain Julia arrays.

Quick start
-----------
    include("ACEReader.jl")
    using .ACEReader

    tables = read_ace("path/to/ace_file")     # one entry per table in the file
    u235   = tables[1]

    list_reactions(u235)                      # print what is in the table
    E, sigma = xs_arrays(u235, 102)           # MT=102 is (n,gamma)
    interpolate_xs(u235.reactions[18], 1.0e6) # fission at 1 MeV

Run as a script to print a summary:

    julia ACEReader.jl path/to/ace_file

Units
-----
Energies are in eV and cross sections in barns, the same as ENDFReader.jl.
ACE files store energies in MeV, and this reader converts them. The untouched
file contents are kept in `table.xss`, and those are still in MeV.
Exception: heating (MT=301) and damage energy (MT=444) are not cross sections.
Their `sigma` values are returned as stored, in MeV-barns.

What it reads
-------------
* The header, in both the legacy and the 2.0.x layout.
* Total, disappearance and elastic cross sections, and average heating numbers.
* The cross section of every reaction listed in the table.

What it does not read
---------------------
Angular and energy distributions, nu-bar, photon and charged-particle
production, and unresolved-resonance probability tables. Their raw numbers are
in `table.xss`, and `table.jxs` says where each block starts.
`has_probability_tables` is true when a table has probability tables: the cross
sections returned here are then averages in the unresolved range, with no
self-shielding.

Only ASCII ("Type 1") files work. Unpack .tgz/.zip/.gz files first.
Other ACE classes (thermal S(a,b) "t", photoatomic "p", dosimetry "y", ...)
are laid out differently and are skipped with a warning.

Using this together with ENDFReader.jl
--------------------------------------
Both modules export functions with the same names, so bring them in with
`import` and write the module name:

    import .ACEReader, .ENDFReader
    ACEReader.xs_arrays(ace, 102)
    ENDFReader.xs_arrays(endf, 102)

Format reference
----------------
"A Compact ENDF (ACE) Format Specification", J. L. Conlin (ed.), LANL,
https://github.com/NuclearData/ACEFormat
Block names in the comments below (ESZ, MTR, LSIG, ...) are from that document.

This file has no dependencies beyond Julia's standard library.
=#

module ACEReader

using Printf

export ACETable, CrossSection,
       read_ace, xs_arrays, interpolate_xs, list_reactions, reaction_name, group_xs


const EV_PER_MEV = 1.0e6
const BOLTZMANN_MEV_PER_K = 8.617333262e-11    # CODATA 2018

# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

"""
    CrossSection

One reaction cross section. ACE cross sections are always interpolated
linearly in energy and cross section.

Fields
- `mt`     : ENDF reaction number (1 = total, 2 = elastic, 102 = capture, ...)
- `energy` : incident neutron energies in eV
- `sigma`  : cross section in barns at each energy
- `Q`      : reaction Q value in eV (NaN where the file gives none)
"""
struct CrossSection
    mt::Int
    energy::Vector{Float64}
    sigma::Vector{Float64}
    Q::Float64
end

"""
    ACETable

One continuous-energy neutron table.

Fields
- `zaid`        : table identifier, e.g. "92235.10c"
- `ZA`          : 1000*Z + A from the file. In Lib81 this can be the same for
                  a ground and an excited state (both Am-242 tables give 95242),
                  so use `zaid` to tell them apart
- `AWR`         : mass of the nucleus in units of the neutron mass
- `temperature` : temperature in K
- `date`        : processing date, as written in the file
- `comments`    : descriptive header lines
- `energy`      : the table's full energy grid, in eV
- `heating`     : average heating number at each grid energy, in eV per collision
- `has_probability_tables` : true if unresolved-resonance tables are present
- `reactions`   : MT number => CrossSection
- `nxs`, `jxs`, `xss` : the raw ACE arrays, unconverted (energies in MeV)
"""
struct ACETable
    zaid::String
    ZA::Int
    AWR::Float64
    temperature::Float64
    date::String
    comments::Vector{String}
    energy::Vector{Float64}
    heating::Vector{Float64}
    has_probability_tables::Bool
    reactions::Dict{Int,CrossSection}
    nxs::Vector{Int}
    jxs::Vector{Int}
    xss::Vector{Float64}
end

function Base.show(io::IO, t::ACETable)
    @printf(io, "ACETable(%s, T=%.2f K, %d energies, %d reactions)",
            t.zaid, t.temperature, length(t.energy), length(t.reactions))
end

function Base.show(io::IO, x::CrossSection)
    print(io, "CrossSection(MT=$(x.mt) $(reaction_name(x.mt)), $(length(x.energy)) points)")
end

# ---------------------------------------------------------------------------
# Reaction names
# ---------------------------------------------------------------------------

# Common MT numbers, from ENDF-102 Appendix B. Not exhaustive: anything
# missing is reported as "MT=<number>". Add entries here as needed.
const REACTION_NAMES = Dict{Int,String}(
    1   => "total",
    2   => "elastic",
    3   => "nonelastic",
    4   => "(n,n') total inelastic",
    5   => "(n,anything)",
    11  => "(n,2nd)",
    16  => "(n,2n)",
    17  => "(n,3n)",
    18  => "fission (total)",
    19  => "(n,f) first chance",
    20  => "(n,nf) second chance",
    21  => "(n,2nf) third chance",
    22  => "(n,n'alpha)",
    23  => "(n,n'3alpha)",
    24  => "(n,2nalpha)",
    25  => "(n,3nalpha)",
    28  => "(n,n'p)",
    29  => "(n,n'2alpha)",
    30  => "(n,2n2alpha)",
    32  => "(n,n'd)",
    33  => "(n,n't)",
    34  => "(n,n'He3)",
    35  => "(n,n'd2alpha)",
    36  => "(n,n't2alpha)",
    37  => "(n,4n)",
    38  => "(n,3nf) fourth chance",
    41  => "(n,2np)",
    42  => "(n,3np)",
    44  => "(n,n'2p)",
    45  => "(n,n'palpha)",
    91  => "(n,n') continuum",
    101 => "disappearance",
    102 => "(n,gamma) capture",
    103 => "(n,p)",
    104 => "(n,d)",
    105 => "(n,t)",
    106 => "(n,He3)",
    107 => "(n,alpha)",
    108 => "(n,2alpha)",
    109 => "(n,3alpha)",
    111 => "(n,2p)",
    112 => "(n,palpha)",
    113 => "(n,t2alpha)",
    114 => "(n,d2alpha)",
    115 => "(n,pd)",
    116 => "(n,pt)",
    117 => "(n,dalpha)",
    203 => "proton production",
    204 => "deuteron production",
    205 => "triton production",
    206 => "He3 production",
    207 => "alpha production",
    301 => "heating (KERMA)",
    444 => "damage energy",
    649 => "(n,p) continuum",
    699 => "(n,d) continuum",
    749 => "(n,t) continuum",
    799 => "(n,He3) continuum",
    849 => "(n,alpha) continuum",
    891 => "(n,2n) continuum",
)

# Blocks of MT numbers that count the levels of the residual nucleus:
# (MT range, reaction, MT number of level 0).
const LEVEL_RANGES = (
    (51:90,   "(n,n')",    50),
    (600:648, "(n,p)",    600),
    (650:698, "(n,d)",    650),
    (700:748, "(n,t)",    700),
    (750:798, "(n,He3)",  750),
    (800:848, "(n,alpha)", 800),
    (875:890, "(n,2n)",   875),
)

"""
    reaction_name(mt) -> String

A human-readable name for an MT number.
"""
function reaction_name(mt::Integer)
    haskey(REACTION_NAMES, mt) && return REACTION_NAMES[mt]
    for (range, name, level0) in LEVEL_RANGES
        mt in range && return "$name level $(mt - level0)"
    end
    return "MT=$mt"
end

# ---------------------------------------------------------------------------
# Low-level parsing
# ---------------------------------------------------------------------------
#
# After the header text, an ACE table is three fixed-width arrays:
#
#   (IZ, AW) pairs   4 lines of 4(I7,F11.0)  not used for neutron tables
#   NXS(16)          2 lines of 8I9          sizes
#   JXS(32)          4 lines of 8I9          start index of each block in XSS
#   XSS(NXS(1))      4E20.0 per line         all the data
#
# Fields are cut by column, not split at spaces, because Fortran lets
# neighbouring numbers touch. JXS indices start at 1, as Julia's do.

"""
    parse_fortran_float(s) -> Float64

Parse a Fortran-written number. Fortran drops the 'E' when the exponent needs
three digits, so "1.23456-101" means 1.23456e-101. Blank means zero.
"""
function parse_fortran_float(s::AbstractString)
    x = tryparse(Float64, s)               # the usual case, and the fast one
    x === nothing || return x

    t = strip(s)
    isempty(t) && return 0.0
    t = replace(t, r"[dD]" => "e")
    # A sign straight after a digit or '.' starts an exponent without its 'E'.
    t = replace(t, r"(?<=[0-9.])([+-])" => s"e\1")
    return parse(Float64, t)
end

parse_fortran_int(s::AbstractString) = all(isspace, s) ? 0 : parse(Int, s)

"""
    read_array(io, parser, count, per_line, width) -> Vector

Read `count` numbers written `per_line` to a line in columns `width` wide.
"""
function read_array(io::IO, parser::F, count::Int, per_line::Int, width::Int) where {F}
    values = Vector{typeof(parser("0"))}(undef, count)
    n = 0
    while n < count
        eof(io) && error("file ended after $n of $count values")
        line = readline(io)
        for j in 1:min(per_line, count - n)
            first = (j - 1) * width + 1
            first > ncodeunits(line) && error("short line after $n of $count values: \"$line\"")
            last = min(j * width, ncodeunits(line))
            n += 1
            values[n] = parser(SubString(line, first, last))
        end
    end
    return values
end

"""
    read_opening(io, line1) -> NamedTuple

Read the text at the top of a table, whose first line is `line1`.

Legacy layout:   line 1  ZAID, AWR, kT, date
                 line 2  description
2.0.x layout:    line 1  version, ZAID, source
                 line 2  AWR, kT, date, number of comment lines N
                 then N comment lines, which often hold a legacy header
"""
function read_opening(io::IO, line1::AbstractString)
    words = split(line1)

    if occursin(r"^\d+\.\d+\.\d+$", words[1])           # a version such as 2.0.1
        length(words) >= 2 || error("no table identifier in \"$line1\"")
        zaid  = words[2]
        words = split(readline(io))
        length(words) >= 3 || error("incomplete 2.0.x header")
        AWR, kT  = parse_fortran_float.(words[1:2])
        date     = length(words) >= 4 ? words[3] : ""
        comments = [String(rstrip(readline(io))) for _ in 1:parse(Int, words[end])]
    else
        length(words) >= 3 || error("not an ACE header: \"$line1\"")
        zaid     = words[1]
        AWR, kT  = parse_fortran_float.(words[2:3])
        date     = length(words) >= 4 ? words[4] : ""
        comments = [String(rstrip(readline(io)))]
    end
    return (; zaid = String(zaid), AWR, kT, date = String(date), comments)
end

# ---------------------------------------------------------------------------
# Extracting cross sections from the XSS array
# ---------------------------------------------------------------------------

# `count` consecutive XSS values starting at `start`.
function block(xss::Vector{Float64}, start::Int, count::Int)
    checkbounds(Bool, xss, start:start+count-1) ||
        error("block at $start with $count values is outside XSS (length $(length(xss)))")
    return xss[start:start+count-1]
end

"""
    read_sigma(xss, start, grid) -> (energy, sigma)

Read one cross section array, as used in the SIG and FIS blocks:

    IE, NE, sigma(1), ..., sigma(NE)

The values belong to grid points IE to IE+NE-1. A threshold reaction has IE > 1.
"""
function read_sigma(xss::Vector{Float64}, start::Int, grid::Vector{Float64})
    IE, NE = Int.(block(xss, start, 2))
    checkbounds(Bool, grid, IE:IE+NE-1) ||
        error("cross section at XSS($start) covers points $IE:$(IE+NE-1) " *
              "of a $(length(grid))-point grid")
    return grid[IE:IE+NE-1], block(xss, start + 2, NE)
end

"""
    read_reactions(nxs, jxs, xss, grid) -> Dict{Int,CrossSection}

Collect every cross section in the table. `grid` is the energy grid in eV.
"""
function read_reactions(nxs, jxs, xss, grid)
    reactions = Dict{Int,CrossSection}()
    NES = length(grid)

    # ESZ block: five arrays of length NES, in the order energy, total,
    # disappearance, elastic, heating. These three are not in the MTR list.
    for (position, mt, Q) in ((1, 1, NaN), (2, 101, NaN), (3, 2, 0.0))
        sigma = block(xss, jxs[1] + position * NES, NES)
        reactions[mt] = CrossSection(mt, copy(grid), sigma, Q)
    end

    # All other reactions. MTR, LQR and LSIG are parallel lists with one entry
    # per reaction: its MT number, its Q value (MeV), and where its cross
    # section starts, counted from the start of the SIG block.
    NTR = nxs[4]
    if NTR > 0
        MT   = Int.(block(xss, jxs[3], NTR))
        Q    = block(xss, jxs[4], NTR)
        LOCA = Int.(block(xss, jxs[6], NTR))
        for i in 1:NTR
            energy, sigma = read_sigma(xss, jxs[7] + LOCA[i] - 1, grid)
            reactions[MT[i]] = CrossSection(MT[i], energy, sigma, Q[i] * EV_PER_MEV)
        end
    end

    # FIS block: total fission. Tables that list first-, second-, ... chance
    # fission (MT=19, 20, 21, 38) separately give the total here, not as MT=18.
    if jxs[21] > 0 && !haskey(reactions, 18)
        energy, sigma = read_sigma(xss, jxs[21], grid)
        reactions[18] = CrossSection(18, energy, sigma, NaN)
    end
    return reactions
end

# ---------------------------------------------------------------------------
# File reader
# ---------------------------------------------------------------------------

"""
    read_ace(path) -> Vector{ACETable}

Read every continuous-energy neutron table in the ACE file at `path`. Most
files hold one table, but several tables can be joined in one file.
"""
function read_ace(path::AbstractString)
    isfile(path) || throw(ArgumentError("No such file: $path"))
    tables = ACETable[]
    skipped = String[]

    open(path) do io
        while !eof(io)
            line = readline(io)
            all(isspace, line) && continue              # blank lines between tables
            isvalid(line) && !occursin('\0', line) || error(
                "$path is not a text file. Unpack it first if it is compressed; " *
                "binary (Type 2) ACE files are not supported.")

            zaid = "(header)"                           # for the error message
            try
                opening = read_opening(io, line)
                zaid = opening.zaid
                for _ in 1:4                            # (IZ, AW) pairs
                    readline(io)
                end
                nxs = read_array(io, parse_fortran_int, 16, 8, 9)
                jxs = read_array(io, parse_fortran_int, 32, 8, 9)
                xss = read_array(io, parse_fortran_float, nxs[1], 4, 20)

                # The last letter of the ZAID is the class of data. "c" is
                # continuous-energy neutron (".10c", or ".710nc" in 2.0.x).
                if endswith(zaid, 'c')
                    push!(tables, build_table(opening, nxs, jxs, xss))
                else
                    push!(skipped, zaid)
                end
            catch err
                err isa InterruptException && rethrow()
                error("Failed to read table $zaid in $path: $(sprint(showerror, err))")
            end
        end
    end

    isempty(skipped) || @warn "Skipped tables that are not continuous-energy neutron data" path skipped
    isempty(tables) && @warn "No continuous-energy neutron tables found" path
    return tables
end

function build_table(opening, nxs, jxs, xss)
    NES  = nxs[3]
    grid = block(xss, jxs[1], NES) .* EV_PER_MEV
    issorted(grid) || error("the energy grid is not in ascending order")

    return ACETable(
        opening.zaid,
        nxs[2],
        opening.AWR,
        opening.kT / BOLTZMANN_MEV_PER_K,               # the file gives kT in MeV
        opening.date,
        opening.comments,
        grid,
        block(xss, jxs[1] + 4 * NES, NES) .* EV_PER_MEV,
        jxs[23] > 0,
        read_reactions(nxs, jxs, xss, grid),
        nxs, jxs, xss)
end

# ---------------------------------------------------------------------------
# Convenience functions
# ---------------------------------------------------------------------------

"""
    xs_arrays(table, mt) -> (energy, sigma)

The energy (eV) and cross section (barns) arrays for reaction `mt`. A threshold
reaction starts at its threshold, so its arrays are shorter than `table.energy`.
"""
function xs_arrays(t::ACETable, mt::Integer)
    if !haskey(t.reactions, mt)
        available = join(sort!(collect(keys(t.reactions))), ", ")
        throw(ArgumentError("MT=$mt is not in $(t.zaid). Available: $available"))
    end
    x = t.reactions[mt]
    return x.energy, x.sigma
end

"""
    interpolate_xs(xs, E) -> Float64

The cross section at energy `E` (eV), by linear interpolation. Returns 0.0
outside the tabulated range (below the threshold or above the last point).
"""
function interpolate_xs(xs::CrossSection, E::Real)
    x, y = xs.energy, xs.sigma
    (isempty(x) || E < x[1] || E > x[end]) && return 0.0
    k = searchsortedlast(x, E)                          # x[k] <= E < x[k+1]
    k == length(x) && return y[end]
    return y[k] + (y[k+1] - y[k]) * (E - x[k]) / (x[k+1] - x[k])
end

"""
    interpolate_xs(xs, energies::AbstractVector) -> Vector{Float64}

Evaluate the cross section at many energies, e.g. on a common grid.
"""
interpolate_xs(xs::CrossSection, energies::AbstractVector) =
    [interpolate_xs(xs, E) for E in energies]

"""
    list_reactions([io,] table)

Print the reactions in a table: MT, name, number of points, energy range and
Q value.
"""
function list_reactions(io::IO, t::ACETable)
    println(io, t)
    @printf(io, "  %5s  %-24s %8s  %12s  %12s  %12s\n",
            "MT", "reaction", "points", "Emin (eV)", "Emax (eV)", "Q (eV)")
    for mt in sort!(collect(keys(t.reactions)))
        x = t.reactions[mt]
        Emin, Emax = isempty(x.energy) ? (NaN, NaN) : (x.energy[1], x.energy[end])
        @printf(io, "  %5d  %-24s %8d  %12.5e  %12.5e  %12.5e\n",
                mt, reaction_name(mt), length(x.energy), Emin, Emax, x.Q)
    end
end
list_reactions(t::ACETable) = list_reactions(stdout, t)


"""
    group_xs(xs, E_grid) -> Vector{Float64}

Returns group microscopic cross sections for an energy grid. `E_grid` is in
descending order, so the first group is the highest energy.
"""
function group_xs(xs::CrossSection, E_grid)
    x, y = xs.energy, xs.sigma
    log_normalized = log.(x[3:end]./x[1:end-2])/2
    pushfirst!(log_normalized, log(x[2]/x[1]))
    push!(log_normalized, log(x[end]/x[end-1]))
    yx = y .* log_normalized
    issorted(E_grid, rev = true) || throw(ArgumentError("E_grid must be descending"))
    i_bound = searchsortedfirst.(Ref(x), E_grid)
    yx_sums = sum.(yx[i_bound[i+1] : i_bound[i]] for i = 1:length(E_grid)-1)
    return yx_sums ./ log.(E_grid[1:end-1] ./ E_grid[2:end])
end




end # module ACEReader

# ---------------------------------------------------------------------------
# Command-line use:  julia ACEReader.jl FILE [FILE2 ...]
# ---------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        println("usage: julia ACEReader.jl FILE [FILE2 ...]")
        exit(1)
    end
    for path in ARGS
        println("== ", path)
        foreach(ACEReader.list_reactions, ACEReader.read_ace(path))
    end
end
