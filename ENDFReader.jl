#=
ENDFReader.jl
=============

Read neutron cross sections from ENDF-6 formatted files (for example the
ENDF/B-VIII.1 library) and return them as plain Julia arrays.

What it reads
-------------
* File 1, section 451 (MF=1, MT=451): the material header. Used for the
  material number, ZA, atomic weight ratio, temperature and the resonance flag.
* File 3 (MF=3, every MT): tabulated cross sections sigma(E) for each reaction.

Everything else in the file (angular distributions, covariances, ...) is
skipped.

IMPORTANT physics caveat
------------------------
In an evaluated ENDF file the cross sections in the resolved and unresolved
resonance ranges are stored as resonance *parameters* in File 2. In File 3
of such files, the values in that energy range are only a "background"
(often zero), which has to be added to the cross section reconstructed
from the resonance parameters.

This reader does NOT reconstruct resonances. For complete pointwise cross
sections, first run the file through NJOY (RECONR, plus BROADR for a
temperature) to produce a PENDF file. A PENDF file has the same ENDF-6
format, so this reader reads it the same way. The `has_resonance_parameters`
field (the LRP flag) tells you whether a material needs that step.

Quick start
-----------
    include("ENDFReader.jl")
    using .ENDFReader

    materials = read_endf("n-026_Fe_056.endf")     # one entry per MAT on the tape
    fe56 = materials[1]

    E, sigma = xs_arrays(fe56, 102)                # MT=102 is (n,gamma)
    sigma_at_1MeV = interpolate_xs(fe56.reactions[102], 1.0e6)

    list_reactions(fe56)                           # prints a table of what was found

Run as a script to print a summary of a file:

    julia ENDFReader.jl path/to/file.endf

Format reference
----------------
ENDF-6 Formats Manual, BNL-203218-2018-INRE (the "ENDF-102" manual).
The parts this file depends on:
  * Section 0.6  : record types (CONT, LIST, TAB1) and the 80-column line layout
  * Section 1.1  : MF=1/MT=451 header
  * Section 3.2  : MF=3 layout
  * Section 0.5.2: interpolation laws (INT = 1..5)

Units: energies are in eV, cross sections in barns, temperature in kelvin.

This file has no dependencies beyond Julia's standard library.
=#

module ENDFReader

using Printf

export ENDFMaterial, CrossSection,
       read_endf, xs_arrays, interpolate_xs, list_reactions, reaction_name

# ---------------------------------------------------------------------------
# Data types
# ---------------------------------------------------------------------------

"""
    CrossSection

One tabulated reaction cross section from File 3.

Fields
- `mt`            : ENDF reaction number (e.g. 1 = total, 2 = elastic, 102 = capture)
- `energy`        : incident neutron energies in eV (ascending; a repeated energy
                    marks a discontinuity, which ENDF allows)
- `sigma`         : cross section in barns at each energy
- `breakpoints`   : NBT values from the TAB1 record. Interpolation region `i`
                    covers points up to and including index `breakpoints[i]`
- `interpolation` : INT law for each region (1 histogram, 2 lin-lin, 3 lin-log,
                    4 log-lin, 5 log-log)
- `QM`, `QI`      : mass-difference Q value and reaction Q value, in eV
- `LR`            : complex breakup flag (see ENDF-102 section 3.4.4)
"""
struct CrossSection
    mt::Int
    energy::Vector{Float64}
    sigma::Vector{Float64}
    breakpoints::Vector{Int}
    interpolation::Vector{Int}
    QM::Float64
    QI::Float64
    LR::Int
end

"""
    ENDFMaterial

All the data read for one material (one MAT number) on an ENDF tape.

Fields
- `mat`                      : ENDF material number (e.g. 2631 for Fe-56)
- `ZA`                       : 1000*Z + A
- `AWR`                      : mass of the nucleus in units of the neutron mass
- `temperature`              : temperature in K (0.0 for evaluated files)
- `has_resonance_parameters` : true when LRP = 1, meaning File 2 holds resonance
                               parameters that must be added to File 3 (see the
                               caveat at the top of this file)
- `reactions`                : MT number => CrossSection
"""
struct ENDFMaterial
    mat::Int
    ZA::Float64
    AWR::Float64
    temperature::Float64
    has_resonance_parameters::Bool
    reactions::Dict{Int,CrossSection}
end

function Base.show(io::IO, m::ENDFMaterial)
    print(io, "ENDFMaterial(MAT=$(m.mat), ZA=$(Int(m.ZA)), T=$(m.temperature) K, ",
          "$(length(m.reactions)) reactions)")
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
    16  => "(n,2n)",
    17  => "(n,3n)",
    18  => "fission (total)",
    19  => "(n,f) first chance",
    20  => "(n,nf) second chance",
    21  => "(n,2nf) third chance",
    22  => "(n,n'alpha)",
    28  => "(n,n'p)",
    37  => "(n,4n)",
    38  => "(n,3nf) fourth chance",
    51  => "(n,n') 1st level",
    91  => "(n,n') continuum",
    101 => "disappearance",
    102 => "(n,gamma) capture",
    103 => "(n,p)",
    104 => "(n,d)",
    105 => "(n,t)",
    106 => "(n,He3)",
    107 => "(n,alpha)",
    108 => "(n,2alpha)",
    111 => "(n,2p)",
    201 => "neutron production",
    202 => "gamma production",
    203 => "proton production",
    204 => "deuteron production",
    205 => "triton production",
    206 => "He3 production",
    207 => "alpha production",
    301 => "heating (KERMA)",
    444 => "damage energy",
    600 => "(n,p) ground state",
    649 => "(n,p) continuum",
    800 => "(n,alpha) ground state",
    849 => "(n,alpha) continuum",
)

"""
    reaction_name(mt) -> String

A human-readable name for an MT number. Levels MT=51..90 are named
"(n,n') level k".
"""
function reaction_name(mt::Integer)
    haskey(REACTION_NAMES, mt) && return REACTION_NAMES[mt]
    if 52 <= mt <= 90
        return "(n,n') level $(mt - 50)"
    end
    return "MT=$mt"
end

# ---------------------------------------------------------------------------
# Low-level parsing of the 80-column ENDF line
# ---------------------------------------------------------------------------
#
# Every ENDF line has this layout (1-based columns):
#
#   1-66  six data fields of 11 characters each
#   67-70 MAT  material number
#   71-72 MF   file number
#   73-75 MT   section number
#   76-80 NS   line sequence number (optional, ignored here)

const FIELD_WIDTH = 11

"""
    parse_endf_float(s) -> Float64

Parse one 11-character ENDF number. ENDF often leaves out the 'E' of the
exponent to save space, so all of these are valid:

    " 1.234567+5"  ->  1.234567e5
    "-2.5000-10"   -> -2.5e-10
    " 1.0E+05"     ->  1.0e5
    "           "  ->  0.0   (a blank field means zero)
"""
function parse_endf_float(s::AbstractString)
    t = replace(strip(s), ' ' => "")
    isempty(t) && return 0.0

    # Already in a form Julia understands (has an E or D exponent marker).
    if occursin(r"[eEdD]", t)
        return parse(Float64, replace(t, r"[dD]" => "e"))
    end

    # Look for a sign after the first character: that sign starts the
    # exponent. Insert the missing 'e' in front of it.
    for i in 2:lastindex(t)
        if t[i] == '+' || t[i] == '-'
            return parse(Float64, t[1:i-1] * "e" * t[i:end])
        end
    end
    return parse(Float64, t)
end

"""
    parse_endf_int(s) -> Int

Parse an integer field. Blank means zero.
"""
function parse_endf_int(s::AbstractString)
    t = strip(s)
    return isempty(t) ? 0 : parse(Int, t)
end

# The i-th 11-character data field of a line (i = 1..6).
field(line::AbstractString, i::Integer) =
    line[(i-1)*FIELD_WIDTH+1 : i*FIELD_WIDTH]

# Control numbers MAT, MF, MT from columns 67-75.
mat_of(line) = parse_endf_int(line[67:70])
mf_of(line)  = parse_endf_int(line[71:72])
mt_of(line)  = parse_endf_int(line[73:75])

"""
    read_cont(line) -> (C1, C2, L1, L2, N1, N2)

A CONT record: two floats followed by four integers. HEAD records have the
same layout.
"""
function read_cont(line::AbstractString)
    return (parse_endf_float(field(line, 1)),
            parse_endf_float(field(line, 2)),
            parse_endf_int(field(line, 3)),
            parse_endf_int(field(line, 4)),
            parse_endf_int(field(line, 5)),
            parse_endf_int(field(line, 6)))
end

"""
    read_numbers(lines, start, count, parser) -> (values, next_line_index)

Read `count` numbers packed six per line, starting at `lines[start]`.
Returns the values and the index of the first line after them.
"""
function read_numbers(lines::Vector{String}, start::Int, count::Int, parser)
    values = Vector{typeof(parser("0"))}(undef, count)
    n = 0
    i = start
    while n < count
        line = lines[i]
        for j in 1:6
            n == count && break
            n += 1
            values[n] = parser(field(line, j))
        end
        i += 1
    end
    return values, i
end

"""
    read_tab1(lines, start) -> (header, breakpoints, interpolation, x, y, next_index)

A TAB1 record: a CONT-like header line (C1, C2, L1, L2, NR, NP), then NR
interpolation pairs (NBT, INT) and NP data pairs (x, y), each packed three
pairs per line.
"""
function read_tab1(lines::Vector{String}, start::Int)
    C1, C2, L1, L2, NR, NP = read_cont(lines[start])

    # Interpolation table: NR pairs stored as 2*NR integers.
    interp_raw, i = read_numbers(lines, start + 1, 2 * NR, parse_endf_int)
    breakpoints   = interp_raw[1:2:end]
    interpolation = interp_raw[2:2:end]

    # Data table: NP pairs stored as 2*NP floats.
    xy, i = read_numbers(lines, i, 2 * NP, parse_endf_float)
    x = xy[1:2:end]
    y = xy[2:2:end]

    return (C1, C2, L1, L2), breakpoints, interpolation, x, y, i
end

# ---------------------------------------------------------------------------
# Section readers
# ---------------------------------------------------------------------------

"""
    read_mf1_mt451(lines) -> NamedTuple

Pull the few header values this reader needs from MF=1/MT=451.
Record layout (ENDF-102 section 1.1):
  line 1: ZA, AWR, LRP, LFI, NLIB, NMOD
  line 2: ELIS, STA, LIS, LISO, 0, NFOR
  line 3: AWI, EMAX, LREL, 0, NSUB, NVER
  line 4: TEMP, 0, LDRV, 0, NWD, NXC
"""
function read_mf1_mt451(lines::Vector{String})
    ZA, AWR, LRP, _, _, _ = read_cont(lines[1])
    temperature = length(lines) >= 4 ? read_cont(lines[4])[1] : 0.0
    return (ZA = ZA, AWR = AWR, LRP = LRP, temperature = temperature)
end

"""
    read_mf3_section(lines) -> CrossSection

Read one MF=3 section. Layout (ENDF-102 section 3.2):
  HEAD: ZA, AWR, 0, 0, 0, 0
  TAB1: QM, QI, 0, LR, NR, NP / interpolation table / (E, sigma) pairs
"""
function read_mf3_section(lines::Vector{String})
    mt = mt_of(lines[1])
    (QM, QI, _, LR), nbt, ints, energy, sigma, _ = read_tab1(lines, 2)
    return CrossSection(mt, energy, sigma, nbt, ints, QM, QI, LR)
end

# ---------------------------------------------------------------------------
# File reader
# ---------------------------------------------------------------------------

"""
    split_sections(path) -> Dict{Int, Dict{Tuple{Int,Int}, Vector{String}}}

Read the file and group its lines by material and section:
`MAT => (MF, MT) => lines`. Separator lines (SEND, FEND, MEND, TEND, where
MT or MF is 0) and the tape ID line are dropped. Every line is padded to
80 columns so that short lines (trailing spaces trimmed) still parse.
"""
function split_sections(path::AbstractString)
    sections = Dict{Int,Dict{Tuple{Int,Int},Vector{String}}}()
    order = Int[]   # MAT numbers in the order they appear on the tape

    for raw in eachline(path)
        line = rpad(rstrip(raw, '\r'), 80)
        mat, mf, mt = mat_of(line), mf_of(line), mt_of(line)

        # mat <= 0 : MEND / TEND records
        # mf == 0  : tape ID line or FEND
        # mt == 0  : SEND
        (mat <= 0 || mf == 0 || mt == 0) && continue

        if !haskey(sections, mat)
            sections[mat] = Dict{Tuple{Int,Int},Vector{String}}()
            push!(order, mat)
        end
        push!(get!(sections[mat], (mf, mt), String[]), line)
    end
    return sections, order
end

"""
    read_endf(path; mts = nothing) -> Vector{ENDFMaterial}

Read every material on the ENDF tape at `path` and return their File 3
cross sections. Most ENDF/B-VIII.1 neutron files hold one material; a
PENDF file from NJOY can hold several (one per temperature).

Pass `mts` (e.g. `mts = [1, 2, 102]`) to read only those reactions.
"""
function read_endf(path::AbstractString; mts = nothing)
    isfile(path) || throw(ArgumentError("No such file: $path"))
    sections, order = split_sections(path)

    materials = ENDFMaterial[]
    for mat in order
        secs = sections[mat]

        # Header (optional: a stripped-down file might only contain MF=3).
        header = haskey(secs, (1, 451)) ? read_mf1_mt451(secs[(1, 451)]) :
                                           (ZA = 0.0, AWR = 0.0, LRP = 0, temperature = 0.0)

        reactions = Dict{Int,CrossSection}()
        for ((mf, mt), lines) in secs
            mf == 3 || continue
            mts === nothing || mt in mts || continue
            try
                reactions[mt] = read_mf3_section(lines)
            catch err
                # Name the section so a bad line is easy to find in the file.
                error("Failed to read MAT=$mat MF=3 MT=$mt in $path: $err")
            end
        end

        # Fall back to the MF=3 HEAD record if MF=1 was missing.
        ZA, AWR = header.ZA, header.AWR
        if ZA == 0.0
            for ((mf, _), lines) in secs
                if mf == 3
                    ZA, AWR = read_cont(lines[1])[1:2]
                    break
                end
            end
        end

        push!(materials, ENDFMaterial(mat, ZA, AWR, header.temperature,
                                      header.LRP == 1, reactions))
    end

    isempty(materials) && @warn "No materials found in $path. Is it an ENDF-6 file?"
    return materials
end

# ---------------------------------------------------------------------------
# Convenience functions
# ---------------------------------------------------------------------------

"""
    xs_arrays(material, mt) -> (energy, sigma)

The energy (eV) and cross section (barns) arrays for reaction `mt`.
Throws a KeyError naming the available MTs if the reaction is not present.
"""
function xs_arrays(m::ENDFMaterial, mt::Integer)
    if !haskey(m.reactions, mt)
        available = join(sort!(collect(keys(m.reactions))), ", ")
        throw(KeyError("MT=$mt not in MAT=$(m.mat). Available: $available"))
    end
    x = m.reactions[mt]
    return x.energy, x.sigma
end

"""
    interpolate_xs(xs, E) -> Float64

Evaluate a cross section at energy `E` (eV) using the interpolation law the
evaluator specified for that energy range. Returns 0.0 outside the tabulated
range (below the threshold or above the last point).

Interpolation laws (ENDF-102 section 0.5.2):
  1  histogram: y is constant at the left value
  2  linear-linear
  3  y linear in ln(x)
  4  ln(y) linear in x
  5  log-log
"""
function interpolate_xs(xs::CrossSection, E::Real)
    x, y = xs.energy, xs.sigma
    (E < x[1] || E > x[end]) && return 0.0
    E == x[end] && return y[end]

    # Find k with x[k] <= E < x[k+1]. At a discontinuity (repeated x) this
    # picks the right-hand (upper) value, which is the usual convention.
    k = searchsortedlast(x, E)
    k = min(k, length(x) - 1)
    x1, x2, y1, y2 = x[k], x[k+1], y[k], y[k+1]
    x1 == x2 && return y2

    # Region i covers points up to breakpoints[i]; the interval (k, k+1)
    # belongs to the first region whose breakpoint is >= k+1.
    r = searchsortedfirst(xs.breakpoints, k + 1)
    law = xs.interpolation[min(r, length(xs.interpolation))]

    return interpolate(law, E, x1, x2, y1, y2)
end

"""
    interpolate_xs(xs, energies::AbstractVector) -> Vector{Float64}

Evaluate the cross section at many energies, e.g. on a common grid.
"""
interpolate_xs(xs::CrossSection, energies::AbstractVector) =
    [interpolate_xs(xs, E) for E in energies]

# One interpolation step between (x1, y1) and (x2, y2).
function interpolate(law::Integer, x, x1, x2, y1, y2)
    if law == 1                                   # histogram
        return y1
    elseif law == 2                               # lin-lin
        return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    elseif law == 3                               # y linear in ln(x)
        return y1 + (y2 - y1) * log(x / x1) / log(x2 / x1)
    elseif law == 4                               # ln(y) linear in x
        (y1 <= 0 || y2 <= 0) && return interpolate(2, x, x1, x2, y1, y2)
        return y1 * exp(log(y2 / y1) * (x - x1) / (x2 - x1))
    elseif law == 5                               # log-log
        (y1 <= 0 || y2 <= 0) && return interpolate(3, x, x1, x2, y1, y2)
        return y1 * exp(log(y2 / y1) * log(x / x1) / log(x2 / x1))
    else
        # INT = 6 (Coulomb penetrability) is for charged particles, not
        # used for neutron cross sections in File 3.
        error("Interpolation law INT=$law is not supported")
    end
end

"""
    list_reactions([io,] material)

Print a table of the reactions found: MT, name, number of points, energy
range and Q value.
"""
function list_reactions(io::IO, m::ENDFMaterial)
    println(io, m)
    m.has_resonance_parameters && println(io,
        "  Note: LRP=1, resonance parameters in MF=2 are not included in these values.")
    @printf(io, "  %5s  %-26s %8s  %12s  %12s  %12s\n",
            "MT", "reaction", "points", "Emin (eV)", "Emax (eV)", "QI (eV)")
    for mt in sort!(collect(keys(m.reactions)))
        x = m.reactions[mt]
        @printf(io, "  %5d  %-26s %8d  %12.5e  %12.5e  %12.5e\n",
                mt, reaction_name(mt), length(x.energy), x.energy[1], x.energy[end], x.QI)
    end
end
list_reactions(m::ENDFMaterial) = list_reactions(stdout, m)

end # module ENDFReader

# ---------------------------------------------------------------------------
# Command-line use:  julia ENDFReader.jl file1.endf [file2.endf ...]
# ---------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    if isempty(ARGS)
        println("usage: julia ENDFReader.jl FILE.endf [FILE2.endf ...]")
        exit(1)
    end
    for path in ARGS
        println("== ", path)
        for m in ENDFReader.read_endf(path)
            ENDFReader.list_reactions(m)
        end
    end
end
