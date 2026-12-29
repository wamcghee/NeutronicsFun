#=
Tests for ENDFReader.jl

Run with:   julia test/runtests.jl

The tests build a small synthetic ENDF-6 tape in a temporary file, so they
need no downloaded data. The tape has the same layout as a real ENDF/B-VIII.1
neutron file: a tape ID line, an MF=1/MT=451 header, an MF=2 section (which
the reader must skip), several MF=3 sections, and all the SEND/FEND/MEND/TEND
separator lines.
=#

using Test
using Printf

include(joinpath(@__DIR__, "ENDFReader.jl"))
using .ENDFReader
using .ENDFReader: parse_endf_float

# --- Helpers that write numbers the way ENDF does ---------------------------

# 11-character float with the 'E' dropped, e.g. " 1.000000+6", "-2.50000-10".
function endf_float(x::Real)
    x == 0 && return " 0.000000+0"
    s = @sprintf("%.6e", x)
    mant, ex = split(s, 'e')
    e = parse(Int, ex)
    if abs(e) >= 10                          # two-digit exponent: one less digit
        mant = @sprintf("%.5f", parse(Float64, mant))
    end
    return lpad(mant * (e < 0 ? "-" : "+") * string(abs(e)), 11)
end
endf_int(n::Integer) = lpad(string(n), 11)

# Append MAT/MF/MT and a sequence number to 66 characters of data.
tag(data, mat, mf, mt) = rpad(data, 66) * @sprintf("%4d%2d%3d%5d", mat, mf, mt, 0)

# Pack values six per line (as ENDF does) into tagged lines.
function packed(values, mat, mf, mt)
    lines = String[]
    for chunk in Iterators.partition(values, 6)
        push!(lines, tag(join(chunk), mat, mf, mt))
    end
    return lines
end

cont(c1, c2, l1, l2, n1, n2, mat, mf, mt) =
    tag(endf_float(c1) * endf_float(c2) * join(endf_int.((l1, l2, n1, n2))), mat, mf, mt)

# One MF=3 section: HEAD, TAB1, then SEND.
function mf3_section(mat, mt, za, awr, qm, qi, nbt, ints, E, sigma)
    lines = [cont(za, awr, 0, 0, 0, 0, mat, 3, mt),
             cont(qm, qi, 0, 0, length(nbt), length(E), mat, 3, mt)]
    append!(lines, packed([endf_int(v) for p in zip(nbt, ints) for v in p], mat, 3, mt))
    append!(lines, packed([endf_float(v) for p in zip(E, sigma) for v in p], mat, 3, mt))
    push!(lines, cont(0, 0, 0, 0, 0, 0, mat, 3, 0))      # SEND
    return lines
end

# --- Build the synthetic tape ------------------------------------------------

const MAT = 2631
const ZA, AWR = 26056.0, 55.45443

# Total: 7 points, two interpolation regions (log-log up to point 3, then lin-lin).
E_tot  = [1.0e-5, 1.0, 1.0e3, 1.0e5, 1.0e6, 1.0e7, 2.0e7]
xs_tot = [100.0, 20.0, 10.0, 5.0, 3.0, 2.5, 2.0]

# Capture: log-log over the whole range.
E_cap  = [1.0e-5, 0.0253, 1.0e6, 2.0e7]
xs_cap = [26.0, 2.59, 1.0e-3, 1.0e-4]

# (n,2n): a threshold reaction with a discontinuity (repeated energy).
E_2n  = [1.13e7, 1.5e7, 1.5e7, 2.0e7]
xs_2n = [0.0, 0.3, 0.4, 0.5]

lines = String[]
push!(lines, rpad(" Synthetic ENDF-6 tape for ENDFReader tests", 66) * "   1 0  0    0")  # TPID
# MF=1/MT=451: the four CONT records the reader looks at, then one text line.
push!(lines, cont(ZA, AWR, 1, 0, 0, 0, MAT, 1, 451))           # LRP = 1
push!(lines, cont(0, 0, 0, 0, 0, 6, MAT, 1, 451))
push!(lines, cont(1, 2.0e7, 0, 0, 10, 1, MAT, 1, 451))
push!(lines, cont(0, 0, 0, 0, 1, 0, MAT, 1, 451))              # TEMP = 0 K
push!(lines, tag(" 26-Fe- 56 synthetic test material", MAT, 1, 451))
push!(lines, cont(0, 0, 0, 0, 0, 0, MAT, 1, 0))                # SEND
push!(lines, cont(0, 0, 0, 0, 0, 0, MAT, 0, 0))                # FEND
# A dummy MF=2 section the reader must ignore.
push!(lines, cont(ZA, AWR, 0, 0, 1, 0, MAT, 2, 151))
push!(lines, cont(0, 0, 0, 0, 0, 0, MAT, 2, 0))
push!(lines, cont(0, 0, 0, 0, 0, 0, MAT, 0, 0))
# MF=3.
append!(lines, mf3_section(MAT, 1,   ZA, AWR, 0.0, 0.0,      [3, 7], [5, 2], E_tot, xs_tot))
append!(lines, mf3_section(MAT, 16,  ZA, AWR, -1.1e7, -1.1e7, [2, 4], [2, 2], E_2n, xs_2n))
append!(lines, mf3_section(MAT, 102, ZA, AWR, 7.6e6, 7.6e6,   [4],    [5],    E_cap, xs_cap))
push!(lines, cont(0, 0, 0, 0, 0, 0, MAT, 0, 0))                # FEND
push!(lines, cont(0, 0, 0, 0, 0, 0, 0, 0, 0))                  # MEND
push!(lines, cont(0, 0, 0, 0, 0, 0, -1, 0, 0))                 # TEND

tape = tempname() * ".endf"
write(tape, join(lines, "\n") * "\n")

# Same tape with Windows line endings and trailing blanks trimmed.
tape_crlf = tempname() * ".endf"
write(tape_crlf, join(rstrip.(lines), "\r\n") * "\r\n")

# --- Tests -------------------------------------------------------------------

@testset "ENDFReader" begin

    @testset "number parsing" begin
        @test parse_endf_float(" 1.234567+5") == 1.234567e5
        @test parse_endf_float("-2.50000-10") == -2.5e-10
        @test parse_endf_float(" 1.0E+05   ") == 1.0e5
        @test parse_endf_float(" 1.0D+05   ") == 1.0e5
        @test parse_endf_float("           ") == 0.0
        @test parse_endf_float(" 2.530000-2") == 0.0253
        @test parse_endf_float("-7.000000+0") == -7.0
        @test parse_endf_float("  123.4567 ") == 123.4567
    end

    for path in (tape, tape_crlf)
        mats = read_endf(path)
        @test length(mats) == 1
        m = mats[1]

        @testset "header ($(basename(path)))" begin
            @test m.mat == MAT
            @test m.ZA == ZA
            @test m.AWR ≈ AWR
            @test m.temperature == 0.0
            @test m.has_resonance_parameters
            @test sort(collect(keys(m.reactions))) == [1, 16, 102]
        end

        @testset "arrays ($(basename(path)))" begin
            E, s = xs_arrays(m, 1)
            @test E == E_tot
            @test s == xs_tot
            @test m.reactions[1].breakpoints == [3, 7]
            @test m.reactions[1].interpolation == [5, 2]

            E, s = xs_arrays(m, 16)
            @test E == E_2n && s == xs_2n
            @test m.reactions[16].QI == -1.1e7

            E, s = xs_arrays(m, 102)
            @test E == E_cap && s ≈ xs_cap
            @test_throws KeyError xs_arrays(m, 18)
        end
    end

    m = read_endf(tape)[1]

    @testset "interpolation" begin
        tot = m.reactions[1]
        # Exactly on tabulated points.
        @test interpolate_xs(tot, 1.0) ≈ 20.0
        @test interpolate_xs(tot, 2.0e7) ≈ 2.0
        # Region 1 (log-log) between 1 and 1000 eV: sigma = 20 * E^(-0.1003...)
        expected = 20.0 * exp(log(10 / 20) * log(31.6227766) / log(1000))
        @test interpolate_xs(tot, 31.6227766) ≈ expected
        # Region 2 (lin-lin) between 1e6 and 1e7 eV.
        @test interpolate_xs(tot, 5.5e6) ≈ 2.75
        # Outside the table.
        @test interpolate_xs(tot, 3.0e7) == 0.0

        n2n = m.reactions[16]
        @test interpolate_xs(n2n, 1.0e7) == 0.0             # below threshold
        @test interpolate_xs(n2n, 1.5e7) ≈ 0.4              # discontinuity: upper value
        @test interpolate_xs(n2n, 1.75e7) ≈ 0.45

        cap = m.reactions[102]
        # 1/v check: log-log between 1e-5 and 0.0253 eV.
        @test interpolate_xs(cap, [1.0e-5, 0.0253]) ≈ [26.0, 2.59]
    end

    @testset "reaction filter and listing" begin
        only_cap = read_endf(tape; mts = [102])[1]
        @test collect(keys(only_cap.reactions)) == [102]
        @test reaction_name(102) == "(n,gamma) capture"
        @test reaction_name(55) == "(n,n') level 5"
        out = sprint(list_reactions, m)
        @test occursin("(n,2n)", out) && occursin("LRP=1", out)
    end
end
