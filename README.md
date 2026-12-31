# NeutronicsFun
Me learning more about neutronics calculations


## Layout
`aaa.jl` holds the problem: materials, energy groups, geometry, mesh and boundary conditions. It loads the modules through `neutronics.jl`.

| File | Contents |
|---|---|
| `ACEReader.jl`, `ENDFReader.jl`, `read_xsdir.jl` | Reading nuclear data files |
| `materials.jl` | Material definitions |
| `group_constants.jl` | Group cross sections of a nuclide |
| `cross_sections.jl` | Group cross sections of a material |
| `geometry.jl` | Surfaces, cells and universes, and finding what is at a point |
| `plotting.jl` | Pictures of the geometry |
| `mesh.jl` | Rectangular mesh |
| `Diffusion.jl` | Diffusion matrices, and `solve_diffusion` |
| `eigen_solver.jl` | Iterative solver for k and the flux |

Energy group boundaries are always listed from high to low, so group 1 is the highest energy.

Tests: `julia test_diffusion.jl` (no nuclear data needed) and `julia runtests.jl` (ENDF reader).
