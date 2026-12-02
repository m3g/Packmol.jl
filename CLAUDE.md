# Packmol.jl Development Guide

## Project Overview

Packmol.jl is a Julia reimplementation of the Fortran [Packmol](https://github.com/m3g/packmol/tree/master/src)
package for generating initial configurations for molecular dynamics simulations.
The goal is to achieve feature parity with the Fortran version while enabling new features,
better maintainability, and leveraging the Julia ecosystem.

The package also includes:
- `packmol(input_file)` / `packmol()` (file dialog): the simple user-facing entry point, running
  the native engine. All paths in an input file (structures, `output`, `restart_from`)
  are relative to its directory. (`run_packmol`, which used to run the Fortran binary, was removed.)
- A **legacy runner** (`run_packmol_legacy`) that wraps the Fortran binary via `Packmol_jll`, a weak
  dependency: the methods live in the `PackmolJLLExt` extension (`ext/`), so it requires
  `using Packmol_jll`. Packmol_jll will be dropped once the native engine replaces it.
- A **command line app** (`packmol`, via `Pkg.Apps`; `src/CLI.jl`) running the native engine.
  Not bundling a GUI toolkit is deliberate (it would dominate the size of a `juliac`-built
  binary): the file dialog (`pick_file`) shells out to OS tools instead.
- **Recipes**: higher-level, parameter-driven system setups (target densities/
  concentrations instead of molecule counts) — solute+solvent, cossolvent, water+ions,
  and membranes today, each solvation recipe with a `pbc` keyword
  (`:cubic`/`:orthorhombic`/`:dodecahedral`/`:octahedral`) selecting the periodic cell
  shape (`Membrane` is always orthorhombic); vesicles and nanotubes are planned. Each
  recipe supports both `write_packmol_input` (generate a `.inp` file) and
  `packmol(recipe; ...)` (build and pack directly, no file left behind).

## Drop-in replacement project (ongoing)

Replacing the Fortran `packmol` executable with a `juliac`-compiled Packmol.jl (feature parity,
CI builds for Linux/macOS/Windows, pip/uvx and standalone distribution) is tracked in
`dev/drop-in-replacement.md`. Read it before working on the CLI, the build or packaging, and
update its task list and session log when you stop.

## Project Structure

Each directory of `src/` has a README describing its files (`src/README.md` is the
overview, with the conventions of the code). The tests mirror the layout (`test/<dir>/<file>.jl`).

```
src/
  Packmol.jl              # The module: dependencies, exports, includes (types before their use in signatures)
  CLI.jl                  # Command-line interface, native engine (trim-compatible)
  packmol_runner.jl       # run_packmol_legacy stub (methods in ext/)
  precompile.jl           # PrecompileTools workload: tiny systems (one loop) through the parser,
                          # the constraints, the periodic cells, the output formats and a recipe
  utils/                  # terminal.jl (`_print`, `_println`, `@_printf`), progress_bar.jl, threads.jl
                          # (`@_sync`), pick_file.jl (file dialog via OS tools, libc `popen`)
  constraints/            # constraint types (penalty, gradient, parse_constraint); constraint_types.jl
                          # (`AnyConstraint` union, `_constraint_dispatch`); custom.jl; rotations.jl
  data_structures/        # atoms_and_molecules.jl, StructureType.jl (+ structure_type, conformations),
                          # PackmolSystem.jl (+ `_radscale`), system_options.jl (pbc, tolerance, keyword
                          # options), FixedParticleSystem.jl (cell lists of the fixed atoms)
  periodic_cells/         # periodic_cells.jl (shared: images, Wigner-Seitz cells, unitcell_matrix),
                          # dodecahedron.jl, octahedron.jl, wrapping.jl (wrap_to_center, _wrap_cm)
  io/                     # read_input.jl (input parser, global keywords), read_structure_block.jl,
                          # write_output.jl (get_atoms, write_output), restart.jl (restart_from)
  rigid_body/             # rigid_body.jl (Euler angles, moves), chain_rule.jl, rotation_metric.jl
  function_and_gradient/  # fg_output.jl (InteratomicDistanceFG + CellListMap interface), pair_fg.jl,
                          # atom_positions.jl, constraint_fg.jl, fg.jl (fg!, _mark_unconverged!)
  initial_approximation/  # set_initial_approximation! and its steps; movebad.jl; bounds.jl,
                          # constraint_checks.jl, fixed_molecules.jl, buffers.jl
  packing/                # packmol.jl (API), packing_loop.jl (`_packmol`), active_set.jl, report.jl,
                          # compression.jl (`use_compression`: pack expanded, compress in adaptive steps)
  polymers/               # flexible molecules (fragment lines, repeat blocks, rotatable bonds;
                          # Julia flexible_structure_type / FlexibleStructureType, fragment)
                          # (types, read_polymer_block, topology, link_fg, placement, output, api)
  tools/                  # volume.jl (guess_volume, free_volume, molecular_volume), shape.jl (shape_descriptors,
                          # select_conformations), system_building.jl (builtin_lipid, cross_section)
  Recipes/                # SolutionBoxUS/USC/UWI, Membrane, MembraneProtein, DensityTable,
                          # concentration_units; lipids/ (built-in lipids), test/ (docs data)
ext/
  PackmolJLLExt.jl        # run_packmol_legacy methods (loaded with Packmol_jll)
  TestFilesExt.jl         # test_file (loaded with LazyArtifacts)
juliac/                   # Executable: app.jl, build.jl (juliac), test_executable.jl
                          # build_manylinux.sh (Linux build in a manylinux_2_28 container),
                          # smoke_test.sh (runs the bundle on a system)
python/                   # Python wheels of the bundle (pip/uvx `packmol`); version from Project.toml
```

## Key Dependencies

- `CellListMap.jl`: Efficient pairwise distance computation with cell lists
- `SPGBox.jl`: Spectral projected gradient optimizer (replaces GENCAN from Fortran)
- `PDBToolsBase.jl`: the core data structures of PDBTools.jl (`Atom`, ...), PDB and mmCIF
  reading/writing, and the shared function names of the M3G package ecosystem
  (`get_atoms`, ...). It is compatible with `juliac --trim`, and its types are the ones
  of PDBTools.jl (≥ 4), which re-exports them. Packmol `import`s and extends `get_atoms`
  from it rather than defining its own, so the other packages of the ecosystem
  (MolSimToolkit.jl, ComplexMixtures.jl, ...) can call `get_atoms` on a `PackmolSystem`
  too, and vice versa
- `StaticArrays.jl`: Fixed-size vectors/matrices for performance
- `Unitful.jl`: Physical unit handling (in Recipes)

## Documentation

Each tab of the top menu (`docs/make.jl`) is a directory of `docs/src/` with one page per
topic (its dropdown items): Home, Tutorials, Input files, Constraints, Periodic boundary
conditions, Julia API (ending with Reference) and Recipes (ending with Concentration units).
Every constraint and periodic cell page ends with an "Example" section: the structure
block of an input file, then the same system as an `@example` block that packs it (in a
fraction of a second) and shows it with `PDBTools.visualize` (PDBTools ≥ 4.2; every view with `rotate = [(:z, 30), (:x, -70)]`, `z` up seen from above at an angle; structure files copied from
`Packmol.RecipesDirectory` in a hidden `@setup` block). New constraints get one too.
`docs/src/tutorials/` holds the classic Packmol examples (water–urea, interface, bilayer,
vesicle, solvated protein; the bilayer and the vesicle redone with the all-atom POPC of the
`packmol_lipids` set of MolSimTestFiles, the vesicle as two nanoliposomes in octahedral cells) and others (liquid crystals of 5CB with
`constrain_rotation`: a nematic phase and a cholesteric phase; ZIF-8 in water and ethanol (a slab of the
metal–organic framework from COD 7111973, built by `files/zif8/build_slab.jl`, ethanol in its pores and water
kept out by a constraint, the numbers from `free_volume`); an ionic liquid
([BMIM][PF6]) in a supercapacitor (graphite electrodes by `files/supercapacitor/electrodes.jl`, the double layers
as regions with set numbers of ions); a gold nanoparticle with
dodecanethiolates in toluene (core by `files/gold_nanoparticle/gold.jl`, ligands bound and oriented by constraints
on two atoms); the polymer-capped gold nanoparticle (57 chains of thiol-terminated polystyrene, all atoms,
flexible at every backbone bond, conformations by `files/gold_polymer/build_polystyrene.jl` (a proof of
concept, linked), bound to the fixed core, in toluene, 114k atoms: packed with `use_compression 0.5` in 7 min,
does not converge without it; images by `dev/tutorials/gold_polymer_images.jl`); the lignin particle in acetone/water
(70 oligomers of spruce lignin, 10 types, built and minimized by `files/lignin/build_lignin.tcl` with LigninBuilder
and NAMD (bondedCUDA 0), linked; `rotatable all`; particle in a sphere of 33 Å at 1.30 g/cm³ with `use_compression 0.5`
in ~1 min (needs the relaxations of the compression: without them it stopped at 90%), then the solvent around it fixed; and dispersed; images by `dev/tutorials/lignin_images.jl`); the biomolecular condensate (polymers: 123 chains of (VPGVG)20 in SIRAH, conformations by
`files/condensate/build_peptides.jl` (linked as a proof of concept only), in WT4 water: a homogeneous mixture, and a droplet at 400 mg/mL packed with
`use_compression`, then the water around the fixed chains; images by `dev/tutorials/condensate_images.jl`); the Zika virion; the lipid nanoparticle,
designed with an AI agent from an illustration (SIRAH, set `packmol_lnp`, files and images by `dev/tutorials/lnp.jl`
and `lnp_images.jl`); the all-atom exosome,
13.6 million atoms, whose files are the `packmol_zika` and `packmol_exosome` sets of MolSimTestFiles, the
exosome's built by `dev/tutorials/exosome.jl` and its images by `dev/tutorials/exosome_images.jl`; and the minimal
cell of Bentopy, built with `voxel_place` from the paper's Zenodo data, not distributed; its images by
`dev/tutorials/cell_images.jl`, which streams the outputs and keeps only the visible beads for VMD), each with sections on the
physics of the system (structures, regions, numbers of molecules), then sections named after what
they build ("Spherical drop", "Nematic phase", "Step 1: the proteins"; never "Command line"), with
the input files and the `packmol` runs, and a last section, "Julia script", with the same system in
Julia (scripts that build structures go in the structure sections, in `<details>` boxes); keep
both paths equivalent when changing the input syntax or the Julia API.
Every tutorial page shows the packed system right after its opening description. The views
are live (`PDBTools.visualize`, with `rotate = [(:z, 30), (:x, -70)]` or a side view), made by
hidden blocks that pack the input file with `Main.pack_tutorial(dir, input; check)`
(`docs/make.jl`; the docs are built with `--threads=auto`); large systems show a subset
(e.g. one water in ten, or a slab). Static images (`docs/src/tutorials/images/*.webp`,
rendered with VMD by the scripts of `dev/tutorials/`: `render.jl`, `lipids.jl` for the
nanoliposomes, `cake.jl` for the quarter cut of the LNP, Zika and exosome images) only
for the systems too large for a live view: the nanoliposomes, the condensate, the polymer-capped gold
nanoparticle, the lignin particle, Zika, the
LNP, the exosome and the minimal cell. Tutorials of non-trivial
systems first show the initial placement (`check_initial_placement`), then the packing.
The input files of the tutorials are files of `docs/src/tutorials/files/<tutorial>/`, shown in
the pages with `@eval Main.input_file(path)` (`docs/make.jl`; in a `<details>` drop-down box
when long), never written into the pages; every one has the line `# check_initial_placement`
(commented), and the Julia code `# check_initial_placement = true`. The Julia code of the docs (and the scripts
shown in them) is written for readability: one assignment per line, no compact patterns that only
save lines (`a, b, c = f(1), f(2), f(3)`); unpacking the values returned by a function is fine. The overview page
(`tutorials/index.md`) explains how to follow the tutorials and how to check the initial
placement.

## Citation (pending)

When the paper of Packmol.jl is published, add it to the references to cite: `README.md`
("please cite"), the docs, and `python/README.md`, which is the description of the PyPI
project (https://test.pypi.org/project/packmol/ and https://pypi.org/project/packmol/). The
description on PyPI only changes with the upload of a new version.

## Changelog

`CHANGELOG.md` (in the format of PDBTools.jl: a section per version, items with badges) gets an
entry in every pull request that changes the package; the `changelog` workflow checks it
(also for changes of the docs, with an INFO note; the `Skip-Changelog` label skips the check
for changes that need no entry, e.g. of the workflows).

## Release PRs

To prepare the release of version `X.Y.Z` (when the maintainer asks):
1. create a `release-X.Y.Z` branch from an up-to-date `main`;
2. set `version = "X.Y.Z"` in `Project.toml` and rename the `Version X.Y.Z-DEV` (or the
   current development) section of `CHANGELOG.md` to `Version X.Y.Z`;
3. commit these two files as `set version to X.Y.Z`, push, and open the PR (title
   `Release X.Y.Z`).

Never merge the release PR, tag, register or publish anything: the maintainer does that
by hand.

## Running Tests

The checks a pull request must pass (test suite, executable, docs, and the large tests for
changes of the heuristics) and the guidelines for contributors are in `CONTRIBUTING.md`:
keep it current when they change.

```bash
julia --project -e 'using TestItemRunner; @run_package_tests'
```

Individual test items are defined with `@testitem` in `test/`, mirroring the `src/` layout
(e.g. tests for `src/constraints/boxes.jl` live in `test/constraints/boxes.jl`). The exception
is `src/Recipes/test/`, which holds data files (and doctested paths) for the Recipes docs
examples, not test code.

Test data files are not in this repository: they are the `packmol` set of
[MolSimTestFiles](https://github.com/m3g/MolSimTestFiles) (`structure_files/`, `input_files/`,
`fortran_examples/`, `fortran_reference/`), a lazy artifact (`Artifacts.toml`) accessed with
`Packmol.test_file(name)` (defined in the `TestFilesExt` extension, loaded with `using LazyArtifacts`).
Tests use `setup=[TestFiles]` and `TestFiles.test_file(name)` (`test/test_files.jl`), a writable
copy of the set, since tests write output files next to their inputs. To add or change files,
publish a new release of the set (see the MolSimTestFiles README) and update `Artifacts.toml`.

The large examples (the tutorials, from seconds to half an hour: nanoliposomes, Zika virion, exosome) are a
separate suite, `dev/large_tests/` (plain scripts, not `@testitem`s, so that the test suite
does not pick them up; see its README). Run it only when the maintainer asks (e.g. before a
release) or when studying one of those systems, one case at a time, never alongside other
heavy jobs. New tutorials with non-trivial packings get a case there.
Changes of the heuristics (movebad, initial placement, compression), which can help some systems and
hurt others, are validated against main with several seeds: `run.jl --seeds 1:3 --skip exosome --label
<name> --results <file>` on each version, then `compare.jl <file> main <name>` (see its README).
Validated and rejected (2026-11-20): local moves in movebad (a Gaussian displacement of the size of the
molecule, instead of a random placement): no case gained, and the polymer-capped gold nanoparticle went
from 2/3 to 0/3 (its chains, bound to a shell, need to be moved to free spots of it).
Validated (2026-11-21): movebad places each bad molecule at the best of 20 constraint-fitted
random positions, scored by the overlap with all current atoms (first zero-overlap wins): no loss on 24
cases, lignin 3/3 (vs 2/3), gold_nanoparticle 5x faster. Polymers stalled for 20 loops (no new minimum of
bad molecules) are re-placed whole in the conformation of their file at the best of 500 positions (not in
compression steps: there it broke the lignin particle, 0/3; a whole move without the overlap score cost
gold_polymer 1/3; inflating the radii of stalled polymers did not free them).

---

## Development Roadmap

### Legend
- [x] Implemented and tested
- [~] Partially implemented or untested
- [ ] Not yet implemented
- [N] Not required/won´t be ported. 

---

### Phase 1: Core Infrastructure (Foundation)

These are the building blocks everything else depends on.

#### Data Structures
- [x] `AtomData` - per-atom data (molecule index, radii, constraints)
- [x] `MoleculePosition` - center of mass + Euler angles (optimization variables)
- [x] `FixedMoleculeData` - fixed molecule position/rotation
- [x] `StructureType` - molecule type definition (atoms, constraints, reference coords)
- [x] `PackmolSystem` - main system container with all settings

#### Rigid Body Mechanics
- [x] Euler angle rotation matrix (`eulermat`)
- [x] Molecule move/rotate (`move!`, `rotate!`)
- [x] Random molecule placement (`random_move!`)
- [x] Reference coordinate alignment via inertia tensor (`set_reference_coordinates!`): free molecules
      only, longest axis along z; fixed molecules are rotated from their given coordinates
- [x] Gradient chain rule (Cartesian -> rigid-body DOFs) - implemented and tested
- [ ] 2D rigid body chain rule tests

#### Input Parser
- [x] Global keywords: `tolerance`, `output`, `filetype`, `seed`, `maxit`, `avoid_overlap`,
      `add_amber_ter`, `amber_ter_preserve`, `add_box_sides`, `connect`, `tolerance_precision`,
      `constraint_precision`
- [x] Structure blocks: `structure/end structure`, `number`, `fixed`, `center`, `radius`
- [x] Constraint parsing: `inside/outside box`, `inside/outside cube`, `inside/outside sphere`,
      `inside/outside cylinder`, `inside/outside ellipsoid`, `above/over/below plane`
- [x] Per-atom blocks (`atoms ... end atoms`) with custom constraints
- [x] `radscale` (with legacy `discale` mapped to it), global or per structure block; default per type
      (`_radscale`): 5.0 for free molecules of > 20 atoms, 1.0 for the other free ones and for restarted ones (`restart_from`: inflated radii undo the restart), fixed ones the largest of the free (else inflated lipids were pushed into fixed proteins: exosome lipids + proteins failed); `radscale_decay_loops` (loops
      for the radii to decay to their values; default 20)
- [x] Julia-native construction API (no input file needed): `structure_type(pdbfile; number, constraints, atom_constraints, ...)`
      + `PackmolSystem(structure_types; output, ...)`, documented in `docs/src/julia_api/`
- [x] `nloop`, `maxit` (stored in `PackmolSystem.nloop`/`max_iter`; `packmol(sys; nloop, maxit)` takes precedence)
- [x] Inline `#` comments stripped (as Fortran)
- [x] Deprecated Fortran keywords (`fscale`, `fbins`, `precision`, `sidemax`, `maxmove`, `nloop0`,
      `disable_movebad`, `writecrd`, `use_short_tol`/`short_*`, `iprint*`, `randominitialpoint`, `optimization_print_level`,
      `chkgrad`, `writebad`, `restart_to`) accepted with a warning
- [x] `movefrac` (`packmol(sys; movefrac)` takes precedence), `movebadrandom` (deprecated: bad molecules
      are always moved randomly), `segid` (written to PDB columns 73-76)
- [x] CONECT options: `connect yes|no` (global and per structure), `ignore_conect`; `non_standard_conect`,
      `hexadecimal_indices` deprecated
- [x] Several conformations of a molecule: a structure file with several models, or a
      vector of files in `structure_type`, expands into consecutive structure types (one per conformation,
      `number` split evenly, marked by `StructureType.conformation = (i, n)`); `show` and the output
      numbering treat each set as a single structure type
- [x] Shape of molecules (`src/tools/shape.jl`): `shape_descriptors` (gyration tensor: asphericity, acylindricity,
      relative shape anisotropy) and `select_conformations` (writes the most rod-like or sphere-like
      conformations of a multi-model file, e.g. frames of a single-molecule simulation)

---

### Phase 2: Constraint System (Geometric Regions)

Each constraint type needs: data structure, penalty function, gradient, parsing, and tests.

#### Implemented
- [x] `Box` (InsideBox / OutsideBox) - axis-aligned rectangular box; positional constructors take the input's
      parameters (`InsideBox(lower, upper)`, `InsideCube(lower_corner, side)`), keywords the center
- [x] `Cube` (InsideCube / OutsideCube) - axis-aligned cube
- [x] `Sphere` (InsideSphere / OutsideSphere) - sphere
- [x] `Plane` (AbovePlane / BelowPlane) - point + normal vector; input keywords `above`/`over` (synonyms) and `below`, matching Fortran Packmol
- [x] `Cylinder` (InsideCylinder / OutsideCylinder) - finite capped cylinder: one end center, axis direction, radius, length
- [x] `Ellipsoid` (InsideEllipsoid / OutsideEllipsoid) - axis-aligned, center + 3 semi-axes + uniform scale factor; the
      violation is `min(a,b,c) (ρ - |scale|)` (≈ distance in Å), not Fortran's dimensionless `ρ² - scale²`, whose
      gradient for large ellipsoids fell below SPGBox's eps and stalled the initial fits (2026-11-10)
- [x] `Gaussian`/`Wave`/`Exponential` (Above.../Below..., no Fortran equivalent) - curved
      half-spaces `up·x = h(along·x)` generalizing `Plane` (degenerate to it at `amplitude=0`): a Gaussian
      bump, sine/cosine wave (`cos` = `sin` with `phase+π/2`), or exponential ramp extruded along `along`;
      see `src/constraints/gaussians.jl`, `waves.jl`, `exponentials.jl`
- [x] `RadialGaussian`/`RadialWave`/`RadialExponential` (Above.../Below...) - radially
      symmetric counterparts (`up·x = h(r)`, `r` = radial distance from the `up`-axis line through `center`,
      as in `Cylinder`): a smooth dome, concentric ripples, or a cone-like spike (the latter two have a
      genuine kink at `r=0`, handled by zeroing the gradient's radial component there)

- [x] `within surface`/`not within surface` (`WithinSurface`/`NotWithinSurface`,
      `src/constraints/surfaces.jl`): the distance to a surface or curve given by points (`PointSurface`,
      `read_surface`: `x y z [nx ny nz]` files or TS2CG `PLM` point files), `|h - offset| ≤ distance`
      (or `≥`); with normals `h` is signed and smooth (implicit moving least squares within the
      smoothing radius, blended with the signed distance to the nearest point, which takes over far
      away; the tangent-plane distance alone made the fits stall: it is not a distance far from
      sparse points), without normals the distance to the nearest point. Own cell lists of the
      points (no NearestNeighbors.jl: allocation-free, thread-safe, trim-compatible) and a descent
      from a seed point of each cell for far queries. Experiments (TS2CG dumbbell, budding and
      invaginated vesicles, the torus) in the session of 2026-11-09; the design note was `ts2cg.md`
- [x] `inside surface`/`outside surface` (`InsideSurface`/`OutsideSurface`, `SurfaceSide`): the sides
      of a closed point surface with outward normals, `h ≤ offset` / `h ≥ offset`. `PointSurface.side`
      stores the side of each grid cell with no point within the smoothing radius (sign of the
      nearest point's normal at the cell center), so atoms far on the allowed side cost a lookup
      (no far search). The inside is bounded by the box of the points (direct sampling of the
      initial placement, `free_volume`, `voxel_place`). Triangulated meshes (exact inside/outside)
      not done: the user chose point surfaces first (2026-11-12)
- [x] `CustomConstraint(f; gradient)` (Julia API only, not in input files or the executable): the
      region `f(x) ≤ 0` of a user function, penalty `weight·f²`; gradient given (e.g. ForwardDiff) or
      by central finite differences; stored as `FunctionWrapper`s so it fits the closed union

#### Missing Constraints
- [ ] Combined constraints per structure (already supported by architecture, needs testing)


#### Periodic boundary conditions
- [x] Orthorhombic boxes (`pbc` keyword: 3 values = box from the origin to (a, b, c), as in Fortran; 6 values = xmin/xmax; center at the midpoint)
- [x] Triclinic systems (`unitcell` keyword with CRYST1-style a b c α β γ, centered at origin)
- [x] Reference center for PBC: constraints evaluated on atoms wrapped to cell centered at `unitcell_center`
- [x] Rhombic dodecahedron box (`pbc dodecahedral cx cy cz d` keyword, `dodecahedral_unitcell`
      Julia API helper, `triclinic_to_dodecahedral`/`dodecahedral_to_triclinic` coordinate
      conversion helpers — see `src/periodic_cells/dodecahedron.jl`); recipes support it via
      their `pbc = :dodecahedral` keyword.
- [x] Truncated octahedron box (`pbc octahedral cx cy cz d` keyword, `octahedral_unitcell`
      Julia API helper, `triclinic_to_octahedral`/`octahedral_to_triclinic` coordinate
      conversion helpers — see `src/periodic_cells/octahedron.jl`, mirroring
      `dodecahedron.jl`; both share the same "nearest periodic image" search in
      `src/periodic_cells/periodic_cells.jl`); recipes support it via their
      `pbc = :octahedral` keyword.
- [x] Dodecahedral and octahedral cells (detected from the `unitcell` matrix, `_is_wigner_seitz_cell`,
      `PackmolSystem.wigner_seitz_cell`) are the Wigner-Seitz cell centered at `unitcell_center`: the
      centers of mass are wrapped to the image closest to the center (`_wrap_cm`), and the optimizer
      bounds cover both shapes (`_cm_half_extent`), independently of `periodic_boundary_style`. Placement
      scores constraints at the wrapped center of mass too (`constraint_penalty_sum(mp, st, system)`).
      The stored centers of mass of all PBC cells are replaced by these images after every packing
      loop (`_wrap_molecule_positions!`), and before every loop of the constraint fits of the initial
      approximation: one stored on a face of the optimizer bounds blocks its image.
- [x] No implicit confinement of the atoms to the cell (removed 2026-11-04: it pushed long molecules
      away from the faces in the fits of the initial placement, the lipids of a bilayer crowded in the
      middle). The centers of mass are bounded to the cell in the packing loop and in the fits of the
      initial placement and of movebad (`_fit_bounds`, infinite bounds without PBC).
- [ ] New feature: Recipes for icosaedric boxes.

---

### Phase 3: Objective Function & Optimization

#### Distance Computation
- [x] Pairwise distance function & gradient (`cartesian_fg!`)
- [x] CellListMap integration for efficient neighbor search
- [x] Full `fg!` function combining distance + constraint penalties - tested with numerical gradient check
- [x] Constraint penalty integration into objective function (per-atom constraint evaluation)

#### Optimization Loop
- [x] SPGBox-based optimization (`packmol()` function)
- [x] Multi-start strategy: initial placement + iterative repositioning of bad molecules (`movebad!`)
- [x] `movefrac` control: fraction of bad molecules moved per iteration
- [x] Active subsystem (`src/packing/active_set.jl`, `packmol(sys; active_set=true)`, the default): each loop
      (loop 0 too, which matters for restarts) optimizes only the bad molecules (those that do not satisfy
      the convergence criterion: `unconverged_mols` of the evaluations at the start and end of the loop)
      and the molecules with an atom within `active_radius` (2 tolerance; 6 made 74% of the exosome active, from scattered bad waters) of them, the others frozen;
      two cell lists: the active atoms (rebuilt every evaluation) and the frozen atoms (a cross list,
      built once per loop). Whole system when the active atoms exceed `active_max_fraction` (0.7) of
      the free atoms. With short loops (`maxit` 30 default, no stall detection: removed), tuned on the
      large nanoliposome: 2.6x faster than whole-system loops of maxit 800.
      Recomputing the subsystem within a loop (every N iterations) was tried: never faster.
- [x] Rotations scaled by the inertia of each molecule (`src/rigid_body/rotation_metric.jl`): in each
      chunk the optimizer works on a′ = Lᵀa (G/N = LLᵀ, G = JᵀIJ, the metric of the atom displacements
      at the current orientation), so a unit step moves the atoms by 1 Å RMS; not for linear molecules.
      ~10x fewer evaluations for lipids (bilayer, nanoliposomes, Zika). `packmol(sys; rotation_scaling=false)`
      packs with the Euler angles. Solver experiments (GENCAN, L-BFGS: no gain) in `dev/solvers/` of the
      `archive/lm-solver` branch (with a Levenberg-Marquardt solver, 3-7x slower).
- [x] `<name>-FORCED.<ext>` (Fortran: `<output>_FORCED`; the extension kept for the format): constraint-only adjustment of the best solution, written when packing fails
- [ ] Convergence criteria based on `tolerance_precision` and `constraint_precision`
- [x] `writeout`: minimum seconds between writes of the output during the packing (default 60; 30 in Fortran)
- [N] `writebad` (the best solution is written when the packing fails)

**Note on optimizer choice**: The Fortran Packmol uses GENCAN (large-scale bound-constrained
optimizer with truncated Newton steps). The Julia version uses SPGBox (spectral projected gradient).
We have full control over the SPGBox.jl package, if some tuning is required. But given the approximate nature of the optimization required, it is probably good enough. Otherwise we can test any of the many other solvers available in Julia, but this is for the future.

---

### Phase 4: Output Generation

#### PDB Output
- [x] Write packed coordinates to PDB file
- [x] `get_atoms(::PackmolSystem)` - packed atomic coordinates as `Vector{Atom}`, generated
      fresh from `molecule_positions` on every call (never cached on the system); `write_output`
      is now a thin wrapper around it. `get_atoms` itself is `import`ed (not defined) from
      `PDBToolsBase.jl` (a shared dependency across the M3G package ecosystem — see its
      own `function get_atoms end` stub) and extended here with a `PackmolSystem` method,
      rather than declared as an unrelated function of the same name; also `export`ed from
      Packmol for direct use after `using Packmol`. Under PBC, wraps each molecule rigidly by
      its center of mass (never atom-by-atom, so a molecule is never torn across a periodic
      boundary), in the shape selected by `PackmolSystem.periodic_boundary_style` (`:triclinic`,
      the default, `:dodecahedral`, or `:octahedral` — see
      `triclinic_to_dodecahedral(::PackmolSystem)`/`dodecahedral_to_triclinic(::PackmolSystem)`
      and their `octahedral` counterparts).
- [x] Residue numbering schemes (`resnumbers` 0/1/2/3, per structure type, with Fortran's
      single-/multi-residue-template auto-detected default when unset)
- [x] Chain identifier control (`changechains`, `chain`, per structure type, with Fortran's
      auto-cycling A-Z/1-9/0 default when unset)
- [x] AMBER TER records (`add_amber_ter`, `amber_ter_preserve`)
- [x] CONECT record preservation: template connectivity (PDBToolsBase ≥ 1.1 `Structure.connectivity`)
      repeated for every molecule, written by `write_pdb`
- [x] CRYST1 record with box dimensions (`add_box_sides`, or automatically when PBC is set)

#### Other Output Formats
- [ ] Tinker XYZ format (won't be supported)
- [x] XYZ and mmCIF formats (`filetype xyz|mmcif`, or by the file extension `.xyz`, `.cif`), for structure
      and output files, via PDBToolsBase ≥ 1.1 (mmCIF output with the cell in `_cell`)
- [ ] Moldy format (won't be supported)

---

### Phase 5: Advanced Features

- [x] Restart capability (`restart_from`, whole-system and per structure type), from coordinate files
      (PDB/XYZ/mmCIF, e.g. a previous output): rigid-body-aligns each molecule's template to the observed
      atom positions. `restart_to` removed (2026-11-05: ignored with a warning; the output is the restart
      file). Fortran's raw restart files are not supported.
- [N] Short-range tolerance (`use_short_tol`, `short_tol_dist`, etc.): deprecated, warned and ignored
- [x] `voxel_place` (`src/tools/voxel_place.jl`, Julia API; docs page "Placement on a grid (Bentopy)"):
      a direct port to Julia of the placement algorithm of Bentopy's packing step (Westendorp et al.,
      Protein Science 2026; `src/pack/` of github.com/marrink-lab/bentopy), credited emphatically in the docs, which also point to Bentopy for
      integrating both tools. Kept as close to Bentopy as possible (the maintainer's requirement: either
      reproduce it or recommend Bentopy): conservative voxelization (spheres of the atomic radii),
      compartment masks from the constraints, largest moment first, random free voxels, rotation held
      for max_tries/100 tries, molecules that do not fit dropped. Returns `(placed, dropped)`, `placed`
      restarting from the placed atoms. Checked against Bentopy itself on a part of its JCVI-Syn3A cell
      (`dev/bentopy_cell/small/`, untracked): the same molecules placed, both packings converged at loop 0.
      Input keyword `voxel_place [max_tries_mult]` (`PackmolSystem.voxel_place`, `packmol(...; voxel_place)`):
      `_voxel_place!` runs in `packmol` before the packing (trim-compatible: no closures over reassigned
      variables, typed constraint extents, positional calls). Dropped molecules: a warning; more than 10%
      of a type, a significant warning (it can fall far short of the free volume: the Zika lipids got
      a quarter to a half of what `free_volume` allows). Tutorial "Minimal cell" (`docs/src/tutorials/cell.md`,
      files/cell/prepare.jl + solvation.inp; Bentopy's data not distributed: Zenodo 17524049).
- [x] Polymers (`src/polymers/`): a structure block with `fragment <natoms>` lines
      (alone or in `repeat <n> ... end repeat` blocks; `monomer` before 2026-11-23) with `link <a> <b> [d0 [k [w]]]` or `rotatable <a> <b>` (the links of the bond, from the bonds: CONECT or
      `bond_distance`, as rotatable bonds; graph exclusions too) (atoms of a monomer and of the
      next one; d0 from each conformation, k 10, w the half-width of a flat bottom, 0), and `cyclic`; Julia
      `flexible_structure_type(file; number, fragments = [fragment(natoms; rotatable, links), n => [fragment(...)]], cyclic)`
      (returns a `FlexibleStructureType`; one constructor for fragments and rotatable bonds, separate from
      `structure_type`, decided 2026-11-23: replaced `polymer_structure`/`monomer`/`flexible_structure`,
      never released). `link` kept (ball joints, non-bonded or loose links), `rotatable` documented first. Each monomer of
      each conformation is a structure type (a molecule per polymer of the conformation); links
      `k (|d - d0| - w)²` added to the function (`_link_fg!`, active set too), in the convergence criterion;
      pairs of atoms of different monomers (up to 3 apart) closer than their radii in a conformation are
      excluded (`_excluded_pair`, in the pair functions). The polymers are placed and packed as rigid
      molecules (`RigidPolymerSystem`) and then released: released overlapping, chains thread through each
      other's monomers and never separate (diagnosed 2026-11-18; monomers of one conformation aligned to
      another were strained: hence one set of monomer types per conformation). radscale 1.0 by default;
      movebad shakes the monomers of bad polymers (random displacements ≤ tolerance/4, rotations ≤ 0.05
      rad; moving a polymer whole was destructive). Output: polymers whole (PBC: placed in the cell by
      their center), in the order of their file, chain per polymer, CONECT of the file. Conformations:
      any, if rigid they fit the cell and the constraints (a single extended (VPGVG)20 of 304 Å packs the
      homogeneous 260 Å cube in 4 s; not the 100 Å droplet, nor with use_compression 0.05: stops at 41%). Not supported: fixed, restart_from, constrain_rotation,
      voxel_place.
- [x] Rotatable bonds (`src/polymers/rotatable.jl`): `rotatable i j [i j ...]` and `bond_distance d` in a
      structure block (Julia `flexible_structure_type(file; number, rotatable, bond_distance)`), chosen by hand,
      or `rotatable all` (`rotatable = :all`, the sentinel pair (0, 0)): bonds not in rings, heavy atoms with
      other heavy neighbors, not between two C/N with < 4 bonds unless both aromatic (biaryls); requires all
      hydrogens (error if none); matches the CHARMM types of the lignin oligomers but the aryl-vinyl bonds.
      Bonds from CONECT or from distances (no H–H pairs: 1.7-1.9 Å finds the 133 bonds of POPC); fragments
      = bond graph cut at the rotatable bonds (ring bonds an error); links: the bond and the bonds of each
      end to its neighbors in its fragment (length and angles kept, torsion free); exclusions: different
      fragments within 3 bonds. Same machinery as polymers (`Polymer` with fragments as atom lists, links
      between any fragments, output in file order). Thin bilayers (POPC of the bilayer tutorial, heads in a
      3 Å band, chain ends in [-2, 6]): heads at 20-23 Å (about real) rigid and 5-9 rotatable bonds fail,
      all 28 single C–C bonds of the tails (+ glycerol C1–C2) pack (36 s; 76 s with use_compression 0.5);
      heads at 17-20 Å, 28 + use_compression reach 96% of the density. The area per lipid is not the challenge
      (rigid lipids tilt); the thickness is.
- [x] Packing by compression (`use_compression [<fraction> [<step>]]`, defaults 0.5 and 0.05; Julia `use_compression = true`,
      `0.5` or `(0.5, 0.05)`;
      `src/packing/compression.jl`): constraints and cell expanded by fraction^(-1/3) about the cell center
      (origin without PBC), packed, then scaled back in steps (free molecules moved rigidly, polymers by their
      center; fixed molecules scaled with their radii, from their original coordinates, restored at
      the end: `_FixedScaling`) packed with `restart=true`, 100 loops each; on failure the system breathes: the
      failed packing expanded to one step below the last converged density (keeping its rearrangements) and packed
      (a "relaxation", up to 20), then the step halved (back to the last converged state if the relaxation fails);
      ×1.5 after two successes, stop below 5e-4. A low-density packing that fails is expanded again (half the
      density, up to 3 times: the gold-polymer one failed in some runs). Breathing took the lignin particle at
      1.3 g/cm³ from 1/3 to 11/11 runs (2026-11-20); tested alternatives: no rigid stage (all fail), movebad off or
      whole-molecule random moves in the compressions (fail), a 20-loop or stall-based rigid stage (gold-polymer fails). Constraints: boxes, cubes, spheres,
      cylinders, ellipsoids, planes; all PBC cells; no restart_from, no voxel_place (an error before the placement; the voxel placement sets restart_from). Fixed molecules scaled (2026-11-20): the Zika virion
      with use_compression 0.5 reaches its density in 5 steps (2 min); with the proteins unscaled it stalled at ~32%
      (25 min); gold-polymer unchanged (2/2). Not known to work in general (free molecules in cavities of a fixed one
      see it enlarged): a note in the docs, not a guarantee. Breathing variant B (relax only once the step is below
      the minimum) 4/5 and 1.6x slower than A (5/5) on the lignin particle. The condensate droplet (123 chains,
      400 mg/mL): rigid chains jam at ~220 mg/mL, compressed flexible chains reach 400 in 25-40 s (`rotatable 18 1`, bonds from the CONECT records of peptides.pdb). The minimal cell of Bentopy from scratch (2026-11-21; experimental code, voxel placement in the expanded geometry and voxel re-placement of bad molecules, on the local branch compression-voxel, not merged): proteins and RNAs placed at 50% jam at ~61% (the large RNAs, rigid); placed at 95% they drop 126 large RNAs (Bentopy drops 132) and compress in 3 min: no gain over the voxel_place of the tutorial. Flexible RNAs not tried (the user: not now).
- [x] Rotation constraints (`constrain_rotation`, `src/constraints/rotations.jl`): a penalty on the
      angle between an axis and a vector of the molecule (between the centers of two atom sets, or the
      longest principal axis). Not Fortran's bounds on Euler angles (by design).
- [x] Fixed orientation (`fix_orientation [beta gamma theta]`, Julia `structure_type(...; fix_orientation)`;
      `StructureType.fixed_orientation`): the molecules keep the orientation of their file (reference
      coordinates only centered) or the given Euler angles, set at every placement (`_molecule_angles`),
      with the gradient of the angles zeroed (`_orientation_gradient`, chain_rule.jl): the optimizer never
      changes them. Not with `fixed`, `constrain_rotation` or flexible molecules. It replaces Fortran's
      `constrain_rotation x 0 0` / `y 0 0` / `z 0 0` idiom (used by mbuild's `fix_orientation`; a PR to
      mbuild to use the new keyword with Packmol ≥ 100 is planned, not a compatibility rule here).
- [x] Free rotations (`free_rotations x y z` (any), Julia `structure_type(...; free_rotations = :z)`;
      `StructureType.free_rotations`, a mask of the Euler angles β, γ, θ): the orientation of the file
      (`fixed_orientation` zero) but for the free angles, random at placement (uniform), whose gradient
      is kept. One free axis is an exact rotation about that lab axis (R = Rx(β) Ry(γ) Rz(θ)). Not with
      `fix_orientation`, `constrain_rotation`, `fixed` or flexible molecules. For mbuild#734 (anthracene
      over graphene: `free_rotations z`).
- [x] `constrain_rotation <axis> <c> <hw> as_given`: the axis of the file (turned with the reference
      coordinates when they are aligned, `_align_to_principal_axes!`), length the largest atom distance
      from the center; not a combination of atom positions (none for the normal of a flat molecule):
      its gradient goes to the atoms as a rotation (gᵢ = a × rᵢ, a = I⁻¹τ). It constrains a direction,
      so the rotations about that axis stay free. Illustration `docs/src/constraints/images/as_given.svg`
      (edited by hand: no script generates it).
- [ ] Gradient checking mode (`chkgrad` - compare analytical vs numerical gradients) - This is not necessary in the code itself, but for testing, and if the user implements new constraints, we will provide the directives on how to test their gradients. 
- [ ] 2D packing support (data structures support D=2, needs testing and validation)

---

### Phase 6: End-to-End Integration & Testing

#### First Running Example
- [x] Pack water molecules in a box (simplest realistic test case)
- [ ] Compare output with Fortran Packmol results: not needed. The Fortran code has already a test suite based on CellListMap and Julia. We should use something similar. 
- [x] Verify minimum distances satisfy tolerance - and the constraints.

#### Integration Tests
- [x] Full pipeline: parse input -> setup system -> optimize -> write output
- [x] PBC packing: periodic boundary conditions with atom wrapping
- [ ] Multi-structure systems (e.g., protein + water + ions)
- [ ] Fixed molecule + mobile molecules
- [ ] Multiple constraint types in one system

#### Regression Tests Against Fortran Packmol
- [ ] Water box
- [ ] Protein solvation
- [ ] Lipid bilayer setup
- [ ] Mixed solvent systems

#### Performance Benchmarks
- [ ] Compare packing time with Fortran Packmol for standard benchmarks
- [ ] Profile and optimize hot loops
- [ ] Memory usage comparison

---

### Phase 7: Recipes (Julia-specific)

- [x] `SolutionBoxUS` - solute + solvent setup
- [x] `SolutionBoxUSC` - solute + solvent + cossolvent setup
- [x] `SolutionBoxUWI` - solute + water + ions setup (target ionic concentration, automatic solute charge neutralization)
- [x] `Membrane` - lipid bilayer/monolayer setup, one or more lipids (`lipid_molar_ratio`) solvated by
      one or more solvents (water by default), always orthorhombic PBC with the membrane normal along z.
      Built-in lipids (`src/Recipes/lipids/`, from MolSimTestFiles `packmol_lipids`): POPC, POPE, POPS,
      POPG, DPPC, DOPC, DMPC, given by name, with their head and chain-end atoms and area per lipid
      (default: the molar average of the actual areas). Lipids given as files need `lipid_head`, `lipid_tail` (chain ends,
      a vector per lipid) and `area_per_lipid`. Placement as in the bilayer tutorial: chain ends within
      6 Å of the middle of the bilayer, the head of each lipid beyond 6 Å + (1 - `flexibility`) L
      (L: head to midpoint of the chain ends; `flexibility` 0.15), no constraint on the whole molecule
      (it made every lipid tilt), the solvent from 2 Å beyond the heads. Size: `total_lipids` xor
      `total_area`. Examples (live views) in `docs/src/recipes/membrane_system.md`.
- [x] `MembraneProtein` - a membrane protein (pre-oriented as in OPM: normal along z, bilayer middle at
      z = 0; kept fixed) in a bilayer of the lipids of `Membrane` (same placement rule; lipids per
      leaflet from the cell area minus the protein cross-section), solvated by water and ions (free
      volume of the slabs by Monte Carlo, salt concentration and counterions as `SolutionBoxUWI`);
      the cell is a lateral `margin` around the protein. Example protein: `src/Recipes/test/data/
      integrin_tm.pdb` (OPM 2K9J without DUM atoms).
- [x] `packmol(recipe; ...)` - build and pack a recipe directly, without an explicit input file
- [x] Concentration unit conversions (Molarity, Molality, MoleFraction, etc.)
- [x] Ported from MolSimToolkit.jl's Packmol Input Creator: `convert_concentration`,
      `convert_density_table!`, `get_density_table`, the `"vv"`/`"mm"` unit aliases (documented with
      `SolutionBoxUSC`)
- [x] DensityTable interpolation
- [x] Documented in its own `docs/src/recipes/` section
- [x] `pbc` keyword (`:cubic`/`:orthorhombic`/`:dodecahedral`/`:octahedral`) selecting the
      periodic cell shape, shared by the three solvation recipes; cell volume computed generally as
      `det(unitcell)` rather than assuming an orthorhombic box
- [ ] Future recipes: vesicles, nanotubes

---

### Phase 8: Polish & Release

- [x] Resolve Project.toml merge conflict
- [x] Documentation (Documenter.jl, hosted on GitHub Pages)
- [x] CI/CD pipeline for tests (`CI.yml`), the documentation (`Documentation.yml`), and the executable on
      five platforms (`BuildExecutable.yml`); changes of `docs/` and Markdown files only skip the tests
      and the executable builds (`paths-ignore`; the executable still builds on main, tags and manual runs).
      Docs-only releases: tags `v<version>+docs<n>` (with a GitHub release) redeploy the stable docs
      (Documenter drops the `+...`); they build nothing, and get the archives of `v<version>`
- [ ] Release 100.0.0 (registration, then the archives and wheels): the maintainer's decision;
      plan in `dev/drop-in-replacement.md`
- [x] Migration guide from Fortran Packmol (`docs/src/migrating.md`)

---

## Architecture Notes

### Optimization Variables
Molecules are parameterized by `MoleculePosition{D,T}` containing center-of-mass (`cm`)
and Euler angles (`angles`). The vector of `MoleculePosition` is reinterpreted as a flat
`Float64` array for the optimizer via `reinterpret`.

### Constraint Interface
All constraints implement:
- `constraint_penalty(c::Constraint, x::SVector)` -> penalty value
- `constraint_gradient(c::Constraint, x::SVector)` -> gradient vector

Penalties are quadratic: `weight * (violation)^2` with default weight 5.0.

### Cell Lists
Distance computation uses `CellListMap.jl` which provides efficient O(N) pairwise
computation with automatic cell list construction. This replaces the custom cell list
implementation in the Fortran version.

## `juliac --trim` compatibility

The CLI (`src/CLI.jl`) compiles with `juliac --trim=safe` (Julia 1.13+: with 1.12 the
bodies of spawned tasks are not compiled into the executable), which requires every call
reachable from it to be resolved at compile time. In the engine code:
- print with `_print`/`_println`/`@_printf` (`src/utils/terminal.jl`), never `println`/`@printf`
  to `stdout`/`stderr` (non-constant globals of abstract type `IO`, and not even initialized
  in a trimmed executable: the CLI sets `_use_core_streams[] = true`); progress with `ProgressBar`;
- use `@_sync` (`src/utils/threads.jl`) instead of `@sync`, and no `deepcopy`; split parallel loops
  into `_nbatches()` chunks, not `Threads.nthreads()` (the executable starts all threads, and
  `nthreads`/`-t` limits how many work);
- read/write PDB files with PDBToolsBase's `read_pdb`/`write_pdb` (trim-compatible);
- call functions on constraints taken from a `Vector{AnyConstraint{T}}` through
  `_constraint_dispatch(f, c, args...)` (the union is too large for automatic union splitting);
- don't capture in closures (incl. `do` blocks, generators, `@spawn`) variables that are
  reassigned (they get boxed); variables captured by `@spawn` must have concrete types
  (not `Union{Nothing,...}`: use a function barrier or a flag); don't call with
  `Val(runtime_value)`, keyword calls with `Union`-typed arguments, or a `Matrix` unit cell
  where the dimension must be static (use `SMatrix{D,D,T}`);
- no `readlines` (use a `readline` loop), no `lpad`/`rpad`/`repeat(::Char, n)` (align with `@_printf`); pass a caught exception (typed `Any`) only to
  `@nospecialize` functions, and narrow `AbstractString` fields (`e.msg`) to `String` before printing.
When building the executable, `juliac/build.jl` sets `PACKMOL_EXECUTABLE_BUILD=true`
(`Packmol._executable_build`): the precompilation workload (`src/precompile.jl`) is skipped
(the trimmed build would reuse its compiled code, and the trim verifier rejects some of it),
and `CustomConstraint` (Julia-only, FunctionWrappers) is left out of the `AnyConstraint`
union. Julia-only features need not be trim-compatible, as long as they are out of the
executable's reach this way.
To check, build and test the executable (`juliac/`; the CI workflow `BuildExecutable.yml` does
the same on Linux, macOS and Windows):
`julia --project=juliac juliac/build.jl` (bundle in `juliac/build`), then
`julia --project=juliac juliac/test_executable.jl`. Requires the trim-compatible
versions of CellListMap (`show_progress = nothing` default, typed task waits) and SPGBox
(`iprint = nothing` default).

## Conventions
- Dimensions are parameterized: `D=2` or `D=3` (though 3D is the primary target)
- Coordinates in Angstroms, consistent with PDB format
- Tests use `@testitem` from TestItems.jl, placed in `test/` mirroring `src/`'s layout (not inline in `src/`)
