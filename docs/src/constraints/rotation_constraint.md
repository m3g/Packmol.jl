# Rotation constraints

## Constrain rotations

```
constrain_rotation <x|y|z> <center_deg> <halfwidth_deg>
```

or, with the vector of the molecule given by two sets of atoms, or by its orientation in
the structure file:

```
constrain_rotation <x|y|z> <center_deg> <halfwidth_deg>
  atoms <i> <j> ...
  to <k> <l> ...
end constrain_rotation
```

```
constrain_rotation <x|y|z> <center_deg> <halfwidth_deg> as_given
```

Unlike the shape constraints above, this does not restrict where a
structure's atoms are placed, but how the molecule is oriented: the angle
between the given axis and a vector of the molecule must be within
`<center_deg> ± <halfwidth_deg>` degrees. The vector goes from the center of
the atoms given in the `atoms` line to the center of those given in the `to`
line (indices of the atoms in the structure file). For example, to keep the
vector from the head (atoms 1 and 2) to the tail (atom 42) of a lipid within
15° of the z axis:

```
constrain_rotation z 0. 15.
  atoms 1 2
  to 42
end constrain_rotation
```

Without the sets of atoms, the vector is the longest axis of the molecule
(its principal axis of inertia with the smallest moment, with all atoms
with the same mass). Its sign is arbitrary, so use the sets of atoms when
the direction matters (`center 90` constrains it to a plane, which doesn't
depend on the sign).

With `as_given`, the vector is the axis of the molecule that is the given axis in its
structure file. For example,

```
constrain_rotation z 0. 15. as_given
```

keeps the z axis of the molecule, as in its file, within 15° of z: the molecules tilt by
up to 15° from the orientation of their file, and turn freely about that axis. For the
lipids of `popc.pdb`, whose heads point to +z in the file, the heads stay up (the longest
axis, without `as_given`, has no sign).

![constrain_rotation z 0. 15. as_given](images/as_given.svg)

The line constrains the direction of an axis: the rotations about that axis are free, those
about the other two are bounded. With a half-width of 0, `constrain_rotation z 0. 0.
as_given` keeps flat molecules of a file in the xy plane (nearly) parallel to it; to keep
them exactly parallel, use [`free_rotations z`](@ref "Free rotations").

The constraint is a penalty, like the others: the squared displacement of the
tip of the vector, outside the allowed cone. Repeat the line (or block) to
constrain the angles with more than one axis. In the [Julia
API](../julia_api/index.md), it is the `constrain_rotation` keyword of
[`structure_type`](@ref).

!!! note "Difference from Fortran Packmol"
    Fortran Packmol bounds three Euler angles of the molecule, relative to
    its orientation in the structure file. The same `constrain_rotation`
    lines give different orientations here. For instance, Fortran's
    `constrain_rotation x 0 10` alone bounds the tilt of the z axis of the
    molecule (as given in its file), while here it keeps the longest axis of
    the molecule within 10° of x.

## Example

44 octane molecules (about 0.70 g/mL, the density of liquid octane) in a box, with their longest axis within 10° of the z axis:

```
structure octane.pdb
    number 44
    inside box 0. 0. 0. 20. 20. 30.
    constrain_rotation z 0. 10.
end structure
```

The same system, packed with the [Julia API](../julia_api/index.md) and shown with the
`visualize` function of [PDBTools.jl](https://github.com/m3g/PDBTools.jl):

```@setup rotation
using Packmol
cp(joinpath(Packmol.RecipesDirectory, "test", "data", "octane.pdb"), "octane.pdb"; force = true)
```

```@example rotation
using Packmol, PDBTools
octane = structure_type("octane.pdb";
    number = 44,
    constraints = [InsideBox([0., 0., 0.], [20., 20., 30.])],
    constrain_rotation = Dict(:z => (0.0, 10.0)),
)
system = PackmolSystem([octane]; tolerance = 2.0, output = "rotation.pdb")
redirect_stdio(stdout = devnull, stderr = devnull) do # hide
packmol(system)
end # hide
visualize(get_atoms(system);
    unitcell = UnitCell([20., 20., 30.]),
    rotate = [(:z, 30), (:x, -70)],
)
```

## Fixed orientation

```
fix_orientation [beta gamma theta]
```

in a structure block keeps all its molecules in the orientation of the structure file, or,
with the angles, turns them all by these Euler angles (radians, as those of
[`fixed`](fixed.md)). Their orientations are not variables of the packing: only their
positions are packed. It is not compatible with `constrain_rotation`, `fixed`,
`free_rotations` or flexible molecules.

The lipids of the file below have their heads along +z. A bilayer with the lipids of the
upper leaflet as in the file, and those of the lower leaflet turned by π about x:

```
structure popc.pdb
    number 20
    inside box 0. 0. 0. 40. 40. 34.
    fix_orientation
end structure

structure popc.pdb
    number 20
    inside box 0. 0. -34. 40. 40. 0.
    fix_orientation 3.14159 0. 0.
end structure
```

```@setup fix_orientation
using Packmol
cp(joinpath(Packmol.RecipesDirectory, "lipids", "popc.pdb"), "popc.pdb"; force = true)
```

```@example fix_orientation
using Packmol, PDBTools
upper = structure_type("popc.pdb";
    number = 20,
    constraints = [InsideBox([0., 0., 0.], [40., 40., 34.])],
    fix_orientation = true,
)
lower = structure_type("popc.pdb";
    number = 20,
    constraints = [InsideBox([0., 0., -34.], [40., 40., 0.])],
    fix_orientation = (π, 0., 0.),
)
system = PackmolSystem([upper, lower]; tolerance = 2.0, output = "bilayer.pdb")
redirect_stdio(stdout = devnull, stderr = devnull) do # hide
packmol(system)
end # hide
visualize(get_atoms(system); rotate = [(:z, 30), (:x, -70)])
```

## Free rotations

```
free_rotations <x|y|z> ...
```

in a structure block keeps all its molecules in the orientation of the structure file, but
for their rotations about the given axes, which are free. For example, `free_rotations z`
keeps flat molecules of a file in the xy plane parallel to it, turning in the plane. With
one axis, the molecules turn exactly about it; with two, the rotations are combined (an
Euler rotation about z, then about y, then about x, each by a free angle). The other
angles are not variables of the packing. It is not compatible with `fix_orientation`,
`constrain_rotation`, `fixed` or flexible molecules.

Anthracene molecules, flat in the xy plane of their file, stacked over a fixed graphene
sheet, in a periodic cell whose sides along x and y are those of the sheet (80 molecules:
about the density of solid anthracene, 1.25 g/cm³). All of them stay parallel to the sheet,
turning in its plane:

```
pbc 0. 0. 0. 34.43 34.08 20.

structure graphene.pdb
    fixed 0. 0. 0. 0. 0. 0.
end structure

structure anthracene.pdb
    number 80
    free_rotations z
end structure
```

```@setup free_rotations
using Packmol
cp(joinpath(Packmol.RecipesDirectory, "test", "data", "graphene.pdb"), "graphene.pdb"; force = true)
cp(joinpath(Packmol.RecipesDirectory, "test", "data", "anthracene.pdb"), "anthracene.pdb"; force = true)
```

```@example free_rotations
using Packmol, PDBTools
graphene = structure_type("graphene.pdb";
    number = 1,
    fixed = ([0., 0., 0.], [0., 0., 0.]),
)
anthracene = structure_type("anthracene.pdb";
    number = 80,
    free_rotations = :z,
)
system = PackmolSystem([graphene, anthracene];
    tolerance = 2.0,
    pbc = [0., 0., 0., 34.43, 34.08, 20.],
    output = "anthracene_graphene.pdb",
)
redirect_stdio(stdout = devnull, stderr = devnull) do # hide
packmol(system)
end # hide
visualize(get_atoms(system),
    "resname GRA" => (color = "gray",),
    "resname ANT" => (color = "orange",);
    unitcell = UnitCell([34.43, 34.08, 20.]),
    rotate = [(:z, 30), (:x, -70)],
)
```
