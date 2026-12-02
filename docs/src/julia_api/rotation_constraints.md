# Rotation constraints

[`structure_type`](@ref)'s `constrain_rotation` keyword keeps the angle between
an axis and a vector of the molecule within `center ± halfwidth` degrees (see
[Rotation constraint](@ref "Constrain rotations")). Each axis takes `(center, halfwidth)`, for the
longest axis of the molecule, or `(center, halfwidth, from_atoms, to_atoms)`,
for the vector between the centers of two sets of atoms, or `(center, halfwidth, :as_given)`,
for the axis of the molecule that is that axis in its structure file:

```julia
lipid = structure_type(
    "lipid.pdb";
    number = 100,
    # head (atoms 1 and 2) to tail (atom 42) within 15° of z
    constrain_rotation = Dict(:z => (0.0, 15.0, [1, 2], [42])),
    constraints = [InsideBox([0.,0.,0.],[80.,80.,40.])],
)
```

`fix_orientation = true` keeps the molecules in the orientation of the structure file,
and `fix_orientation = (beta, gamma, theta)` turns them by these Euler angles (radians):
see [Fixed orientation](@ref). `free_rotations = :z` (or several axes, `[:x, :z]`) keeps
them in the orientation of the file, but for their rotations about these axes: see [Free
rotations](@ref).
