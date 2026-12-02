#
# Step 1 of the initial placement: random positions of the molecules, in the region of
# their constraints when these bound it (sampled directly), in the periodic cell, or
# else in a large box (`sidemax`); and the centering of the reference coordinates at
# the origin (required by the chain rule).
#
# This is just the first rough placement — no constraint checking is done here.
# The subsequent steps will estimate bounds from the best molecules and
# re-initialize within those bounds.
#

# Half-width of the large box of the initial placement, when the constraints do not bound it
const DEFAULT_SIDEMAX = 1000.0

#
# For the common case of a structure type constrained entirely by whole-molecule
# constraints (i.e. every atom references the same full set of constraints — no
# per-atom sub-constraints), of which some bound a region, derive a direct CM sampling region
# from the geometry of the "Inside" constraints (their bounding-box intersection,
# shrunk by the molecule's maximum reference-coordinate extent so a randomly
# rotated molecule tends to stay inside), and reject/retry samples against the
# full constraint set (including any "Outside" constraints, e.g. a spherical
# shell built from `inside sphere` + `outside sphere`).
#
# This matches the original Fortran Packmol, which samples molecule centers
# directly and roughly uniformly within the true constraint region. Without it,
# `initialize_molecules!` falls back to a huge generic bootstrap box (`sidemax`)
# followed by unconstrained gradient-only constraint fitting with no inter-
# molecule repulsion term — which pulls every molecule straight to the *nearest*
# feasible point and stops as soon as it crosses the boundary (the penalty and
# its gradient vanish once inside), so molecules starting outside the region all
# pile up right at its surface instead of spreading through the volume — e.g.
# for a spherical shell, everything collapses onto the outer sphere.
#
# Returns `nothing` if no direct region can be derived (per-atom sub-constraints,
# no inside box, cube, sphere, cylinder, ellipsoid or closed surface to bound the region, or a shrink margin
# too large relative to the region), in which case the caller falls back to the
# sidemax bootstrap.
#
# (The bounding box of the region of the constraint, `_inside_box`, shrunk by the margin:
# exact for boxes, cubes, spheres and ellipsoids, a box containing the region for
# cylinders (from their end points ± the radius), the bounding box of the points for the
# inside of a closed surface. The samples are tested against the constraints, so a box
# larger than the region only costs tries. Without the cylinders, the water drop on a
# Gaussian, inside a cylinder and above a plane, was placed in the large box and pulled
# to the nearest points of its region: all of it in a flat layer on the plane.)
function _inside_bound(c::Union{Box{Inside},Cube{Inside},Sphere{Inside},Cylinder{Inside},Ellipsoid{Inside},SurfaceSide{Inside}}, margin::T) where {T}
    lo, hi = _inside_box(c)
    m = SVector{3,T}(margin, margin, margin)
    lo_shrunk, hi_shrunk = lo .+ m, hi .- m
    # If the margin is too large relative to the region, the shrink would
    # invert the range; fall back to the raw (unshrunk) region instead.
    return all(lo_shrunk .<= hi_shrunk) ? (lo_shrunk, hi_shrunk) : (lo, hi)
end
_inside_bound(::Constraint, margin) = nothing

function _direct_cm_region(st::StructureType{D,T}, max_extent::T) where {D,T}
    n = length(st.constraints)
    n == 0 && return nothing
    all(ac -> ac == 1:n, st.atom_constraints) || return nothing
    lo = SVector{3,T}(ntuple(_ -> T(-Inf), 3))
    hi = SVector{3,T}(ntuple(_ -> T(Inf), 3))
    has_inside = false
    for c in st.constraints
        bounds = _constraint_dispatch(_inside_bound, c, max_extent)
        bounds === nothing && continue
        clo, chi = bounds
        lo, hi = max.(lo, clo), min.(hi, chi)
        has_inside = true
    end
    (has_inside && all(lo .<= hi)) || return nothing
    return lo, hi
end

#
# The direct CM sampling region of a structure type (see `_direct_cm_region`), and the
# margin-adjusted constraints to sample within it (see `_margin_adjust`). Concretely
# typed, with a flag rather than `nothing` when there is no such region, because the
# closures of the tasks that use them must have concrete types for `juliac --trim`.
#
function _direct_placement(st::StructureType{D,T}, has_pbc::Bool) where {D,T}
    if !has_pbc && !st.fixed.fixed
        max_extent = isempty(st.reference_coordinates) ? zero(T) : maximum(norm, st.reference_coordinates)
        region = _direct_cm_region(st, max_extent)
        if !isnothing(region)
            return true, region, AnyConstraint{T}[_constraint_dispatch(_margin_adjust, c, max_extent) for c in st.constraints]
        end
    end
    return false, (zero(SVector{3,T}), zero(SVector{3,T})), AnyConstraint{T}[]
end

#
# Margin-adjusted copies of a constraint, used only for the CM-point rejection
# check during initial placement: "Inside" regions are shrunk and "Outside"
# regions are grown by the molecule's max reference-coordinate extent, so that
# a CM satisfying the adjusted constraint leaves room for the whole (randomly
# rotated) molecule to stay within the real constraint. Falls back to the
# unshrunk constraint if the margin would invert an "Inside" region.
#
_margin_adjust(c::Sphere{Inside,T}, margin::T) where {T} =
    (r = c.radius - margin; Sphere{Inside,T}(center=c.center, radius=(r > 0 ? r : c.radius), weight=c.weight))
_margin_adjust(c::Sphere{Outside,T}, margin::T) where {T} =
    Sphere{Outside,T}(center=c.center, radius=c.radius + margin, weight=c.weight)
_margin_adjust(c::Box{Inside,T}, margin::T) where {T} =
    (s = c.sides .- 2margin; Box{Inside,T}(center=c.center, sides=(all(s .> 0) ? s : c.sides), weight=c.weight))
_margin_adjust(c::Box{Outside,T}, margin::T) where {T} =
    Box{Outside,T}(center=c.center, sides=c.sides .+ 2margin, weight=c.weight)
_margin_adjust(c::Cube{Inside,T}, margin::T) where {T} =
    (s = c.side - 2margin; Cube{Inside,T}(center=c.center, side=(s > 0 ? s : c.side), weight=c.weight))
_margin_adjust(c::Cube{Outside,T}, margin::T) where {T} =
    Cube{Outside,T}(center=c.center, side=c.side + 2margin, weight=c.weight)
_margin_adjust(c::Constraint, margin) = c

# Total penalty of the point `x` against `constraints`.
function _penalty_sum(constraints::Vector{AnyConstraint{T}}, x::SVector{3,T}) where {T}
    pen = zero(T)
    for c in constraints
        pen += _constraint_dispatch(constraint_penalty, c, x)
    end
    return pen
end

# Best-of-`max_tries` uniform sample within the AABB [lo, hi], scored by total
# penalty against `constraints`; returns as soon as a zero-penalty sample is found.
function _sample_in_region(rng, lo::SVector{3,T}, hi::SVector{3,T}, constraints, max_tries::Int) where {T}
    extent = hi .- lo
    draw() = SVector{3,T}(ntuple(d -> lo[d] + rand(rng, T) * extent[d], 3))
    best = draw()
    best_pen = _penalty_sum(constraints, best)
    tries = 1
    while best_pen > zero(T) && tries < max_tries
        cm = draw()
        pen = _penalty_sum(constraints, cm)
        if pen < best_pen
            best_pen, best = pen, cm
        end
        tries += 1
    end
    return best
end

#
# Center each free structure type's reference coordinates at their own
# centroid (required for the chain rule, and for `compute_atom_positions!`'s
# `R*ref + cm` to mean what it says), oriented along their principal axes of
# inertia (see `set_reference_coordinates!`), but those of `fix_orientation`, which keep the
# orientation of their structure file. The coordinates of fixed molecules
# are those given (see `_apply_fixed_center!`). Idempotent, so calling it more than
# once is harmless — but it must run exactly once before any molecule of
# that type is ever positioned, restart or not: skipping it (e.g. for a
# `restart=true` run that skips the rest of `initialize_molecules!`) would
# leave `reference_coordinates` at the template's own raw, uncentered PDB
# coordinates, silently shifting every restarted molecule of that type by
# that offset.
#
function _center_reference_coordinates!(packmol_system::PackmolSystem)
    for st in packmol_system.structure_types
        st.fixed.fixed && continue
        if !isnothing(st.fixed_orientation)
            # the orientation of the structure file is kept: centered only
            st.reference_coordinates .-= Ref(mean(st.reference_coordinates))
            continue
        end
        R = _align_to_principal_axes!(st.reference_coordinates)
        for rc in st.rotation_constraints
            # the axis of `as_given`, in the structure file, turns with the coordinates
            rc.as_given && (rc.reference_vector = R' * rc.reference_vector)
            _set_rotation_constraint!(rc, st.reference_coordinates)
        end
    end
    return packmol_system
end

function initialize_molecules!(packmol_system::PackmolSystem{D,T}, RNG) where {D,T}
    _center_reference_coordinates!(packmol_system)

    # Determine the placement region
    has_pbc, uc, center = _typed_unitcell(packmol_system)

    # Initial placement: use a large box centered at origin (following Fortran
    # Packmol's sidemax approach) as a fallback for structure types whose
    # constraint geometry doesn't admit a direct CM sampling region (see
    # _direct_cm_region above). The constraint-only optimization that follows
    # will move molecules to feasible positions regardless of constraint type.
    sidemax = T(DEFAULT_SIDEMAX)
    max_region_tries = 30

    # Compute molecule index offset for each structure type so threads
    # can determine the correct slot without a shared counter.
    imol_offset = 0
    @_sync for st in packmol_system.structure_types
        st_offset = imol_offset
        has_direct_region, direct_region, direct_constraints = _direct_placement(st, has_pbc)
        for (_, irange) in enumerate(chunks(1:st.number_of_molecules; n=_nbatches()))
            task_seed = rand(RNG, UInt64)
            @spawn begin
                task_rng = typeof(RNG)(task_seed)
                for i in irange
                    imol_local = st_offset + i
                    if st.fixed.fixed
                        # The reference coordinates of a fixed molecule already are its atom
                        # positions (see `_apply_fixed_center!`): its position is the identity
                        packmol_system.molecule_positions[imol_local] = zero(MoleculePosition{D,T})
                    else
                        if has_pbc
                            frac = SVector{D,T}(ntuple(_ -> rand(task_rng, T) - T(0.5), D))
                            cm = SVector{D,T}(uc * frac) + center
                        elseif has_direct_region
                            lo, hi = direct_region
                            cm3 = _sample_in_region(task_rng, lo, hi, direct_constraints, max_region_tries)
                            cm = SVector{D,T}(ntuple(d -> cm3[d], D))
                        else
                            cm = SVector{D,T}(ntuple(_ -> sidemax * (T(2) * rand(task_rng, T) - one(T)), D))
                        end
                        angles = _molecule_angles(task_rng, st)
                        packmol_system.molecule_positions[imol_local] = MoleculePosition(cm, angles)
                    end
                end
            end
        end
        imol_offset += st.number_of_molecules
    end
    return packmol_system
end
