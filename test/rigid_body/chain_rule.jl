@testitem "rotation derivative matrices" begin
    using Packmol: rotation_derivative_matrices, eulermat
    using StaticArrays
    using LinearAlgebra: norm

    for angles in [
        SVector(0.3, 0.7, 1.1),
        SVector(0.0, 0.0, 0.0),
        SVector(π / 3, π / 4, π / 6),
        SVector(1.5, -0.5, 2.0),
    ]
        β, γ, θ = angles
        ∂β, ∂γ, ∂θ = rotation_derivative_matrices(angles)

        h = 1e-7
        num_∂β = (eulermat(β + h, γ, θ) - eulermat(β - h, γ, θ)) / (2h)
        num_∂γ = (eulermat(β, γ + h, θ) - eulermat(β, γ - h, θ)) / (2h)
        num_∂θ = (eulermat(β, γ, θ + h) - eulermat(β, γ, θ - h)) / (2h)

        @test norm(∂β - num_∂β) < 1e-6
        @test norm(∂γ - num_∂γ) < 1e-6
        @test norm(∂θ - num_∂θ) < 1e-6
    end
end

@testitem "gradient chain rule 3D" setup=[TestFiles] begin
    using Packmol
    using Packmol: InteratomicDistanceFG, compute_bounding_box, compute_atom_positions!,
        initialize_molecules!, fg!, read_packmol_input, MoleculePosition, adjust_constraints!
    using StaticArrays
    using LinearAlgebra: norm
    import CellListMap
    using CellListMap: ParticleSystem
    using Random

    input_file = TestFiles.test_file("input_files/water_box_small.inp")
    ps = read_packmol_input(input_file; D=3, T=Float64)

    rng = Random.MersenneTwister(42)
    initialize_molecules!(ps, rng)

    D = 3; T = Float64
    natoms = length(ps.atoms)

    atom_positions = Vector{SVector{D,T}}(undef, natoms)
    compute_atom_positions!(atom_positions, ps.molecule_positions, ps)

    lo, hi = compute_bounding_box(atom_positions)
    box_size = hi - lo
    unitcell = T(3) * box_size
    tol = ps.tolerance
    packing_tol = tol + tol / 10
    volume = prod(unitcell)
    ncells = min(volume / packing_tol^D, natoms)
    cutoff = max(packing_tol, (volume / ncells)^(one(T) / D))

    fg_output = InteratomicDistanceFG{D,T}(ps)
    cl_system = ParticleSystem(
        xpositions=atom_positions,
        unitcell=unitcell,
        cutoff=cutoff,
        output=fg_output,
        output_name=:fg,
        parallel=false,
    )

    free_mol_indices = collect(1:ps.nmols)

    x = copy(reinterpret(T, ps.molecule_positions))
    g = zeros(length(x))
    f = fg!(g, x, cl_system, ps, atom_positions, free_mol_indices)
    g_analytical = copy(g)

    # Numerical gradient via central finite differences
    h = 1e-5
    g_num = zeros(length(x))
    for i in eachindex(x)
        x_save = x[i]
        x[i] = x_save + h
        g_tmp = zeros(length(x))
        f_plus = fg!(g_tmp, x, cl_system, ps, atom_positions, free_mol_indices)
        x[i] = x_save - h
        f_minus = fg!(g_tmp, x, cl_system, ps, atom_positions, free_mol_indices)
        x[i] = x_save
        g_num[i] = (f_plus - f_minus) / (2h)
    end

    @test maximum(abs.(g_analytical - g_num)) < 1e-3
    @test norm(g_analytical) > 0  # nonzero gradients
    @test norm(g_analytical - g_num) / norm(g_num) < 1e-4
end

@testitem "gradient chain rule 2D" begin

end

@testitem "fix_orientation: a bilayer of lipids of fixed orientation" begin
    using LinearAlgebra: norm
    using StaticArrays: SVector
    using Statistics: mean
    import PDBToolsBase
    # POPC, with the axis from the chain ends to the head (atom 1) along +z in its file
    popc = joinpath(Packmol.RecipesDirectory, "lipids", "popc.pdb")
    ref = [SVector{3,Float64}(PDBToolsBase.position(at)) for at in PDBToolsBase.read_pdb(popc)]
    ref .-= Ref(mean(ref))
    natoms = length(ref)
    nlipids = 16
    # The upper leaflet as in the file (heads up), the lower one turned by π about x (heads down)
    upper = structure_type(popc; number=nlipids,
        constraints=[InsideBox([0.0, 0.0, 0.0], [40.0, 40.0, 34.0])], fix_orientation=true)
    lower = structure_type(popc; number=nlipids,
        constraints=[InsideBox([0.0, 0.0, -34.0], [40.0, 40.0, 0.0])], fix_orientation=(π, 0.0, 0.0))
    sys = PackmolSystem([upper, lower]; tolerance=2.0, output=tempname() * ".pdb")
    redirect_stdio(stdout=devnull, stderr=devnull) do
        packmol(sys)
    end
    @test sys.status == :packing_ready
    x = [SVector{3,Float64}(PDBToolsBase.position(at)) for at in get_atoms(sys)]
    R = Packmol.eulermat(π, 0.0, 0.0)
    for imol in 1:2nlipids
        xmol = x[(imol-1)*natoms+1:imol*natoms]
        xmol .-= Ref(mean(xmol))
        # every molecule in the orientation of its leaflet (to the precision of the
        # coordinates of the atoms, Float32)
        expected = imol <= nlipids ? ref : [R * r for r in ref]
        @test maximum(norm.(xmol .- expected)) < 1e-4
        # heads up in the upper leaflet, down in the lower one
        @test (xmol[1][3] > 0) == (imol <= nlipids)
    end
    # The angles are not changed by the packing
    @test all(mp.angles == SVector(0.0, 0.0, 0.0) for mp in sys.molecule_positions[1:nlipids])
    @test all(mp.angles == SVector(π, 0.0, 0.0) for mp in sys.molecule_positions[nlipids+1:end])
    # Julia API errors
    @test_throws ArgumentError structure_type(popc; number=1, fix_orientation=(0.0, 1.0))
    @test_throws ArgumentError structure_type(popc; number=1, fix_orientation=true,
        fixed=([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]))
    @test_throws ArgumentError structure_type(popc; number=1, fix_orientation=true,
        constrain_rotation=Dict(:z => (0.0, 10.0)))
    flexible = flexible_structure_type(popc; number=1, rotatable=[(4, 5)], fix_orientation=true)
    @test_throws ArgumentError PackmolSystem([flexible]; tolerance=2.0, output=tempname() * ".pdb")
end

@testitem "free_rotations: anthracene over a graphene sheet" begin
    using LinearAlgebra: norm, normalize, cross
    using StaticArrays: SVector
    import PDBToolsBase
    data = joinpath(Packmol.RecipesDirectory, "test", "data")
    anthracene = joinpath(data, "anthracene.pdb")
    graphene = joinpath(data, "graphene.pdb")
    # Anthracene, flat in the xy plane of its file, turning about z only
    nant = 16
    gra = structure_type(graphene; number=1, fixed=((0.0, 0.0, 0.0), (0.0, 0.0, 0.0)))
    ant = structure_type(anthracene; number=nant, free_rotations=:z,
        constraints=[InsideBox([0.0, 0.0, 3.3], [34.0, 34.0, 3.7])])
    @test ant.free_rotations == SVector(false, false, true)
    @test ant.fixed_orientation == zeros(3)
    @test occursin("free rotations: z", sprint(show, MIME"text/plain"(), ant))
    sys = PackmolSystem([gra, ant]; tolerance=2.0, output=tempname() * ".pdb")
    redirect_stdio(stdout=devnull, stderr=devnull) do
        packmol(sys)
    end
    @test sys.status == :packing_ready
    at = get_atoms(sys)[gra.natoms+1:end]
    x = [SVector{3,Float64}(PDBToolsBase.position(a)) for a in at]
    # every molecule flat (its plane normal along z), and the long axes in many directions
    long_axis = Float64[]
    for imol in 1:nant
        xmol = x[(imol-1)*24+1:imol*24]
        n = normalize(cross(xmol[14] - xmol[1], xmol[7] - xmol[1]))
        @test abs(n[3]) > 1 - 1e-6
        v = xmol[3] - xmol[12]
        push!(long_axis, mod(atand(v[2], v[1]), 180))
    end
    @test maximum(long_axis) - minimum(long_axis) > 90
    # only the angle about z changed
    free = sys.molecule_positions[end-nant+1:end]
    @test all(mp.angles[1] == 0 && mp.angles[2] == 0 for mp in free)
    @test length(unique(mp.angles[3] for mp in free)) == nant
    # several axes
    st = structure_type(anthracene; number=1, free_rotations=[:x, :z])
    @test st.free_rotations == SVector(true, false, true)
    # Julia API errors
    @test_throws ArgumentError structure_type(anthracene; number=1, free_rotations=:w)
    @test_throws ArgumentError structure_type(anthracene; number=1, free_rotations=:z, fix_orientation=true)
    @test_throws ArgumentError structure_type(anthracene; number=1, free_rotations=:z,
        fixed=([0.0, 0.0, 0.0], [0.0, 0.0, 0.0]))
    @test_throws ArgumentError structure_type(anthracene; number=1, free_rotations=:z,
        constrain_rotation=Dict(:z => (0.0, 10.0)))
    popc = joinpath(Packmol.RecipesDirectory, "lipids", "popc.pdb")
    flexible = flexible_structure_type(popc; number=1, rotatable=[(4, 5)], free_rotations=:z)
    @test_throws ArgumentError PackmolSystem([flexible]; tolerance=2.0, output=tempname() * ".pdb")
end
