#
# Builds the `packmol` executable with `juliac` (JuliaC.jl): a trimmed, relocatable
# bundle, with the executable in `<outdir>/bin` and the libraries it needs in
# `<outdir>/lib` (on Windows everything is in `<outdir>/bin`).
#
# Usage, from the root of the repository:
#
#     julia --project=juliac -e 'using Pkg; Pkg.instantiate()'
#     julia --project=juliac juliac/build.jl [outdir]
#
# `outdir` defaults to `juliac/build`. Requires Julia ≥ 1.13 (with 1.12 the bodies of
# spawned tasks are not compiled into the executable) and a C compiler (gcc or clang on
# Linux and macOS; on Windows JuliaC downloads MinGW). See the `juliac --trim`
# section of CLAUDE.md for what the code must satisfy to compile.
#
# With `PACKMOL_BUNDLE=false`, the executable is linked against the libraries of the Julia
# that builds it, instead of bundling a copy of them, and is left in `<outdir>` (e.g. for
# package managers that provide Julia).
#
using JuliaC: ImageRecipe, LinkRecipe, BundleRecipe, compile_products, link_products, bundle_products

const repo = dirname(@__DIR__)
const outdir = abspath(isempty(ARGS) ? joinpath(@__DIR__, "build") : ARGS[1])
const bundled = get(ENV, "PACKMOL_BUNDLE", "true") != "false"

VERSION >= v"1.13" || error("building the executable requires Julia ≥ 1.13 (running $VERSION)")

image = ImageRecipe(
    output_type="--output-exe",
    file=joinpath(@__DIR__, "app.jl"),
    project=repo,
    trim_mode="safe",
    # All the threads of the CPUs available (the number used is set by `-t`, `nthreads` or
    # JULIA_NUM_THREADS, see src/CLI.jl), and no interactive thread: on a single core, the
    # idle interactive thread makes the packing up to 3 times slower.
    jl_options=Dict("threads" => "auto,0"),
    verbose=true,
)
link = LinkRecipe(
    image_recipe=image,
    outname=joinpath(outdir, "packmol"), # moved to bin/ (".exe" added on Windows)
    rpath=bundled ? "@bundle" : "@julia",
)
bundle = BundleRecipe(link_recipe=link, output_dir=bundled ? outdir : nothing)

# No precompilation workload, and no Julia-only constraints (see `_executable_build` in
# src/Packmol.jl)
ENV["PACKMOL_EXECUTABLE_BUILD"] = "true"

rm(outdir; force=true, recursive=true)
compile_products(image)
link_products(link)
bundle_products(bundle)
println("packmol executable built in $outdir")
