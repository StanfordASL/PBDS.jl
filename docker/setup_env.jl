# Build the Julia environment used by the Docker image. It mirrors the sandbox that
# `Pkg.test()` would create: PBDS.jl (developed from /opt/PBDS) plus its [deps] (the
# notebooks `using` them directly) plus the test-only [extras] of Project.toml.
using Pkg

const pbds_dir = get(ENV, "PBDS_DIR", "/opt/PBDS")
const env_dir = get(ENV, "JULIA_PROJECT", "/opt/pbds_env")

Pkg.activate(env_dir)
Pkg.develop(PackageSpec(path=pbds_dir))

project = Pkg.TOML.parsefile(joinpath(pbds_dir, "Project.toml"))
pkgs = sort(unique(vcat(collect(keys(project["deps"])), collect(keys(project["extras"])))))
println("Adding dependencies: ", join(pkgs, ", "))
Pkg.add(pkgs)

# The notebooks use the pre-0.15 AbstractPlotting API (`scene[Axis]`, `Axis` = Axis3D);
# AbstractPlotting 0.15 (Jan 2021) renamed LAxis to Axis. Pin 0.14 (=> Makie 0.11.2).
Pkg.add(PackageSpec(name="AbstractPlotting", version="0.14"))
Pkg.status()
