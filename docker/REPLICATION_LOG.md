---
venue: ICRA
year: 2021
repo: StanfordASL__PBDS.jl
url: https://github.com/StanfordASL/PBDS.jl
commit: bd14433
paper: Composable Geometric Motion Policies using Multi-Task Pullback Bundle Dynamical Systems
languages: Julia (Jupyter notebooks for all examples)
ros: none
upstream_docker: none
replication_files: Dockerfile, docker/setup_env.jl, docker/run_tests.jl, docker/run_demo.sh, docker/run_notebook.sh
base_image: julia:1.5.3
gpu_required: "no"
data: none (all examples are synthetic; Panda URDF bundled)
demo: "headless run of the upstream test suite's 11 example notebooks (R1/R2/R3/S2 attractor + damping + obstacle avoidance, 7-DoF Panda dynamic mug grasping, PBDS vs RMPflow chart-consistency test) with the upstream assertions, under Xvfb"
run_command: docker build --progress=plain -t osrr/stanfordasl__pbds.jl:demo . && docker run --rm --name osrr_pbds --cpus=3 -e NVIDIA_VISIBLE_DEVICES=void osrr/stanfordasl__pbds.jl:demo
result: partial
result_detail: "16/16 upstream assertions pass in 4.5 min (CPU): Panda mug grasp final attractor distance 2.1e-3 (tol 5e-3); 8 toy notebooks 24-81 trajectories each, max goal error 0.002-0.044 (tol 0.05); S2 chart-switching discrepancy PBDS 3.4e-5 vs RMPflow 2334 (paper's consistency claim); task_acceleration 0.9 ms; RESULT: PASS"
fixes: "General registry frozen at 2021-02-23 (no Manifest upstream); AbstractPlotting pinned to 0.14 (notebooks use pre-0.15 scene[Axis] API); Debian buster apt sources moved to archive.debian.org; package setup under Xvfb (GLFW/GLMakie build probe disables rendering otherwise); env includes PBDS [deps] too (notebooks import them directly); own test driver: one module per notebook (GeometryTypes vs Makie export clash) and R7 MeshCat visualization cells skipped (need MeshCat<=0.11, not co-installable)"
image_size: 1.78 GB
build_minutes: 8
work_minutes: 95
date: "2026-12-13"
---

## Summary

PBDS.jl is a pure-Julia library (no ROS, no GPU, no neural networks). Its test suite
(`test/runtests.jl`) runs the paper's example notebooks through NBInclude with plotting
disabled and checks convergence/consistency. The image uses the exact Julia version of the
notebooks (1.5.3) and resolves packages against the General registry as of the last upstream
commit (2021-02-23). With two minimal workarounds in a replication-only test driver
(`docker/run_tests.jl`, same notebooks, same assertions and tolerances) all 16 assertions
pass, including the 7-DoF Franka Panda dynamic mug-grasping example and the paper's key
claim that PBDS is chart-consistent while RMPflow is not (S^2 chart-switching discrepancy
3.4e-5 vs 2334). The unmodified `test/runtests.jl` is still available with
`-e PBDS_UPSTREAM_TESTS=1` (see Limitations for what it does).

## Repository

- `src/` — manifolds (R^n, S^n with stereographic charts, SO(3) with exponential-map charts,
  products), task maps, task types (Attractor, Damping, CollisionAvoidance, VelocityLimiter),
  metrics/forces/connections, PBDS and RMPflow accelerations, task trees, RK4 propagation.
- `examples/PBDS/*.ipynb` (12), `examples/RMPflow/*.ipynb` (1); `urdf/panda/` Panda URDFs.
- `test/runtests.jl` — runs 11 notebooks (all but the two SO(3) ones) with `no_plots`.
- No Manifest.toml, no Dockerfile; CI used `julia-actions` "1" + xvfb.

## Steps

1. Read README, Project.toml, CI workflow, tests and notebooks. Notebook kernelspec says
   Julia 1.5.3; no Manifest is tracked, so packages were resolved from a snapshot of the
   General registry at commit a40e083 (2021-02-23T02:38Z, right after the last upstream
   commit), downloaded as a tarball into the depot as a plain directory (Pkg never updates it).
2. Build 1: `julia:1.5.3` is Debian buster; `apt-get update` -> `404 Not Found` on
   deb.debian.org buster. Fix: sources.list -> archive.debian.org.
3. Build 2: GLFW build step `X11: The DISPLAY environment variable is missing`, then
   GLMakie precompile `UndefVarError: to_gl_text not defined` (GLMakie disables its OpenGL
   code when the build-time probe fails). Fix: run the environment setup under `xvfb-run`.
4. Build 3: `Package MeshCatMechanisms not found`: the notebooks `using` PBDS's own deps
   (Pkg.test's sandbox includes them). Fix: env = PBDS (dev) + [deps] + [extras].
5. First demo run (unmodified runtests.jl, resolved Makie 0.12/AbstractPlotting 0.15.19,
   MeshCat 0.13): 10/10 testsets errored, all in visualization setup code executed even with
   `no_plots`: `no method matching Object(::GeometryTypes.HyperRectangle, ...)` (R7 arm,
   MeshCat >= 0.12 is GeometryBasics-only), `FRect3D/Rect not defined` (both GeometryTypes,
   loaded into Main by the R7 notebook, and Makie export them), `no method matching
   getindex(::Scene, ::Type{Axis})` and `current_axis(::Nothing)` (AbstractPlotting 0.15 API).
   The simulations themselves ran (R7 benchmark printed 895 us per task_acceleration).
6. Tried pinning MeshCat 0.11 + MeshCatMechanisms 0.7 + AbstractPlotting 0.14: unsatisfiable
   (GeometryTypes/ColorTypes/FixedPointNumbers chain). AbstractPlotting 0.14 alone resolves
   (Makie 0.11.2, GLMakie 0.1.23) -> pinned in `docker/setup_env.jl`.
7. Wrote `docker/run_tests.jl`: same notebooks, assertions and tolerances as
   `test/runtests.jl`, but each notebook nbincluded into a fresh module, and in the R7 notebook
   the 4 MeshCat cells referencing `mvis` skipped via NBInclude's `regex`. It also prints the
   measured errors. Build 5 + run: 16/16 pass.
8. Extra: the two SO(3) notebooks (not in the test suite, not `no_plots`-guarded) run their
   dynamics but then try to record an mp4 and `display("text/html", ...)`, which fails outside
   Jupyter (`no method matching show(::PipeEndpoint, ::MIME"text/html", ::String)`).

Resources: all containers run with `--cpus=3`, `-e NVIDIA_VISIBLE_DEVICES=void`,
`JULIA_NUM_THREADS=1` (Julia 1.5 precompiles serially, so at most 1 build job). `docker build`
has no `--cpus` option; the build is single-threaded Julia precompilation.

## Result

```
[demo] R7Arm_DynamicMugGrasping: final grasp attractor distance = 0.002093456572359593 (tol 5e-3)
[demo] R7Arm_DynamicMugGrasping (ChartRep): final grasp attractor distance = 0.002093456572359593 (tol 5e-3)
[demo] R1_To_R1PointPositionAttractor: 24 trajectories, max final goal error = 0.04105536463774346 (tol 0.05)
[demo] R2_To_R1PointDistanceAttractor_S1Damping: 36 trajectories, max final goal error = 0.02903052673943478 (tol 0.05)
[demo] R2_To_R1PointDistanceAttractor_S1Damping_R1BoxAvoidance: 81 trajectories, max final goal error = 0.033517844690549456 (tol 0.05)
[demo] R2_To_R1PointDistanceAttractor_S1Damping_R1SphereAvoidance: 81 trajectories, max final goal error = 0.029682368895654662 (tol 0.05)
[demo] R2_To_R2PointPositionAttractor: 36 trajectories, max final goal error = 0.029030526739434785 (tol 0.05)
[demo] R3_To_R1PointDistanceAttractor_S2Damping_R1BoxAvoidance: 64 trajectories, max final goal error = 0.040570862548041216 (tol 0.05)
[demo] R3_To_R1PointDistanceAttractor_S2Damping_R1SphereAvoidance: 64 trajectories, max final goal error = 0.04367506094121834 (tol 0.05)
[demo] R3_To_R1PointDistanceAttractor_S2Damping_R1SphereAvoidance (ChartRep): final goal error = 0.036971159764029295
[demo] R3_To_R1PointDistanceAttractor_S2Damping_R1SphereAvoidance (EmbRep): final goal error = 0.036971159764029295
[demo] S2_To_R1Attractor_S2Damping_R1ObstacleAvoidance: 49 trajectories, max final goal error = 0.0023906335397837265 (tol 0.05)
[demo] S2_To_R1Attractor_S2Damping_ConsistencyTest PBDS: chart-switching discrepancy = 3.4367995821227465e-5 (expect < 1e-4), goal error = 0.0002007191184380599
[demo] S2_To_R1Attractor_S2Damping_ConsistencyTest RMPflow: chart-switching discrepancy = 2333.5513027819434 (expect > 1e3), goal error sum = 0.003307665317728504
Test Summary: | Pass  Total
Examples      |   16     16
[demo] RESULT: PASS
```

Total run time 271 s with `--cpus=3` (most of it JIT compilation of Makie/notebook code).
`@btime task_acceleration(...)` for the Panda task tree: ~0.9 ms (895-901 us).

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/StanfordASL__PBDS.jl.git
cd StanfordASL__PBDS.jl
docker build --progress=plain -t osrr/stanfordasl__pbds.jl:demo .
docker run --rm --cpus=3 osrr/stanfordasl__pbds.jl:demo                    # test driver, RESULT line
docker run --rm -e PBDS_UPSTREAM_TESTS=1 osrr/stanfordasl__pbds.jl:demo    # unmodified test/runtests.jl
docker run --rm osrr/stanfordasl__pbds.jl:demo /opt/PBDS/docker/run_notebook.sh R7Arm_DynamicMugGrasping
```

(On hosts whose default Docker runtime is `nvidia`, add `-e NVIDIA_VISIBLE_DEVICES=void`.)

## Limitations / notes

- The demo uses `docker/run_tests.jl` rather than the unmodified `test/runtests.jl`; the
  differences are isolation of notebooks in separate modules and skipping the 4 MeshCat
  visualization cells of the R7 arm notebook. No numerical code or tolerance is changed.
- The unmodified `test/runtests.jl` (`-e PBDS_UPSTREAM_TESTS=1`) in this image gives
  1 passed / 9 errored: the R7 notebook fails at its MeshCat cells (`no method matching
  Object(::GeometryTypes.HyperRectangle, ...)`) and, because it loads GeometryTypes into
  `Main`, every later notebook fails with `UndefVarError: FRect/FRect3D/Rect not defined`
  (ambiguous exports with Makie). Only R2 sphere-avoidance passes. All errors are in
  visualization code; this is environment rot (the authors' unrecorded Manifest), not the method.
- Plots/animations (Makie videos, MeshCat browser viewer) are not produced; the SO(3)
  notebooks are not part of the test suite and fail at their video/HTML display cells
  outside Jupyter after the dynamics have run.
- The paper's hardware experiments (Panda arm) and timing comparisons are not reproduced;
  only the simulated examples shipped in the repository.
- Package versions: Julia 1.5.3, Makie 0.11.2 / AbstractPlotting 0.14.4 / GLMakie 0.1.23,
  MeshCat 0.13.2, MeshCatMechanisms 0.8.0, RigidBodyDynamics 2.3.1, GeometryBasics 0.3.9,
  StaticArrays 0.12.5, ForwardDiff 0.10.16 (registry snapshot 2021-02-23).

## Reviewer note (2026-12-13)

Downgraded from success to partial. The paper's example notebooks pass the authors' own test assertions and tolerances. The S2 chart-switching result (PBDS 3.4e-5 vs RMPflow 2334) supports the paper's consistency claim. But the PASS comes from a modified copy of test/runtests.jl, which isolates each notebook in a module and skips 4 MeshCat cells. Unmodified, upstream's test file gives 1 passed and 9 errored, all in visualization code. The paper's timing comparisons and hardware experiments were not reproduced, and no figure or table number was compared.
