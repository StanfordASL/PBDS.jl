# Headless test driver for the Docker image, equivalent to test/runtests.jl (same notebooks,
# same assertions and tolerances) with two differences needed with today's package registry:
#   1. every notebook is included into its own fresh module instead of all into Main, so
#      `using GeometryTypes` (R7 arm notebook) does not clash with Makie's FRect/Rect exports
#      in the notebooks that follow;
#   2. in R7Arm_DynamicMugGrasping the MeshCat visualization cells (those using `mvis`) are
#      skipped: they build GeometryTypes shapes, which MeshCat >= 0.12 no longer accepts, and
#      MeshCat 0.11 cannot be co-installed with the Makie version the notebooks need.
# The simulation/control cells of every notebook run unchanged.
using Test, NBInclude, LinearAlgebra

const no_plots = true   # notebooks check isdefined(Main, :no_plots) before plotting
const pbds_dir = normpath(joinpath(@__DIR__, ".."))
const PBDS_dir = joinpath(pbds_dir, "examples", "PBDS")
const RMP_dir = joinpath(pbds_dir, "examples", "RMPflow")
const skip_vis = r"^(?![\s\S]*mvis)"

function run_notebook(path; regex=r"")
    m = Module(gensym(splitext(basename(path))[1]))
    Core.eval(m, :(using LinearAlgebra))
    NBInclude.nbinclude(m, path; regex=regex)
    return m
end

@testset "Examples" begin
    name = "R7Arm_DynamicMugGrasping"
    @testset "$name" begin
        m = run_notebook(joinpath(PBDS_dir, "$name.ipynb"); regex=skip_vis)
        err = Core.eval(m, :(root.children[end-1].children[3].traj_log.x[end][1]))
        println("[demo] $name: final grasp attractor distance = $err (tol 5e-3)")
        @test err < 5e-3
        Core.eval(m, quote
            robot_coord_rep = ChartRep()
            traj = propagate_tasks(xm, vm, root, CM, Time, dt, robot_coord_rep, state, cache,
                mugparams; time_dep, log_tasks=true)
        end)
        err = Core.eval(m, :(root.children[end-1].children[3].traj_log.x[end][1]))
        println("[demo] $name (ChartRep): final grasp attractor distance = $err (tol 5e-3)")
        @test err < 5e-3
    end

    names = ["R1_To_R1PointPositionAttractor",
             "R2_To_R1PointDistanceAttractor_S1Damping",
             "R2_To_R1PointDistanceAttractor_S1Damping_R1BoxAvoidance",
             "R2_To_R1PointDistanceAttractor_S1Damping_R1SphereAvoidance",
             "R2_To_R2PointPositionAttractor",
             "R3_To_R1PointDistanceAttractor_S2Damping_R1BoxAvoidance",
             "R3_To_R1PointDistanceAttractor_S2Damping_R1SphereAvoidance",
             "S2_To_R1Attractor_S2Damping_R1ObstacleAvoidance"]
    for name in names
        @testset "$name" begin
            m = run_notebook(joinpath(PBDS_dir, "$name.ipynb"))
            ε = 5e-2
            errs = Core.eval(m, :([norm(traj.xm[end] - xm_goal) for traj in trajs]))
            println("[demo] $name: $(length(errs)) trajectories, max final goal error = ",
                    maximum(errs), " (tol $ε)")
            @test all(errs .< ε)
            if name == "R3_To_R1PointDistanceAttractor_S2Damping_R1SphereAvoidance"
                for rep in (:ChartRep, :EmbRep)
                    e = Core.eval(m, quote
                        traj = propagate_tasks(xm, vm, tasks, CM, CNs, Time, dt, $rep();
                                               log_tasks=true)
                        norm(traj.xm[end] - xm_goal)
                    end)
                    println("[demo] $name ($rep): final goal error = $e")
                    @test e < ε
                end
            end
        end
    end

    name = "S2_To_R1Attractor_S2Damping_ConsistencyTest"
    @testset "$name" begin
        Δ(m) = Core.eval(m, quote
            sum(@. norm(traj_north.xm - traj_south.xm)) +
            sum(@. norm(traj_south.xm - traj_switching.xm)) +
            sum(@. norm(traj_switching.xm - traj_north.xm))
        end)
        m = run_notebook(joinpath(PBDS_dir, "$name.ipynb"))
        Δx = Δ(m)
        goal = Core.eval(m, :(norm(traj_north.xm[end] - xm_goal)))
        println("[demo] $name PBDS: chart-switching discrepancy = $Δx (expect < 1e-4), goal error = $goal")
        @test Δx < 1e-4
        @test goal < 5e-3

        m = run_notebook(joinpath(RMP_dir, "$name.ipynb"))
        Δx = Δ(m)
        goal = Core.eval(m, :(norm(traj_north.xm[end] - xm_goal) + norm(traj_south.xm[end] - xm_goal) +
                              norm(traj_switching.xm[end] - xm_goal)))
        println("[demo] $name RMPflow: chart-switching discrepancy = $Δx (expect > 1e3), goal error sum = $goal")
        @test Δx > 1e3
        @test goal < 5e-3
    end
end
