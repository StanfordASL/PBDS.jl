#!/bin/bash
# Run one example notebook headless (no plots), e.g.:
#   run_notebook.sh R7Arm_DynamicMugGrasping          (from examples/PBDS)
#   run_notebook.sh RMPflow/S2_To_R1Attractor_S2Damping_ConsistencyTest
# Cells that use the MeshCat visualizer (`mvis`, R7 arm notebook only) are skipped, see
# docker/run_tests.jl. The SO(3) notebooks are not plot-guarded upstream and stop at their
# video/HTML display cells outside Jupyter.
set -eu
name="${1:?usage: run_notebook.sh <notebook name without .ipynb>}"
case "$name" in
    */*) nb="/opt/PBDS/examples/${name}.ipynb" ;;
    *)   nb="/opt/PBDS/examples/PBDS/${name}.ipynb" ;;
esac
cd /opt/PBDS
NB="$nb" xvfb-run -a -s '-screen 0 1024x768x24' julia --color=no -e '
    const no_plots = true
    using NBInclude
    NBInclude.nbinclude(Main, ENV["NB"]; regex=r"^(?![\s\S]*mvis)")
    println("[notebook] finished ", basename(ENV["NB"]))'
