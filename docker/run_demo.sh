#!/bin/bash
# Run PBDS.jl's test suite (the paper's example notebooks, without plotting) headless,
# through docker/run_tests.jl (same notebooks and assertions as test/runtests.jl, see there).
# Set PBDS_UPSTREAM_TESTS=1 to run the unmodified test/runtests.jl instead.
# Prints "[demo] RESULT: PASS" when every testset passes, "[demo] RESULT: FAIL" otherwise.
set -u
cd /opt/PBDS || exit 1
if [ "${PBDS_UPSTREAM_TESTS:-0}" = "1" ]; then
    script=test/runtests.jl
else
    script=docker/run_tests.jl
fi
xvfb-run -a -s '-screen 0 1024x768x24' julia --color=no "$script" no_plots
status=$?
if [ "$status" -eq 0 ]; then
    echo "[demo] RESULT: PASS"
else
    echo "[demo] RESULT: FAIL (julia exit code $status)"
fi
exit "$status"
