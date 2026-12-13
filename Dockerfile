# PBDS.jl (Pullback Bundle Dynamical Systems, ICRA 2021) in Julia 1.5.3, headless.
#
# Build:   docker build -t pbds .
#
# Run the paper's example notebooks with the upstream test assertions (no plots, under Xvfb,
# via docker/run_tests.jl); prints "[demo] RESULT: PASS" or "[demo] RESULT: FAIL":
#          docker run --rm -e NVIDIA_VISIBLE_DEVICES=void pbds
# Same with the unmodified test/runtests.jl (fails in visualization code, see run_tests.jl):
#          docker run --rm -e PBDS_UPSTREAM_TESTS=1 pbds
#
# Run a single example notebook (headless, no plots), e.g. the 7-DoF Panda mug grasping:
#          docker run --rm pbds /opt/PBDS/docker/run_notebook.sh R7Arm_DynamicMugGrasping
#
# Interactive Julia with PBDS and all example dependencies loaded:
#          docker run --rm -it pbds julia
#
# Notes:
#  - The repo ships no Manifest.toml, so packages are resolved against a snapshot of the
#    Julia General registry taken on the date of the last upstream commit (2021-02-23).
#    Resolving against today's registry pulls Makie/GLMakie versions whose API differs
#    from the one used in the notebooks; AbstractPlotting is further pinned to 0.14.
#  - Makie (GLMakie) needs an OpenGL context at load time, hence Xvfb + Mesa.
#  - JULIA_NUM_THREADS defaults to 1 (tested with docker run --cpus=3).

FROM julia:1.5.3

ARG GENERAL_REGISTRY_COMMIT=a40e083824311dd613f3159bdd26095fbac82d2f

ENV DEBIAN_FRONTEND=noninteractive \
    JULIA_DEPOT_PATH=/opt/julia-depot \
    JULIA_PROJECT=/opt/pbds_env \
    JULIA_NUM_THREADS=1

# Debian buster is end-of-life: use the archive mirror.
RUN printf 'deb http://archive.debian.org/debian buster main\ndeb http://archive.debian.org/debian-security buster/updates main\n' \
        > /etc/apt/sources.list \
    && apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates curl git unzip xvfb xauth \
        libgl1-mesa-dri libgl1-mesa-glx libglu1-mesa \
        libxrandr2 libxinerama1 libxcursor1 libxi6 libxext6 libxxf86vm1 \
        python3 \
    && rm -rf /var/lib/apt/lists/*

# Frozen General registry (plain directory, not a git clone, so Pkg never updates it).
RUN mkdir -p "$JULIA_DEPOT_PATH/registries" \
    && curl -fsSL "https://github.com/JuliaRegistries/General/archive/${GENERAL_REGISTRY_COMMIT}.tar.gz" \
       | tar -xz -C "$JULIA_DEPOT_PATH/registries" \
    && mv "$JULIA_DEPOT_PATH/registries/General-${GENERAL_REGISTRY_COMMIT}" "$JULIA_DEPOT_PATH/registries/General"

COPY . /opt/PBDS

# Environment = PBDS (dev) + its [deps] + the [extras] test dependencies of Project.toml.
# Under Xvfb: GLFW/GLMakie build scripts probe OpenGL and disable rendering code otherwise.
RUN xvfb-run -a -s "-screen 0 1024x768x24" julia /opt/PBDS/docker/setup_env.jl \
    && xvfb-run -a -s '-screen 0 1024x768x24' julia -e 'using Pkg; Pkg.precompile(); using PBDS, Makie, Plots, MeshCatMechanisms, NBInclude' \
    && useradd -m -u 1000 pbds \
    && chown -R pbds:pbds "$JULIA_DEPOT_PATH" /opt/pbds_env /opt/PBDS

USER pbds
WORKDIR /opt/PBDS
CMD ["/opt/PBDS/docker/run_demo.sh"]
