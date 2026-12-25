# Replication image (not by the authors) for
#   Li, Walker, Hammoud, Zhao, Huang, "Partial-to-Full Registration based on
#   Gradient-SDF for Computer-Assisted Orthopedic Surgery", ICRA 2025.
# The MATLAB code runs unchanged in GNU Octave; docker/shims/ adds the MATLAB
# functions that Octave lacks.
#
# Build:  docker build -t osrr/utstianchengli__bone-registration-for-caos:demo .
# Run:    docker run --rm osrr/utstianchengli__bone-registration-for-caos:demo
# Start-pose test (longer):
#         docker run --rm osrr/utstianchengli__bone-registration-for-caos:demo docker/run_demo.sh sensitivity
# Keep the figures and result.csv: mkdir -p out && add
#         --user "$(id -u):$(id -g)" -v "$PWD/out:/out" -e OUT_DIR=/out
FROM ubuntu:24.04

RUN apt-get update \
 && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      octave xvfb xauth libgl1-mesa-dri fonts-freefont-otf \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /work
COPY . /work
RUN useradd --create-home demo && chmod -R a+rX /work && chmod a+x docker/run_demo.sh
USER demo
CMD ["docker/run_demo.sh"]
