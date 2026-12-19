# Recipe for a "box" (Docker image) with PeleC RDE2D already compiled for H100 GPUs.
# Stage 1 compiles; stage 2 keeps only the program + libraries (smaller image).
FROM nvidia/cuda:12.4.1-devel-ubuntu22.04 AS build
RUN apt-get update && DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends \
      git make cmake g++ python3 ca-certificates && rm -rf /var/lib/apt/lists/*

# Same PeleC version as ~/Desktop/PeleC/PeleC (commit of 10 Dec 2026)
ARG PELEC_COMMIT=4693c5e094a45b5c54c70347c96928f93f1af91f
RUN git clone https://github.com/Pele-Suite/PeleC.git /opt/PeleC && cd /opt/PeleC \
 && git checkout $PELEC_COMMIT && git submodule update --init --recursive --depth 1

COPY RDE2D /opt/PeleC/Exec/RDE2D
WORKDIR /opt/PeleC/Exec/RDE2D
ARG OPTS="USE_CUDA=TRUE CUDA_ARCH=90 USE_MPI=FALSE COMP=gnu"
RUN make TPL $OPTS && make -j4 $OPTS
RUN mkdir -p /opt/pelec/lib && cp PeleC2d.gnu.CUDA.ex /opt/pelec/ \
 && cp -L ../../Submodules/PelePhysics/ThirdParty/INSTALL/*/lib/*.so* /opt/pelec/lib/

FROM nvidia/cuda:12.4.1-runtime-ubuntu22.04
COPY --from=build /opt/pelec /opt/pelec
ENV PATH=/opt/pelec:$PATH \
    LD_LIBRARY_PATH=/opt/pelec/lib:$LD_LIBRARY_PATH
# Fail the image build if any library is missing (libcuda comes from the GPU machine)
RUN ! (ldd /opt/pelec/PeleC2d.gnu.CUDA.ex | grep 'not found' | grep -v libcuda)
