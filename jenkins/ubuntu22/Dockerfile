FROM ubuntu:22.04

ARG VECCORE_VERSION=0.8.0
ARG VECCORE_BASEURL=https://lcgpackages.web.cern.ch/tarFiles/sources

RUN export DEBIAN_FRONTEND=noninteractive \
 && apt update \
 && apt install -y --no-install-suggests \
    clang clang-11 clang-12 clang-13 clang-14 clang-format clang-tidy libclang-dev \
    cmake doxygen g++ g++-9 g++-10 g++-11 g++-12 git graphviz libxerces-c-dev llvm-dev \
    ca-certificates make ninja-build patch python3 python-is-python3 valgrind wget \
 && wget -qO- ${VECCORE_BASEURL}/VecCore-${VECCORE_VERSION}.tar.gz | tar xzf - \
 && cmake -S veccore-${VECCORE_VERSION} -B /tmp/veccore \
          -DCMAKE_INSTALL_PREFIX=/usr -DBUILD_VC=1 -DBUILD_UMESIMD=1 \
 && cmake --build /tmp/veccore --target install \
 && rm -rf veccore-${VECCORE_VERSION} /tmp/veccore \
 && useradd -m jenkins

# Use LLVM 14 for static analysis tests
ENV CMAKE_PREFIX_PATH=/usr/lib/llvm-14

USER jenkins
