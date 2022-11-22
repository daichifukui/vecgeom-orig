FROM cern/cc7-base

ARG VECCORE_VERSION=0.8.0
ARG VECCORE_BASEURL=https://lcgpackages.web.cern.ch/tarFiles/sources

RUN yum install -y epel-release \
 && yum install -y cmake3 gcc-c++ git make patch wget xerces-c-devel \
 && wget -qO- ${VECCORE_BASEURL}/VecCore-${VECCORE_VERSION}.tar.gz | tar xzf - \
 && cmake3 -S veccore-${VECCORE_VERSION} -B /tmp/veccore \
          -DCMAKE_INSTALL_PREFIX=/usr -DBUILD_VC=1 -DBUILD_UMESIMD=1 \
 && cmake3 --build /tmp/veccore --target install \
 && rm -rf veccore-${VECCORE_VERSION} /tmp/veccore \
 && useradd -m jenkins

USER jenkins
