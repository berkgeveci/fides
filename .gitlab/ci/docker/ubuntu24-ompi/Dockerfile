FROM ubuntu:24.04
LABEL org.opencontainers.image.authors="caitlin.ross@kitware.com"

COPY ubuntu24-ompi/install_deps.sh /root/install_deps.sh
RUN sh /root/install_deps.sh

COPY cmake.sh /root/cmake.sh
RUN sh /root/cmake.sh
ENV PATH="${PATH}:/opt/cmake/bin"

COPY install_adios2.sh /root/install_adios2.sh
RUN sh /root/install_adios2.sh

COPY install_viskores.sh /root/install_viskores.sh
RUN sh /root/install_viskores.sh

COPY install_vtk.sh /root/install_vtk.sh
RUN sh /root/install_vtk.sh mpi

COPY install_conduit.sh /root/install_conduit.sh
RUN sh /root/install_conduit.sh mpi
