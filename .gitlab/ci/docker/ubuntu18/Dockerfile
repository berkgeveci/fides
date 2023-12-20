FROM ubuntu:18.04
MAINTAINER Caitlin Ross <caitlin.ross@kitware.com>

COPY ubuntu18/install_deps.sh /root/install_deps.sh
RUN sh /root/install_deps.sh

COPY cmake.sh /root/cmake.sh
RUN sh /root/cmake.sh
ENV PATH="${PATH}:/opt/cmake/bin"

COPY install_adios2.sh /root/install_adios2.sh
RUN sh /root/install_adios2.sh "asan"

COPY install_vtkm.sh /root/install_vtkm.sh
RUN sh /root/install_vtkm.sh

COPY ubuntu18/asan-suppressions.txt /root/asan-suppressions.txt
ENV LSAN_OPTIONS="suppressions=/root/asan-suppressions.txt"
