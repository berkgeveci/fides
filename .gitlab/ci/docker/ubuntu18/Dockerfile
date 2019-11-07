FROM ubuntu:18.04
MAINTAINER Caitlin Ross <caitlin.ross@kitware.com>

COPY install_deps.sh /root/install_deps.sh
RUN sh /root/install_deps.sh

COPY install_vtkm_adios.sh /root/install_vtkm_adios.sh
RUN sh /root/install_vtkm_adios.sh

ENV PYTHONPATH=/usr/local/lib/python3.6/site-packages/:/opt/adios2/lib/python3.6/site-packages
ENV PATH=/opt/adios2/bin:$PATH
ENV LD_LIBRARY_PATH=/usr/local/lib:/opt/adios2/lib
