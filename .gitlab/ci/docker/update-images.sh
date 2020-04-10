#!/bin/sh

# master - Apr 9, 2020
VTKM_HASH=c48a8bcc2ecd032406f06d45d1c383cd018cca1a
SHORT_HASH=${VTKM_HASH:0:8}

cp install_cmake.sh ubuntu18
cp install_adios2.sh ubuntu18
cp install_vtkm.sh ubuntu18
docker image build --build-arg VTKM_HASH=$VTKM_HASH \
  -t kitware/vtk:ci-adis-vtkm${SHORT_HASH}-latest \
  ubuntu18/
rm ubuntu18/install_adios2.sh
rm ubuntu18/install_vtkm.sh
rm ubuntu18/install_cmake.sh
docker push kitware/vtk:ci-adis-vtkm${SHORT_HASH}-latest

cp install_cmake.sh ubuntu18-ompi
cp install_adios2.sh ubuntu18-ompi
cp install_vtkm.sh ubuntu18-ompi
docker image build --build-arg VTKM_HASH=$VTKM_HASH \
  -t kitware/vtk:ci-adis-vtkm${SHORT_HASH}-ompi-latest \
  ubuntu18-ompi/
rm ubuntu18-ompi/install_adios2.sh
rm ubuntu18-ompi/install_vtkm.sh
rm ubuntu18-ompi/install_cmake.sh
docker push kitware/vtk:ci-adis-vtkm${SHORT_HASH}-ompi-latest

#edit names in .gitlab-ci.yml
sed -i '' -e "s/ci-adis-vtkm[a-zA-Z0-9]\{8\}/ci-adis-vtkm${SHORT_HASH}/g" ../../../.gitlab-ci.yml
