## Updating VTK-m version

1. Update README.md with the new commit hash
2. Update `VTKM_HASH` in `.gitlab/ci/docker/update-images.sh` (along with the date in the comment)
3. Run `./update-images.sh` (note: your docker hub username needs authorization to push images to kitware/vtk)
