import adios2.bindings as adios2
from mpi4py import MPI
import numpy
import sys

comm = MPI.COMM_WORLD
rank = comm.Get_rank()
size = comm.Get_size()

adios = adios2.ADIOS(MPI.COMM_WORLD)
bpIOmesh = adios.DeclareIO("mesh")
bpIOfields = adios.DeclareIO("fields")

import vtk

sps = vtk.vtkPSphereSource()
el = vtk.vtkElevationFilter()
el.SetLowPoint(-1, 0, 0)
el.SetInputConnection(sps.GetOutputPort())
el.UpdatePiece(rank, size, 0)
pd = el.GetOutput()
tris = pd.GetPolys()
triIds = tris.GetData()

from vtk.numpy_interface import dataset_adapter as dsa

schemaOutput = False
if len(sys.argv) == 2 and sys.argv[1] == "schema":
    schemaOutput = True

if schemaOutput:
    schema = '''{
  "VTK_Unstr_sep": {
    "data_sources": [
      {
      "name": "mesh",
      "filename_mode": "input"
      },
      {
      "name": "fields",
      "filename_mode": "relative",
      "filename": "tris-blocks-fields-bp5-no-md.bp"
      }
    ],
    "coordinate_system" : {
      "array" : {
        "array_type" : "basic",
        "data_source": "mesh",
        "variable" : "points",
        "static" : true
      }
    },
    "cell_set": {
      "cell_set_type" : "single_type",
      "cell_type" : "triangle",
      "data_source": "mesh",
      "variable" : "connectivity",
      "static" : true
    },
    "fields": [
      {
        "name": "dpot",
        "association": "points",
        "array" : {
          "array_type" : "basic",
          "data_source": "fields",
          "variable" : "dpot"
        }
      },
      {
        "name": "dpot2",
        "association": "points",
        "array" : {
          "array_type" : "basic",
          "data_source": "fields",
          "variable" : "dpot2"
        }
      }
    ]
  }
}
'''

    bpIOmesh.DefineAttribute("fides/schema", schema)


tris = dsa.vtkDataArrayToVTKArray(triIds)
ntris = int(tris.shape[0] / 4)
viskores_conn = tris.reshape([ntris,4])[:,1:4].flatten()
conVar = bpIOmesh.DefineVariable("connectivity", viskores_conn, [], [], [ntris*3], adios2.ConstantDims)

pts = dsa.vtkDataArrayToVTKArray(pd.GetPoints().GetData())
sp = pts.shape
# print(pts)
ptsVar = bpIOmesh.DefineVariable("points", pts, [], [], list(sp), adios2.ConstantDims)

dpot = dsa.vtkDataArrayToVTKArray(pd.GetPointData().GetArray("Elevation"))
sp = dpot.shape
dpotVar = bpIOfields.DefineVariable("dpot", dpot, [], [], list(sp), adios2.ConstantDims)
dpotVar2 = bpIOfields.DefineVariable("dpot2", dpot, [], [], list(sp), adios2.ConstantDims)

bpFileWriter = bpIOmesh.Open("tris-blocks-mesh.bp", adios2.Mode.Write)
bpFileWriter.BeginStep()
bpFileWriter.Put(conVar, viskores_conn, adios2.Mode.Sync)
bpFileWriter.Put(ptsVar, pts, adios2.Mode.Sync)
bpFileWriter.EndStep()
bpFileWriter.Close()

bpFileWriter = bpIOfields.Open("tris-blocks-fields.bp", adios2.Mode.Write)
for i in range(5):
    dpot = dpot*1.1
    bpFileWriter.BeginStep()
    bpFileWriter.Put(dpotVar, dpot, adios2.Mode.Sync)
    bpFileWriter.Put(dpotVar2, dpot, adios2.Mode.Sync)
    bpFileWriter.EndStep()
bpFileWriter.Close()
