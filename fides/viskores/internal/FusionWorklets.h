//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_internal_FusionWorklets_h
#define fides_viskores_internal_FusionWorklets_h

// Viskores worklets used by the fusion-schema (XGC / GTC / GX) post-
// processing inside fides_viskores. These previously lived in
// fides_core's CellSet.cxx / Array.cxx under
// fides::datamodel::fusionutil and were invoked from ProcessViskores
// hooks; the hooks have been retired and the worklets now live here so
// that fides_core no longer has any Viskores dependency.
//
// This header is private to fides_viskores. Do not install.

#include <viskores/Math.h>
#include <viskores/Types.h>
#include <viskores/worklet/WorkletMapField.h>

namespace fides
{
namespace viskores_internal
{

/// Compute R = sqrt(x^2 + y^2) from Vec3 coordinates.
class CalcRadius : public ::viskores::worklet::WorkletMapField
{
public:
  using ControlSignature = void(FieldIn in, FieldOut out);
  using ExecutionSignature = void(_1 inArray, _2 outVal);
  using InputDomain = _1;

  template <typename T, typename S>
  VISKORES_EXEC void operator()(const T& pt, S& out) const
  {
    out = ::viskores::Sqrt(pt[0] * pt[0] + pt[1] * pt[1]);
  }
};

/// Compute the toroidal angle Phi from a flat point index, knowing the
/// number of points per plane and the total plane count.
class CalcPhi : public ::viskores::worklet::WorkletMapField
{
public:
  /// \c planeStartId / \c planeOffset shift the plane index of every point
  /// (XGC blocks that do not start at plane 0, field-following meshes
  /// centered between planes).
  CalcPhi(::viskores::Id nPlanes,
          ::viskores::Id ptsPerPlane,
          ::viskores::Id planeStartId = 0,
          ::viskores::Float64 planeOffset = 0)
    : NumPlanes(nPlanes)
    , NumPtsPerPlane(ptsPerPlane)
    , PlaneStartId(planeStartId)
    , PlaneOffset(planeOffset)
  {
    this->Phi0 = 0;
    this->DeltaPhi = ::viskores::TwoPi() / static_cast<::viskores::Float64>(this->NumPlanes);
  }

  using ControlSignature = void(FieldIn in, FieldOut out);
  using ExecutionSignature = void(InputIndex idx, _2 outVal);
  using InputDomain = _1;

  template <typename T>
  VISKORES_EXEC void operator()(const ::viskores::Id& idx, T& out) const
  {
    ::viskores::Id plane = idx / this->NumPtsPerPlane + this->PlaneStartId;
    ::viskores::Float64 planePhi =
      static_cast<::viskores::Float64>((plane + this->PlaneOffset) * this->DeltaPhi);
    out = static_cast<T>(this->Phi0 + planePhi);

    if (out < 0)
    {
      out += 360;
    }
  }

private:
  ::viskores::Id NumPlanes;
  ::viskores::Id NumPtsPerPlane;
  ::viskores::Id PlaneStartId;
  ::viskores::Float64 PlaneOffset;
  ::viskores::Float64 DeltaPhi;
  ::viskores::Float64 Phi0;
};

/// Compute the normalized Psi value at each point from the per-plane
/// psi values divided by psi_x.
class CalcPsi : public ::viskores::worklet::WorkletMapField
{
public:
  CalcPsi(double psix, ::viskores::Id ptsPerPlane)
    : PsiX(psix)
    , PointsPerPlane(ptsPerPlane)
  {
  }

  using ControlSignature = void(WholeArrayIn in, FieldOut out);
  using ExecutionSignature = void(_1 inArray, OutputIndex idx, _2 outVal);
  using InputDomain = _2;

  template <typename T, typename S>
  VISKORES_EXEC void operator()(const T& in, const ::viskores::Id& idx, S& out) const
  {
    out = in.Get(idx % this->PointsPerPlane) / this->PsiX;
  }

private:
  double PsiX;
  ::viskores::Id PointsPerPlane;
};

/// Insert intermediate planes between every pair of input planes by
/// angular interpolation in cylindrical coordinates. Used to refine
/// the GTC SOA coordinates when PLANE_INSERTION is requested.
class PlaneInserter : public ::viskores::worklet::WorkletMapField
{
public:
  PlaneInserter(::viskores::Id nPlanes, ::viskores::Id nPtsPerPlane, ::viskores::Id numInsert)
    : NumPlanes(nPlanes)
    , PtsPerPlane(nPtsPerPlane)
    , NumInsert(numInsert)
  {
    this->dT = 1 / static_cast<::viskores::Float64>(this->NumInsert + 1);
  }

  using ControlSignature = void(WholeArrayIn inCoords, WholeArrayOut outCoords);
  using ExecutionSignature = void(InputIndex, _1, _2);
  using InputDomain = _1;

  using PointType = ::viskores::Vec<::viskores::Float32, 3>;

  template <typename InCoordsType, typename OutCoordsType>
  VISKORES_EXEC void operator()(const ::viskores::Id& inIdx,
                                const InCoordsType& inCoords,
                                OutCoordsType& outCoords) const
  {
    ::viskores::Id plane0PtIdx = inIdx;
    ::viskores::Id inPlaneIdx = plane0PtIdx / this->PtsPerPlane;
    ::viskores::Id pt0Offset = plane0PtIdx % this->PtsPerPlane;
    ::viskores::Id plane1PtIdx = plane0PtIdx + this->PtsPerPlane;
    if (inPlaneIdx == this->NumPlanes - 1)
    {
      plane1PtIdx = plane0PtIdx % this->PtsPerPlane;
    }

    ::viskores::Id firstOutputPlaneIndex = inPlaneIdx * (1 + this->NumInsert);

    const auto& plane0Pt = inCoords.Get(plane0PtIdx);
    const auto& plane1Pt = inCoords.Get(plane1PtIdx);
    outCoords.Set(firstOutputPlaneIndex * this->PtsPerPlane + pt0Offset, plane0Pt);

    const auto rad = ::viskores::Sqrt((plane0Pt[0] * plane0Pt[0] + plane0Pt[1] * plane0Pt[1]));
    const auto Z = plane0Pt[2];
    auto phi0 = ::viskores::ATan2(plane0Pt[1], plane0Pt[0]);
    auto phi1 = ::viskores::ATan2(plane1Pt[1], plane1Pt[0]);

    if (phi0 < phi1)
    {
      phi0 += ::viskores::TwoPi();
    }

    ::viskores::Float64 t = dT;
    ::viskores::Id numOutCoords = outCoords.GetNumberOfValues();

    for (::viskores::Id i = 0; i < this->NumInsert; i++)
    {
      ::viskores::Id outIdx = (firstOutputPlaneIndex + i + 1) * this->PtsPerPlane + pt0Offset;
      if (outIdx > numOutCoords)
      {
#if defined(VISKORES_ENABLE_CUDA) || defined(VISKORES_ENABLE_KOKKOS)
        this->RaiseError("Output index is outside the bounds of output array");
#else
        this->RaiseError("Coord plane insertion produced an out-of-range index");
#endif
      }
      auto phi = phi0 + t * (phi1 - phi0);
      PointType outPt(rad * ::viskores::Cos(phi), rad * ::viskores::Sin(phi), Z);
      outCoords.Set(outIdx, outPt);
      t += dT;
    }
  }

private:
  ::viskores::Id NumPlanes;
  ::viskores::Id PtsPerPlane;
  ::viskores::Id NumInsert;
  ::viskores::Float64 dT;
};

/// Insert intermediate planes between every pair of input planes by
/// linear interpolation. Used to refine XGC and GTC field arrays when
/// PLANE_INSERTION selections request it.
class PlaneInserterField : public ::viskores::worklet::WorkletMapField
{
public:
  PlaneInserterField(::viskores::Id nPlanes, ::viskores::Id nPtsPerPlane, ::viskores::Id numInsert)
    : NumPlanes(nPlanes)
    , PtsPerPlane(nPtsPerPlane)
    , NumInsert(numInsert)
  {
  }

  using ControlSignature = void(WholeArrayIn inField, WholeArrayOut outField);
  using ExecutionSignature = void(InputIndex, _1, _2);
  using InputDomain = _1;

  template <typename InFieldType, typename OutFieldType>
  VISKORES_EXEC void operator()(const ::viskores::Id& inIdx,
                                const InFieldType& inField,
                                OutFieldType& outField) const
  {
    ::viskores::Id plane0PtIdx = inIdx;
    ::viskores::Id inPlaneIdx = plane0PtIdx / this->PtsPerPlane;
    ::viskores::Id pt0Offset = plane0PtIdx % this->PtsPerPlane;

    ::viskores::Id plane1PtIdx = plane0PtIdx + this->PtsPerPlane;
    if (inPlaneIdx == this->NumPlanes - 1)
    {
      plane1PtIdx = plane0PtIdx % this->PtsPerPlane;
    }

    ::viskores::Id firstOutputPlaneIndex = inPlaneIdx * (1 + NumInsert);

    const auto& y0 = inField.Get(plane0PtIdx);
    const auto& y1 = inField.Get(plane1PtIdx);
    outField.Set(firstOutputPlaneIndex * PtsPerPlane + pt0Offset, y0);

    ::viskores::Id numOutCoords = outField.GetNumberOfValues();

    for (::viskores::Id i = 0; i < this->NumInsert; i++)
    {
      ::viskores::Id outIdx = (firstOutputPlaneIndex + i + 1) * this->PtsPerPlane + pt0Offset;
      if (outIdx > numOutCoords)
      {
#if defined(VISKORES_ENABLE_CUDA) || defined(VISKORES_ENABLE_KOKKOS)
        this->RaiseError("Output index is outside the bounds of output array");
#else
        this->RaiseError("Plane insertion produced an out-of-range output index");
#endif
      }
      auto y = y0 + (i + 1) * (y1 - y0) / (this->NumInsert + 1);
      outField.Set(outIdx, y);
    }
  }

private:
  ::viskores::Id NumPlanes;
  ::viskores::Id PtsPerPlane;
  ::viskores::Id NumInsert;
};


/// Rotate XGC coordinates by a fixed toroidal angle (field-following
/// meshes are centered between the stored planes).
class ShiftXGCCoordinates : public ::viskores::worklet::WorkletMapField
{
public:
  ShiftXGCCoordinates(::viskores::Float64 angle, bool cylindrical)
    : CosAngle(::viskores::Cos(angle))
    , SinAngle(::viskores::Sin(angle))
    , Angle(angle)
    , Cylindrical(cylindrical)
  {
  }

  using ControlSignature = void(FieldIn inputCoordinate, FieldOut outputCoordinate);
  using ExecutionSignature = void(_1 inputCoordinate, _2 outputCoordinate);
  using InputDomain = _1;

  template <typename T>
  VISKORES_EXEC void operator()(const ::viskores::Vec<T, 3>& input,
                                ::viskores::Vec<T, 3>& output) const
  {
    if (this->Cylindrical)
    {
      output = input;
      output[1] += static_cast<T>(this->Angle);
    }
    else
    {
      const T cosAngle = static_cast<T>(this->CosAngle);
      const T sinAngle = static_cast<T>(this->SinAngle);
      output[0] = cosAngle * input[0] - sinAngle * input[1];
      output[1] = sinAngle * input[0] + cosAngle * input[1];
      output[2] = input[2];
    }
  }

private:
  ::viskores::Float64 CosAngle;
  ::viskores::Float64 SinAngle;
  ::viskores::Float64 Angle;
  bool Cylindrical;
};

/// XGC field-following interpolation: each output point on plane p takes
/// the weighted average of its mapped source points on the bounding
/// planes p (reverse map) and p+1 (forward map). Indices are 1-based.
class MapFieldFollowing : public ::viskores::worklet::WorkletMapField
{
public:
  MapFieldFollowing(::viskores::Id numberOfPointsPerPlane, ::viskores::Id mappingWidth)
    : NumberOfPointsPerPlane(numberOfPointsPerPlane)
    , MappingWidth(mappingWidth)
  {
  }

  using ControlSignature = void(FieldIn outputIndex,
                                WholeArrayIn inputField,
                                WholeArrayIn reverseIndices,
                                WholeArrayIn reverseWeights,
                                WholeArrayIn forwardIndices,
                                WholeArrayIn forwardWeights,
                                FieldOut outputField);
  using ExecutionSignature = void(_1 outputIndex,
                                  _2 inputField,
                                  _3 reverseIndices,
                                  _4 reverseWeights,
                                  _5 forwardIndices,
                                  _6 forwardWeights,
                                  _7 outputField);
  using InputDomain = _1;

  template <typename InputPortal, typename IndexPortal, typename WeightPortal, typename OutputValue>
  VISKORES_EXEC void operator()(::viskores::Id outputIndex,
                                const InputPortal& inputField,
                                const IndexPortal& reverseIndices,
                                const WeightPortal& reverseWeights,
                                const IndexPortal& forwardIndices,
                                const WeightPortal& forwardWeights,
                                OutputValue& outputField) const
  {
    const ::viskores::Id localPlane = outputIndex / this->NumberOfPointsPerPlane;
    const ::viskores::Id pointId = outputIndex % this->NumberOfPointsPerPlane;
    const ::viskores::Id mappingOffset = pointId * this->MappingWidth;
    const ::viskores::Id leftPlaneOffset = localPlane * this->NumberOfPointsPerPlane;
    const ::viskores::Id rightPlaneOffset = leftPlaneOffset + this->NumberOfPointsPerPlane;
    ::viskores::Float64 leftValue = 0;
    ::viskores::Float64 rightValue = 0;
    for (::viskores::Id entry = 0; entry < this->MappingWidth; ++entry)
    {
      const ::viskores::Id mapIndex = mappingOffset + entry;
      const ::viskores::Id leftPointId = reverseIndices.Get(mapIndex) - 1;
      const ::viskores::Id rightPointId = forwardIndices.Get(mapIndex) - 1;
      leftValue += reverseWeights.Get(mapIndex) * inputField.Get(leftPlaneOffset + leftPointId);
      rightValue += forwardWeights.Get(mapIndex) * inputField.Get(rightPlaneOffset + rightPointId);
    }
    outputField = static_cast<OutputValue>(0.5 * (leftValue + rightValue));
  }

private:
  ::viskores::Id NumberOfPointsPerPlane;
  ::viskores::Id MappingWidth;
};

} // namespace viskores_internal
} // namespace fides

#endif // fides_viskores_internal_FusionWorklets_h
