//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_internal_GXSynthesis_h
#define fides_viskores_internal_GXSynthesis_h

// GX coordinate-synthesis and cell-set worklet chain. Migrated out of
// fides_core's ArrayGXCoordinates::ProcessViskores and
// CellSetGX::ProcessViskores so the data-model layer no longer touches
// Viskores types directly. Private to fides_viskores.

#include <viskores/Math.h>
#include <viskores/Types.h>
#include <viskores/worklet/WorkletMapField.h>
#include <viskores/worklet/WorkletMapTopology.h>

namespace fides
{
namespace viskores_internal
{

namespace gx_detail
{

VISKORES_EXEC inline void Index1d_3d(const viskores::Id& idx,
                                     const viskores::Id& /*nx*/,
                                     const viskores::Id& ny,
                                     const viskores::Id& nz,
                                     viskores::Id& i,
                                     viskores::Id& j,
                                     viskores::Id& k)
{
  i = idx / (ny * nz);
  j = (idx / nz) % ny;
  k = idx % nz;
}

} // namespace gx_detail

class CalcCosSin : public viskores::worklet::WorkletMapField
{
public:
  CalcCosSin(const viskores::Id numZeta,
             const viskores::Id numTheta,
             const viskores::Id& numAmplitudes)
    : NumTheta(numTheta)
    , NumZeta(numZeta)
    , NumAmplitudes(numAmplitudes)
  {
  }

  using ControlSignature = void(WholeArrayIn taxField,
                                WholeArrayIn zaxField,
                                WholeArrayIn xmField,
                                WholeArrayIn xnField,
                                FieldOut cosVal,
                                FieldOut sinVal,
                                FieldOut xVal);
  using ExecutionSignature = void(InputIndex,
                                  _1 zaxField,
                                  _2 taxField,
                                  _3 xmField,
                                  _4 xnField,
                                  _5 cosVal,
                                  _6 sinVal,
                                  _7 xVal);
  using InputDomain = _5;

  template <typename ZTArrayType, typename XMNArrayType, typename OutputArrayType>
  VISKORES_EXEC void operator()(const viskores::Id& idx,
                                const ZTArrayType& zaxField,
                                const ZTArrayType& taxField,
                                const XMNArrayType& xmField,
                                const XMNArrayType& xnField,
                                OutputArrayType& cosVal,
                                OutputArrayType& sinVal,
                                OutputArrayType& xVal) const
  {
    viskores::Id index = idx * this->NumAmplitudes;
    viskores::Id zi, ti, xmi;
    gx_detail::Index1d_3d(index, this->NumZeta, this->NumTheta, this->NumAmplitudes, zi, ti, xmi);

    const auto& zeta = zaxField.Get(zi);
    const auto& theta = taxField.Get(ti);
    for (viskores::IdComponent i = 0; i < this->NumAmplitudes; i++)
    {
      auto xm = xmField.Get(i);
      auto xn = xnField.Get(i);
      auto xx = xm * theta - xn * zeta;
      xVal[i] = xx;
      cosVal[i] = viskores::Cos(xx);
      sinVal[i] = viskores::Sin(xx);
    }
  }

private:
  viskores::Id NumTheta = 0;
  viskores::Id NumZeta = 0;
  viskores::Id NumAmplitudes = 0;
};

class CalcRZL : public viskores::worklet::WorkletMapField
{
public:
  CalcRZL(const viskores::Id& numAmplitudes, const viskores::Id& srfIndex)
    : NumAmplitudes(numAmplitudes)
    , SurfaceIndex(srfIndex)
  {
  }

  using ControlSignature = void(FieldOut RZL,
                                WholeArrayIn rmnc,
                                WholeArrayIn zmns,
                                WholeArrayIn lmns,
                                FieldIn cosValues,
                                FieldIn sinValues);
  using ExecutionSignature = void(_1 RZL, _2 rmnc, _3 zmns, _4 lmns, _5 cosValues, _6 sinValues);
  using InputDomain = _1;

  template <typename OutputArrayType, typename InputArrayType, typename InputArrayType2>
  VISKORES_EXEC void operator()(OutputArrayType& RZL,
                                const InputArrayType& rmnc,
                                const InputArrayType& zmns,
                                const InputArrayType& lmns,
                                const InputArrayType2& cosValues,
                                const InputArrayType2& sinValues) const
  {
    RZL[0] = 0;
    RZL[1] = 0;
    RZL[2] = 0;
    for (viskores::Id i = 0; i < this->NumAmplitudes; i++)
    {
      RZL[0] += rmnc.Get(this->SurfaceIndex)[i] * cosValues[i][this->SurfaceIndex];
      RZL[1] += zmns.Get(this->SurfaceIndex)[i] * sinValues[i][this->SurfaceIndex];
      RZL[2] += lmns.Get(this->SurfaceIndex)[i] * sinValues[i][this->SurfaceIndex];
    }
  }

private:
  viskores::Id NumAmplitudes = 0;
  viskores::Id SurfaceIndex = 0;
};

class CalcNFP : public viskores::worklet::WorkletMapField
{
public:
  CalcNFP(const viskores::Id& numNFP, const viskores::Id& numZeta, const viskores::Id& numTheta)
    : NumNFP(numNFP)
    , NumZeta(numZeta)
    , NumTheta(numTheta)
  {
  }

  using ControlSignature =
    void(WholeArrayIn RZL, WholeArrayIn Zn, WholeArrayIn Zeta, FieldOut Phi_n, FieldOut RZL_n);
  using ExecutionSignature = void(InputIndex, _1 RZL, _2 Zn, _3 Zeta, _4 Phi_n, _5 RZL_n);
  using InputDomain = _5;

  template <typename RZLArrayType,
            typename ZetaArrayType,
            typename PhiOutputType,
            typename RZLOutputType>
  VISKORES_EXEC void operator()(const viskores::Id& index,
                                const RZLArrayType& RZL,
                                const ZetaArrayType& Zn,
                                const ZetaArrayType& Zeta,
                                PhiOutputType& Phi_n,
                                RZLOutputType& RZL_n) const
  {
    viskores::Id nfp_i, zi, ti;
    gx_detail::Index1d_3d(index, this->NumNFP, this->NumZeta, this->NumTheta, nfp_i, zi, ti);
    viskores::Id idx0 = zi * this->NumTheta + ti;

    auto z = Zn.Get(nfp_i);
    Phi_n = Zeta.Get(zi) + z;
    RZL_n = RZL.Get(idx0);
  }

private:
  viskores::Id NumNFP = 0;
  viskores::Id NumZeta = 0;
  viskores::Id NumTheta = 0;
};

class ConvertRZPhiToXYZ : public viskores::worklet::WorkletMapField
{
public:
  ConvertRZPhiToXYZ(const viskores::Id& numNFP,
                    const viskores::Id& numZeta,
                    const viskores::Id& numTheta)
    : NumNFP(numNFP)
    , NumZeta(numZeta)
    , NumTheta(numTheta)
  {
  }
  using ControlSignature = void(FieldOut XYZ, FieldOut Lambda, WholeArrayIn Phi_n, FieldIn RZL);
  using ExecutionSignature = void(InputIndex, _1, _2, _3, _4);
  using InputDomain = _1;

  template <typename XYZType, typename LambdaType, typename PhiType, typename RZLType>
  VISKORES_EXEC void operator()(const viskores::Id& index,
                                XYZType& xyz,
                                LambdaType& lambda,
                                const PhiType& Phi_n,
                                const RZLType& rzl) const
  {
    viskores::Id xmi, zi, ti;
    gx_detail::Index1d_3d(index, this->NumNFP, this->NumZeta, this->NumTheta, xmi, zi, ti);

    xyz[0] = rzl[0] * viskores::Cos(Phi_n.Get(index));
    xyz[1] = rzl[0] * viskores::Sin(Phi_n.Get(index));
    xyz[2] = rzl[1];

    lambda = rzl[2];
  }

private:
  viskores::Id NumNFP = 0;
  viskores::Id NumZeta = 0;
  viskores::Id NumTheta = 0;
};

class CalcGXCellSetConnIds : public viskores::worklet::WorkletVisitCellsWithPoints
{
public:
  CalcGXCellSetConnIds(const viskores::Id& numPlanes,
                       const viskores::Id& numTheta,
                       const viskores::Id& srfMinIdx)
    : NumPlanes(numPlanes)
    , NumTheta(numTheta)
    , SurfaceMinIdx(srfMinIdx)
  {
    this->NumCellsPerSrf = (this->NumTheta - 1) * this->NumPlanes;
    this->NumPointsPerSrf = this->NumTheta * this->NumPlanes;
  }

  using ControlSignature = void(CellSetIn cellSet,
                                WholeArrayOut connectionIds,
                                FieldOutCell srfIndexField);
  using ExecutionSignature = void(InputIndex, _2, _3);
  using InputDomain = _1;

  template <typename ConnectionArrayType, typename SrfIndexType>
  VISKORES_EXEC void operator()(const viskores::Id& cellId,
                                ConnectionArrayType& resultIds,
                                SrfIndexType& srfIndexField) const
  {
    viskores::Id srfIdx = cellId / this->NumCellsPerSrf;
    viskores::Id plnIdx = cellId / (this->NumTheta - 1) % this->NumPlanes;
    viskores::Id cellIdx = cellId % (this->NumTheta - 1);
    viskores::Id srfOffset = srfIdx * this->NumPointsPerSrf;

    viskores::Id offset0 = srfOffset + plnIdx * this->NumTheta;
    viskores::Id offset1 = srfOffset + (plnIdx + 1) * this->NumTheta;

    if (plnIdx == this->NumPlanes - 1)
      offset1 = srfOffset;

    auto p0 = offset0 + cellIdx + 0;
    auto p1 = p0 + 1;
    auto p2 = offset1 + cellIdx + 0;
    auto p3 = p2 + 1;

    viskores::Id index = cellId * 4;
    resultIds.Set(index + 0, p0);
    resultIds.Set(index + 1, p1);
    resultIds.Set(index + 2, p3);
    resultIds.Set(index + 3, p2);

    srfIndexField = this->SurfaceMinIdx + srfIdx;
  }

private:
  viskores::Id NumCellsPerSrf;
  viskores::Id NumPlanes;
  viskores::Id NumPointsPerSrf;
  viskores::Id NumTheta;
  viskores::Id SurfaceMinIdx;
};

} // namespace viskores_internal
} // namespace fides

#endif // fides_viskores_internal_GXSynthesis_h
