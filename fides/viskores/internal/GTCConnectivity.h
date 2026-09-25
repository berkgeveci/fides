//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_viskores_internal_GTCConnectivity_h
#define fides_viskores_internal_GTCConnectivity_h

// Templated GTC cell connectivity computation. Migrated out of
// fides_core's CellSetGTC::ComputeConnectivity as a free function so
// the data-model layer no longer has to instantiate it against
// Viskores coord types.
//
// Private header — installed in fides_viskores/internal/ only.

#include <viskores/Math.h>
#include <viskores/Types.h>
#include <viskores/cont/ArrayHandle.h>

#include <stdexcept>
#include <vector>

namespace fides
{
namespace viskores_internal
{

/// Synthesize the GTC cell connectivity from coordinates, the igrid
/// helper array, the index-shift helper array, and the per-plane
/// counts. Returns a flat connectivity array suitable for use with
/// viskores::cont::CellSetSingleType<>.
///
/// \param coords           SOA Vec3 coordinates (one entry per global
///                         point).
/// \param igrid            Poloidal-contour offsets into the points.
/// \param indexShift       Per-contour index shift for periodic wrap.
/// \param numPointsPerPlane Points on a single poloidal plane.
/// \param numPlanes        Total plane count (post-PLANE_INSERTION).
/// \param isPeriodic       Whether to wrap the last plane to the first.
template <typename T, typename C>
std::vector<::viskores::Id> ComputeGTCConnectivity(
  const ::viskores::cont::ArrayHandle<::viskores::Vec<T, 3>, C>& coords,
  const ::viskores::cont::ArrayHandle<int>& igrid,
  const ::viskores::cont::ArrayHandle<int>& indexShift,
  ::viskores::Id numPointsPerPlane,
  ::viskores::Id numPlanes,
  bool isPeriodic)
{
  std::vector<::viskores::Id> nPoloidalNodes;
  std::vector<::viskores::Id> poloidalIndex;
  ::viskores::Id nNodes = numPointsPerPlane;

  auto igridPortal = igrid.ReadPortal();
  auto coordsPortal = coords.ReadPortal();

  for (::viskores::Id i = 0; i < igrid.GetNumberOfValues() - 1; i++)
  {
    poloidalIndex.push_back(igridPortal.Get(i));
    ::viskores::Id nPts = static_cast<::viskores::Id>(igridPortal.Get(i + 1) - igridPortal.Get(i));
    nPoloidalNodes.push_back(nPts);
  }

  // For each point get the nearest neighbor on the next inner flux
  // contour. Brute force, but small input.
  std::vector<::viskores::Id> neighborIndex(nNodes);
  for (size_t k = nPoloidalNodes.size() - 1; k > 0; --k)
  {
    for (size_t j = 0; j < static_cast<size_t>(nPoloidalNodes[k] - 1); ++j)
    {
      int l = poloidalIndex[k] + j;
      auto basePt = coordsPortal.Get(l);

      T minDist = ::viskores::Infinity<T>();
      for (size_t i = 0; i < static_cast<size_t>(nPoloidalNodes[k - 1] - 1); i++)
      {
        ::viskores::Id m = poloidalIndex[k - 1] + i;
        auto tmpPt = coordsPortal.Get(m);
        auto dist = ::viskores::MagnitudeSquared(basePt - tmpPt);
        if (dist < minDist)
        {
          neighborIndex[l] = m;
          minDist = dist;
        }
      }
    }
  }

  std::vector<::viskores::Id> vtxList;
  ::viskores::Id nElements = 0;

  for (size_t k = nPoloidalNodes.size() - 1; k > 0; k--)
  {
    for (size_t j = 0; j < static_cast<size_t>(nPoloidalNodes[k] - 1); j++)
    {
      ::viskores::Id l = poloidalIndex[k] + static_cast<::viskores::Id>(j);
      ::viskores::Id l1 = (l + 1);
      if (l1 == poloidalIndex[k] + nPoloidalNodes[k] - 1)
        l1 = poloidalIndex[k];

      if (neighborIndex[l] == neighborIndex[l1])
      {
        vtxList.push_back(l);
        vtxList.push_back(l1);
        vtxList.push_back(neighborIndex[l]);
        nElements++;
      }
      else
      {
        vtxList.push_back(l);
        vtxList.push_back(l1);
        vtxList.push_back(neighborIndex[l]);
        nElements++;

        vtxList.push_back(l1);
        vtxList.push_back(neighborIndex[l1]);
        vtxList.push_back(neighborIndex[l]);
        nElements++;
      }
    }
  }

  std::vector<::viskores::Id> connIds;
  connIds.reserve(nElements * 6 * (numPlanes - 1));
  for (::viskores::Id i = 0; i < numPlanes - 1; i++)
  {
    ::viskores::Id off = i * numPointsPerPlane;
    ::viskores::Id off2 = (i + 1) * numPointsPerPlane;
    for (::viskores::Id j = 0; j < nElements; j++)
    {
      connIds.push_back(vtxList[j * 3 + 0] + off);
      connIds.push_back(vtxList[j * 3 + 1] + off);
      connIds.push_back(vtxList[j * 3 + 2] + off);

      connIds.push_back(vtxList[j * 3 + 0] + off2);
      connIds.push_back(vtxList[j * 3 + 1] + off2);
      connIds.push_back(vtxList[j * 3 + 2] + off2);
    }
  }

  if (isPeriodic)
  {
    auto indexShiftPortal = indexShift.ReadPortal();
    std::vector<::viskores::Id> pn(numPointsPerPlane, -1);
    ::viskores::Id n = igridPortal.GetNumberOfValues();
    for (::viskores::Id gi = 0; gi < n - 1; gi++)
    {
      ::viskores::Id n0 = igridPortal.Get(gi);
      ::viskores::Id nn = igridPortal.Get(gi + 1) - 1;
      ::viskores::Id shift = static_cast<::viskores::Id>(indexShiftPortal.Get(gi));

      for (::viskores::Id i = 0; i < (nn - n0); i++)
      {
        ::viskores::Id i0 = i;
        ::viskores::Id i1 = i - shift;
        if (i1 < 0)
          i1 = i1 + (nn - n0);
        pn[n0 + i0] = n0 + i1;
      }
    }

    ::viskores::Id offset = nNodes * (numPlanes - 1);
    for (::viskores::Id i = 0; i < nElements; i++)
    {
      ::viskores::Id ids[3] = { connIds[i * 6 + 0], connIds[i * 6 + 1], connIds[i * 6 + 2] };
      if (!(ids[0] < nNodes && ids[1] < nNodes && ids[2] < nNodes))
        throw std::runtime_error("Invalid connectivity for GTC Cellset.");

      // plane N-1
      connIds.push_back(pn[ids[0]] + offset);
      connIds.push_back(pn[ids[1]] + offset);
      connIds.push_back(pn[ids[2]] + offset);

      // plane 0
      connIds.push_back(ids[0]);
      connIds.push_back(ids[1]);
      connIds.push_back(ids[2]);
    }
  }

  return connIds;
}

} // namespace viskores_internal
} // namespace fides

#endif // fides_viskores_internal_GTCConnectivity_h
