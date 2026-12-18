//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

// Builds an IR with fides_ir alone and checks who owns its array: the
// producer's memory lives while the builder or a Buffer read from it holds it,
// and is freed after both are gone.

#include <fides/IRDecode.h>
#include <fides/OutputBuilder.h>

#include <iostream>
#include <memory>
#include <vector>

int main()
{
  fides::OutputBuilder builder;
  conduit::Node& part = builder.AddPartition(builder.AddItem());
  part["geometry/space/family"] = "H1";

  auto points =
    std::make_shared<std::vector<double>>(std::vector<double>{ 0, 0, 0, 1, 0, 0, 0, 1, 0 });
  builder.BindBuffer(
    part["geometry"],
    "values",
    fides::Buffer(std::shared_ptr<void>(points, points->data()), 3, 3, fides::DataType::Float64));
  std::weak_ptr<std::vector<double>> watch = points;
  points.reset();

  fides::Buffer b = fides::BufferFromNode(builder, part["geometry"], "values");
  std::cout << "tuples " << b.NumValues << ", type " << fides::DataTypeName(b.Type)
            << ", alive while the builder holds it: " << !watch.expired() << "\n";
  builder.Reset();
  b = fides::Buffer();
  std::cout << "freed after Reset() and the Buffer: " << watch.expired() << "\n";
  return watch.expired() ? 0 : 1;
}
