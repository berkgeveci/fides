//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef adis_metadata_MetaData_H_
#define adis_metadata_MetaData_H_

#include "Keys.h"

#include <vtkm/cont/Field.h>

#include <cstddef>
#include <functional>
#include <unordered_map>

namespace adis
{
namespace metadata
{

struct MetaDataItem
{
protected:
  virtual void MakePolymorphic() {}
};

struct Size : public MetaDataItem
{
  Size(size_t nItems) : NumberOfItems(nItems) {}
  size_t NumberOfItems;
};

struct Index : public MetaDataItem
{
  Index(size_t idx) : Data(idx) {}
  size_t Data;
};

struct FieldInformation
{
  FieldInformation(std::string name, vtkm::cont::Field::Association assoc) :
    Name(name), Association(assoc) {}
  std::string Name;
  vtkm::cont::Field::Association Association;
};

template<typename T>
struct Vector : public MetaDataItem
{
  Vector(std::vector<T> vec) : Data(vec) {}
  Vector() {}
  std::vector<T> Data;
};

class MetaData
{
public:
  template<typename T>
  void Set(adis::keys::KeyType key, const T& item)
  {
    static_assert( !std::is_same<T, adis::metadata::MetaDataItem>::value, "it is not allowed to pass base type (MetaDataItem) to Set()." );
    std::unique_ptr<T> it(new T(item));
    this->Data[key] = std::move(it);
  }

  template<typename T>
  const T& Get(adis::keys::KeyType key) const
  {
    auto itr = this->Data.find(key);
    if(itr == this->Data.end())
    {
      throw std::runtime_error("Item not found.");
    }
    T* value = dynamic_cast<T*>(itr->second.get());
    return *value;
  }

  bool Has(adis::keys::KeyType key) const
  {
    auto itr = this->Data.find(key);
    if(itr == this->Data.end())
    {
      return false;
    }
    return true;
  }

private:
  using MetaDataType = std::unordered_map<adis::keys::KeyType,
    std::unique_ptr<MetaDataItem> >;
  MetaDataType Data;
};
}
}

#endif