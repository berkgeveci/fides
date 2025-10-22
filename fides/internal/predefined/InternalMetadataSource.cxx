//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/DataSourceFactory.h>
#include <fides/internal/predefined/InternalMetadataSource.h>
// WSW TODO: Should not need to include DataSource subtypes
#include <fides/ADIOSDataSource.h>
namespace fides
{
namespace predefined
{

namespace detail
{

std::string ReadSingleValue(std::shared_ptr<fides::io::DataSource> source,
                            const std::string& attrName)
{
  if (source->GetAttributeType(attrName) != "string")
  {
    throw std::runtime_error("Attribute " + attrName + " should have type string");
  }
  auto attr = source->ReadAttribute(attrName);
  if (attr.size() != 1)
  {
    throw std::runtime_error("Fides was not able to read " + attrName + " from " +
                             source->GetDescription());
  }
  return attr[0];
}

};

InternalMetadataSource::InternalMetadataSource(const std::string& filename)
{
  // WSW TODO: More refactoring needed to support other data source types here
  this->Source = fides::io::CreateDataSource("adios");
  ADIOSDataSource* src = dynamic_cast<ADIOSDataSource*>(this->Source.get());
  if (src)
  {
    src->Mode = fides::io::FileNameMode::Relative;
    src->FileName = filename;
    src->StreamingMode = false;
    src->OpenSource(filename);
  }
}

InternalMetadataSource::InternalMetadataSource(std::shared_ptr<fides::io::DataSource> source)
  : Source(source)
{
}

InternalMetadataSource::~InternalMetadataSource() = default;

std::string InternalMetadataSource::GetDataModelName(const std::string& attrName)
{
  return detail::ReadSingleValue(this->Source, attrName);
}

DataModelTypes InternalMetadataSource::GetDataModelType(const std::string& attrName)
{
  auto model = detail::ReadSingleValue(this->Source, attrName);
  return ConvertDataModelToEnum(model);
}

std::string InternalMetadataSource::GetDataModelCellType(const std::string& attrName)
{
  return detail::ReadSingleValue(this->Source, attrName);
}

std::string InternalMetadataSource::GetAttributeType(const std::string& attrName)
{
  return this->Source->GetAttributeType(attrName);
}

}
}
