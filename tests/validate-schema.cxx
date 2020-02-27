//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <string>
#include <ios>
#include <iostream>
#include <fstream>
#include <vector>

#include <adis_rapidjson.h>
#include ADIS_RAPIDJSON(rapidjson/error/en.h)
#include ADIS_RAPIDJSON(rapidjson/filereadstream.h)
#include ADIS_RAPIDJSON(rapidjson/schema.h)
#include ADIS_RAPIDJSON(rapidjson/stringbuffer.h)
#include ADIS_RAPIDJSON(rapidjson/prettywriter.h)

int main(int argc, char *argv[])
{
  if (argc != 3)
  {
    std::cerr << "Usage: schemavalidator schema.json input.json" << std::endl;
    return EXIT_FAILURE;
  }

  // Read a JSON schema from file into Document
  FILE *schemafp = std::fopen(argv[1], "rb");
  if (!schemafp)
  {
    throw std::ios_base::failure("Unable to open schema file; Does " +
      std::string(argv[1]) + "exist?");
  }

  std::vector<char> schemaBuf(65536);
  rapidjson::FileReadStream schemaStream(schemafp, schemaBuf.data(), schemaBuf.size());
  rapidjson::Document d;
  d.ParseStream(schemaStream);
  if (d.HasParseError())
  {
    std::cerr << "Schema file" <<  argv[1] << "is not a valid JSON " << std::endl;
    std::cerr << rapidjson::GetParseError_En(d.GetParseError()) << std::endl;
    return EXIT_FAILURE;
  }

  // Then convert the Document into SchemaDocument
  rapidjson::SchemaDocument schemaDoc(d);

  // Read JSON file into Document
  FILE *jsonfp = std::fopen(argv[2], "rb");
  if (!jsonfp)
  {
    throw std::ios_base::failure("Unable to open schema file; Does " +
      std::string(argv[2]) + "exist?");
  }

  std::vector<char> jsonBuf(65536);
  rapidjson::FileReadStream jsonStream(jsonfp, jsonBuf.data(), jsonBuf.size());
  rapidjson::Document jsonDoc;
  jsonDoc.ParseStream(jsonStream);
  if (jsonDoc.HasParseError())
  {
    std::cerr << "JSON file "<< argv[2] << "is not a valid JSON"  << std::endl;
    std::cerr << rapidjson::GetParseError_En(jsonDoc.GetParseError()) << std::endl;
    return EXIT_FAILURE;
  }

  //Check Document d according to sd
  rapidjson::SchemaValidator validator(schemaDoc);
  if (!jsonDoc.Accept(validator))
  {
    // Input JSON is invalid according to the schema
    // Output diagnostic information
    rapidjson::StringBuffer sb;
    validator.GetInvalidSchemaPointer().StringifyUriFragment(sb);
    std::cout << "Invalid schema: " << sb.GetString() << std::endl;
    std::cout << "Invalid keyword: " << validator.GetInvalidSchemaKeyword() << std::endl;
    sb.Clear();
    validator.GetInvalidDocumentPointer().StringifyUriFragment(sb);
    std::cout << "Invalid document: " << sb.GetString() << std::endl;
    return EXIT_FAILURE;
  }
  else
  {
    std::cout << "Valid document" << std::endl;
  }

  return 0;
}
