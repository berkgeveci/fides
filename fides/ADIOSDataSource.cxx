//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#include <fides/ADIOSDataSource.h>

#if FIDES_USE_MPI
#include <fides/fides_mpi.h>
#endif

#include <algorithm>
#include <iostream>
#include <iterator>
#include <numeric>


template <typename T>
std::ostream& operator<<(std::ostream& out, const std::vector<T>& v)
{
  if (!v.empty())
  {
    out << "[";
    std::copy(v.begin(), v.end(), std::ostream_iterator<T>(out, ", "));
    out << "]";
  }
  return out;
}

namespace
{
inline adios2::Mode ToAdiosMode(fides::io::ReadMode mode)
{
  return mode == fides::io::ReadMode::Sync ? adios2::Mode::Sync : adios2::Mode::Deferred;
}

std::vector<std::string> SplitString(const std::string& input, char sep)
{
  std::vector<std::string> result;
  if (input.empty())
  {
    return result;
  }
  std::string::size_type pos1 = 0;
  std::string::size_type pos2 = input.find(sep, pos1);
  while (pos2 != std::string::npos)
  {
    result.push_back(input.substr(pos1, pos2 - pos1));
    pos1 = pos2 + 1;
    pos2 = input.find(sep, pos1 + 1);
  }
  result.push_back(input.substr(pos1, pos2 - pos1));

  return result;
}

std::string JoinString(const std::vector<std::string>& words, char sep)
{
  std::string result;
  std::size_t i = 0;
  for (; i < words.size() - 1; ++i)
  {
    result += words[i];
    result += sep;
  }
  result += words[i];
  return result;
}

// The variable types for which ADIOS2 keeps a min/max (adios2::TypeHasMinMax).
// Notably not char, string or complex.
bool TypeHasMinMax(const std::string& type)
{
  static const std::set<std::string> types = { "int8_t",  "int16_t",  "int32_t",    "int64_t",
                                               "uint8_t", "uint16_t", "uint32_t",   "uint64_t",
                                               "float",   "double",   "long double" };
  return types.count(type) > 0;
}
}

namespace fides
{
namespace io
{

ADIOSDataSource::ADIOSDataSource()
{
#if FIDES_USE_MPI
  this->Comm = MPI_COMM_NULL;
#endif
}

#if FIDES_USE_MPI
ADIOSDataSource::ADIOSDataSource(MPI_Comm comm)
{
  this->Comm = comm;
}
#endif

ADIOSDataSource::~ADIOSDataSource() = default;

void ADIOSDataSource::SetEngineType(const std::string engine_type)
{
  if (engine_type == "BPFile")
  {
    this->AdiosEngineType = EngineType::BPFile;
  }
  else if (engine_type == "SST")
  {
    this->AdiosEngineType = EngineType::SST;
  }
  else if (engine_type == "Inline")
  {
    this->AdiosEngineType = EngineType::Inline;
  }
  else
  {
    throw std::runtime_error("parameter engine_type must be BPFile, SST or Inline.");
  }
}

void ADIOSDataSource::SetDataSourceParameters(const DataSourceParams& params)
{
  this->SourceParams = params;
}

void ADIOSDataSource::SetDataSourceIO(void* io)
{
  if (!io)
  {
    return;
  }
  this->AdiosIO = *(reinterpret_cast<adios2::IO*>(io));
  this->SetupEngine();
  this->OpenSource(this->ReaderID);
}

void ADIOSDataSource::SetDataSourceIO(const std::string& ioAddress)
{
  uintptr_t hexAddress = static_cast<uintptr_t>(std::stoull(ioAddress, nullptr, 16));
  // NOLINTNEXTLINE(performance-no-int-to-ptr)
  this->AdiosIO = *(reinterpret_cast<adios2::IO*>(hexAddress));
  this->SetupEngine();
  this->OpenSource(this->ReaderID);
}

void ADIOSDataSource::SetupEngine()
{
  auto it = this->SourceParams.find("engine_type");
  if (it != this->SourceParams.end())
  {
    std::string engine = it->second;
    this->SetEngineType(engine);
  }

  if (this->AdiosEngineType == EngineType::BPFile)
  {
    this->AdiosIO.SetEngine("BPFile");
  }
  else if (this->AdiosEngineType == EngineType::SST)
  {
    this->AdiosIO.SetEngine("SST");
  }
  else if (this->AdiosEngineType == EngineType::Inline)
  {
    if (!this->AdiosIO)
    {
      throw std::runtime_error("Inline engine requires passing (to DataSetReader) "
                               "a valid pointer to an adios2::IO object.");
    }
    this->AdiosIO.SetEngine("Inline");
  }
  else
  {
    throw std::runtime_error("parameter engine_type must be BPFile, SST or Inline.");
  }

  it = this->SourceParams.find("verbose");
  if (it != this->SourceParams.end())
  {
    this->AdiosIO.SetParameter("verbose", it->second);
  }
}

std::map<std::string, adios2::Params>::iterator ADIOSDataSource::FindVariable(
  const std::string& name,
  const fides::metadata::MetaData& selections)
{
  std::string fullVarName = name;
  if (selections.Has(fides::keys::GROUP_SELECTION()))
  {
    const auto& group =
      selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
    if (!group.empty())
    {
      fullVarName = group + "/" + name;
    }
  }
  return this->AvailVars.find(fullVarName);
}

std::map<std::string, adios2::Params>::iterator ADIOSDataSource::FindAttribute(
  const std::string& name,
  const fides::metadata::MetaData& selections)
{
  std::string fullAttrName = name;
  if (selections.Has(fides::keys::GROUP_SELECTION()))
  {
    const auto& group =
      selections.Get<fides::metadata::String>(fides::keys::GROUP_SELECTION()).Data;
    if (!group.empty())
    {
      fullAttrName = group + "/" + name;
    }
  }
  return this->AvailAtts.find(fullAttrName);
}

void ADIOSDataSource::OpenSource(const std::unordered_map<std::string, std::string>& paths,
                                 const std::string& dataSourceName,
                                 bool useMPI /* = true */)
{
  if (this->Reader)
  {
    return;
  }

  auto itr = paths.find(dataSourceName);
  std::string path;
  if (itr != paths.end())
  {
    path = itr->second;
  }
  else
  {
    if (!this->RelativePath.empty())
    {
      path = this->RelativePath;
    }
    else
    {
      throw std::runtime_error("Could not find data_source with name " + dataSourceName +
                               " among the input paths.");
    }
  }

  path += this->FileName;
  this->OpenSource(path, useMPI);
}

void ADIOSDataSource::OpenSource(const std::string& fname, bool useMPI /* = true */)
{
  //if the reader (ADIOS engine) is already been set, do nothing
  if (this->Reader)
  {
    return;
  }

  if (!this->AdiosIO)
  {
    if (!this->Adios)
    {
      //if the factory pointer and the specific IO is empty
      //reset the implementation
#if FIDES_USE_MPI
      if (useMPI)
      {
        this->Adios.reset(new adios2::ADIOS(this->Comm));
      }
      else
      {
        this->Adios.reset(new adios2::ADIOS);
      }
#else
      // The ADIOS2 docs say "do not use () for the empty constructor"
      // See here: https://adios2.readthedocs.io/en/latest/components/components.html#components-overview
      this->Adios.reset(new adios2::ADIOS);
#endif
    }
    //if the factory is not empty, generate the io used by fides internally
    this->AdiosIO = this->Adios->DeclareIO("adios-io-read");
    this->SetupEngine();
  }
  auto mode = adios2::Mode::Read;
  if (!this->StreamingMode)
  {
    mode = adios2::Mode::ReadRandomAccess;
  }

  auto engineValue = this->AdiosIO.Open(fname, mode);
  this->Reader = std::make_shared<adios2::Engine>(std::move(engineValue));
  this->Refresh();
}

void ADIOSDataSource::Close()
{
  if (this->Reader)
  {
    this->Reader->Close();
    this->PendingBuffers.clear();
  }
}

void ADIOSDataSource::Refresh()
{
  // Ask ADIOS2 for the names only. With full info it also computes every
  // variable's shape and min/max, and on BP4 the min/max of a local array uses
  // the block selected for it in an earlier step: that throws when the step has
  // fewer blocks, inside a noexcept function, which terminates the process.
  // Fides needs only the type here.
  this->AvailVars = this->AdiosIO.AvailableVariables(true);
  for (auto& var : this->AvailVars)
  {
    var.second["Type"] = this->AdiosIO.VariableType(var.first);
  }
  this->AvailAtts = this->AdiosIO.AvailableAttributes();
  // refresh available groups
  this->AvailGroups.clear();
  for (const auto& availItems : { this->AvailAtts, this->AvailVars })
  {
    for (const auto& item : availItems)
    {
      const auto& fullName = item.first;
      auto pieces = SplitString(fullName, '/');
      if (pieces.size() < 2)
      {
        continue;
      }
      const auto lastPiece = pieces.back();
      pieces.pop_back();
      // FidesWriter puts the fields of a single data set in "points/<name>",
      // "cells/<name>" and "field_data/<name>", next to its own variables,
      // which have no prefix. A field named like one of those
      // ("points/coordinates" next to "coordinates") is not the data set of
      // a group "points".
      if ((pieces.front() == "points" || pieces.front() == "cells" ||
           pieces.front() == "field_data") &&
          this->AvailVars.count(lastPiece) > 0)
      {
        continue;
      }
      this->AvailGroups[lastPiece].insert(JoinString(pieces, '/'));
    }
  }
}

struct FidesArrayMemoryRequirements
{
  /// Total number of elements.
  size_t Size;
  /// Location of the first element - local to the block.
  adios2::Dims Start;
  /// Number of elements in each dimension - local to the block.
  adios2::Dims Count;
  /// Does this memory describe shared points as well?
  /// This is used to decide whether `SetSelection` of `SetBlockSelection` is called for global
  /// arrays distributed across blocks.
  bool HasSharedPoints;
};

inline std::ostream& operator<<(std::ostream& os, const FidesArrayMemoryRequirements& memReqs)
{
  os << "FidesArrayMemoryRequirements: \n";
  os << "\tSize: " << memReqs.Size << "\n";
  for (size_t dim = 0; dim < memReqs.Start.size(); ++dim)
  {
    os << "\tStart[" << dim << "]: " << memReqs.Start[dim] << "\n";
    os << "\tCount[" << dim << "]: " << memReqs.Count[dim] << "\n";
  }
  os << "\tHasSharedPoints: " << memReqs.HasSharedPoints;
  return os;
}

size_t GetBufferSize(const adios2::Dims& shape)
{
  size_t size = 1;
  for (const auto& n : shape)
  {
    size *= n;
  }
  return size;
}

// Set 1 to enable debug prints of array memory requirements.
#define FidesArrayMemoryRequirements_DEBUG 0

template <typename VariableType,
          typename BlocksInfoType = typename adios2::Variable<VariableType>::Info>
FidesArrayMemoryRequirements GetVariableMemoryRequirements(
  std::vector<BlocksInfoType>& blocksInfo,
  adios2::Variable<VariableType>& varADIOS2,
  size_t blockId,
  bool createSharedPoints = false)
{
  if (blockId >= blocksInfo.size())
  {
    std::stringstream ss;
    ss << __FILE__ << ":" << __LINE__;
    ss << " Cannot read block " << blockId << " for variable " << varADIOS2.Name()
       << "; there are only " << blocksInfo.size() << " blocks.";
    throw std::invalid_argument(ss.str());
  }
  const auto& blockInfo = blocksInfo[blockId];

#if FidesArrayMemoryRequirements_DEBUG
  std::cout << "GetVariableMemoryRequirements for " << varADIOS2.Name() << " in block " << blockId
            << std::endl;
#endif
  FidesArrayMemoryRequirements memoryRequirements = {};
  // sane defaults correspond to whatever the variable and block info have.
  memoryRequirements.Start = blockInfo.Start;
  memoryRequirements.Count = blockInfo.Count;
  memoryRequirements.Size = GetBufferSize(blockInfo.Count);
  memoryRequirements.HasSharedPoints = false;
#if FidesArrayMemoryRequirements_DEBUG
  std::cout << "Default " << memoryRequirements << std::endl;
#endif
  // start and count will be adjusted depending on the value of Variable::ShapeID().
  switch (varADIOS2.ShapeID())
  {
    case adios2::ShapeID::GlobalArray:
    {
      if (createSharedPoints)
      {
        const auto& nDims = blockInfo.Start.size();
        for (size_t dim = 0; dim < nDims; ++dim)
        {
          // grow by one index for all blocks whose start > 0
          const bool extendDimensions = blockInfo.Start[dim] > 0;
          const size_t indexDelta = static_cast<size_t>(extendDimensions);
          memoryRequirements.Start[dim] -= indexDelta;
          memoryRequirements.Count[dim] += indexDelta;
          memoryRequirements.HasSharedPoints |= extendDimensions;
        }
        // size will include shared points
        memoryRequirements.Size = GetBufferSize(memoryRequirements.Count);
      }
      break;
    }
    default:
      // all other types return un-modified shape and buffer size.
      break;
  }
  if (memoryRequirements.Size == 0)
  {
    throw std::runtime_error("Zero-sized read detected for variable " + varADIOS2.Name());
  }
#if FidesArrayMemoryRequirements_DEBUG
  std::cout << "New " << memoryRequirements << std::endl;
#endif
  return memoryRequirements;
}

/// This method makes an appropriate selection on the variable.
///  - applies an extended selection using `SetSelection` if memory requirements deem that's necessary.
///  - otherwise, applies a block selection using `SetBlockSelection`
template <typename VariableType>
void PrepareVariableSelection(adios2::Variable<VariableType>& varADIOS2,
                              const FidesArrayMemoryRequirements& memoryRequirements,
                              const std::size_t blockId)
{
  if (memoryRequirements.HasSharedPoints)
  {
    varADIOS2.SetSelection({ memoryRequirements.Start, memoryRequirements.Count });
  }
  else
  {
    // ADIOS2 calls `SetSelection`
    varADIOS2.SetBlockSelection(blockId);
  }
}

/// Select the step of \c varADIOS2 to read and set \c step to the step
/// argument BlocksInfo expects for it. Returns false when the variable has no
/// data in the selected step: it is absent from that step, as when reading
/// step by step.
///
/// In random-access mode ADIOS2 numbers a variable's steps among the steps
/// that hold it: SetStepSelection takes that relative step, and so does
/// BlocksInfo for BP5 (BP4's takes the absolute step). Passing the file's
/// step reads a variable missing from some steps from the wrong one. Without
/// a step selection (a static variable), the first step that holds the
/// variable is read. A source with a single step (e.g. a mesh file read with
/// a multi-step data file) is read at that step whatever step is selected.
template <typename VariableType>
bool SelectVariableStep(adios2::Engine& reader,
                        adios2::Variable<VariableType>& varADIOS2,
                        const fides::metadata::MetaData& selections,
                        bool streaming,
                        size_t& step)
{
  step = reader.CurrentStep();
  // Not OpenMode(): BP3 reports Read for a file opened for random access.
  if (streaming || reader.Steps() <= 1)
  {
    return true;
  }
  std::vector<size_t> absolute;
  try
  {
    absolute = reader.GetAbsoluteSteps(varADIOS2);
  }
  catch (const std::exception&)
  {
    // An engine that cannot map steps: take the selected step as the
    // variable's own, which holds when the variable is in every step.
    if (selections.Has(fides::keys::STEP_SELECTION()) && varADIOS2.Steps() > 1)
    {
      step = selections.Get<fides::metadata::Index>(fides::keys::STEP_SELECTION()).Data;
      varADIOS2.SetStepSelection({ step, 1 });
    }
    return true;
  }
  if (absolute.empty())
  {
    return false;
  }
  size_t relative = 0;
  if (selections.Has(fides::keys::STEP_SELECTION()))
  {
    const size_t selected =
      selections.Get<fides::metadata::Index>(fides::keys::STEP_SELECTION()).Data;
    auto it = std::find(absolute.begin(), absolute.end(), selected);
    if (it == absolute.end())
    {
      return false;
    }
    relative = static_cast<size_t>(std::distance(absolute.begin(), it));
  }
  varADIOS2.SetStepSelection({ relative, 1 });
  step = reader.Type().find("BP5") != std::string::npos ? relative : absolute[relative];
  return true;
}

template <typename VariableType>
fides::RawArray ReadVariableInternal(std::shared_ptr<adios2::Engine> reader,
                                     adios2::Variable<VariableType>& varADIOS2,
                                     size_t blockId,
                                     EngineType engineType,
                                     size_t step,
                                     adios2::Mode mode,
                                     std::vector<std::shared_ptr<void>>& pendingBuffers,
                                     IsVector isit = IsVector::Auto,
                                     bool createSharedPoints = false)
{
  auto blocksInfo = reader->BlocksInfo(varADIOS2, step);
  // BP5 stores a block with no elements, e.g. the cell-grid writer's block
  // for a partition without cells of a cell type, or the data-set writer's
  // cell blocks for a partition with points but no cells. Read it as a
  // typed empty array (the variable's element type, and its component count
  // for a vector) instead of issuing a Get; the IR keeps it as a typed
  // zero-length leaf. (BP4 reports an empty 1-D block as having one
  // element, so this cannot catch those.)
  if (blockId < blocksInfo.size())
  {
    const auto& count = blocksInfo[blockId].Count;
    if (std::find(count.begin(), count.end(), size_t{ 0 }) != count.end())
    {
      const bool isVector = isit == IsVector::Auto ? count.size() == 2 : isit == IsVector::Yes;
      const int numComponents = isVector && count.back() > 0 ? static_cast<int>(count.back()) : 1;
      return fides::RawArray(nullptr, 0, numComponents, fides::GetDataType<VariableType>());
    }
  }
  auto memoryRequirements =
    GetVariableMemoryRequirements(blocksInfo, varADIOS2, blockId, createSharedPoints);
  const auto& shape = memoryRequirements.Count;
  auto& bufSize = memoryRequirements.Size;

  PrepareVariableSelection(varADIOS2, memoryRequirements, blockId);

  // This logic is used to determine if a variable is a
  // vector (in which case we need to read it as 2D) or
  // not (in which case we need to read it as 1D even when
  // it is a multi-dimensional variable because Viskores expects
  // it as such)
  bool isVector;
  if (isit == IsVector::Auto)
  {
    // If we are in auto mode, assume all 2D variables are
    // vectors. This is the default.
    isVector = shape.size() == 2;
  }
  else
  {
    // Otherwise, use what the data model says.
    isVector = isit == IsVector::Yes;
  }

  int numComponents = 1;
  size_t numValues = bufSize;
  if (isVector)
  {
    const size_t nDims = shape.size();
    numComponents = static_cast<int>(shape[nDims - 1]);
    numValues = bufSize / static_cast<size_t>(numComponents);
  }

  if (engineType == EngineType::Inline)
  {
    reader->Get(varADIOS2, blocksInfo[blockId]);
    reader->PerformGets();

    // Get pointer to the data buffer we want to share access to
    const VariableType* vecData = blocksInfo[blockId].Data();

    // For inline engine, wrap the ADIOS2-owned pointer with a no-op deleter,
    // and also copy a shared handle to the engine so we keep it alive at
    // least until the RawArray we're handing back goes out of scope.
    std::shared_ptr<void> buf(
      const_cast<VariableType*>(vecData), [engineHandle = reader, blocksInfo](void*) {
        // Even though we don't actually need to do anything in the custom
        // deleter, we need it so that, via its captured context, we keep the
        // buffer and the engine around until the last shared_ptr goes away.
      });
    return fides::RawArray(
      std::move(buf), numValues, numComponents, fides::GetDataType<VariableType>());
  }
  else
  {
    // Allocate our own buffer; mode is set by the caller (Deferred by
    // default, Sync only when the caller needs the data immediately).
    auto raw = fides::AllocateRawArray<VariableType>(numValues, numComponents);
    VariableType* buffer = raw.template GetWritePointer<VariableType>();
    if (mode == adios2::Mode::Deferred)
    {
      // ADIOS2 only fills the buffer at the next PerformGets/EndStep/Close.
      // Keep it alive until then, even if the caller drops the returned
      // array (e.g., while unwinding from an error in a later read).
      pendingBuffers.push_back(raw.Data);
    }
    reader->Get(varADIOS2, buffer, mode);
    return raw;
  }
}

// Inline engine is not supported for multiblock read into a contiguous array
template <typename VariableType>
fides::RawArray ReadMultiBlockVariableInternal(std::shared_ptr<adios2::Engine> reader,
                                               adios2::Variable<VariableType>& varADIOS2,
                                               std::vector<size_t> blocks,
                                               size_t step,
                                               adios2::Mode mode,
                                               std::vector<std::shared_ptr<void>>& pendingBuffers,
                                               IsVector isit)
{
  auto blocksInfo = reader->BlocksInfo(varADIOS2, step);
  size_t bufSize = 0;
  std::vector<size_t> blockSizes;
  blockSizes.reserve(blocks.size());
  // The number of components, decided per block as ReadVariableInternal
  // does; the blocks must agree on it. An empty block counts too, from its
  // last dimension, unless that is 0.
  int numComponents = 0;
  auto componentsOf = [isit](const std::vector<size_t>& count) {
    const bool isVector = isit == IsVector::Auto ? count.size() == 2 : isit == IsVector::Yes;
    return isVector && !count.empty() && count.back() > 0 ? static_cast<int>(count.back()) : 1;
  };
  auto agree = [&numComponents, &varADIOS2](int components) {
    if (numComponents != 0 && numComponents != components)
    {
      throw std::runtime_error("The blocks of variable " + varADIOS2.Name() +
                               " read as one array have different numbers of components (" +
                               std::to_string(numComponents) + " and " +
                               std::to_string(components) + ").");
    }
    numComponents = components;
  };
  for (const auto& blockId : blocks)
  {
    // An empty block (see ReadVariableInternal) adds no values, and no Get
    // is issued for it.
    if (blockId < blocksInfo.size())
    {
      const auto& count = blocksInfo[blockId].Count;
      if (std::find(count.begin(), count.end(), size_t{ 0 }) != count.end())
      {
        if (count.empty() || count.back() > 0)
        {
          agree(componentsOf(count));
        }
        blockSizes.push_back(0);
        continue;
      }
    }
    const auto memoryRequirements = GetVariableMemoryRequirements(blocksInfo, varADIOS2, blockId);
    agree(componentsOf(memoryRequirements.Count));
    blockSizes.push_back(memoryRequirements.Size);
    bufSize += memoryRequirements.Size;
  }
  if (numComponents == 0)
  {
    numComponents = 1;
  }
  if (bufSize == 0)
  {
    // Only empty blocks: a typed empty array.
    return fides::RawArray(nullptr, 0, numComponents, fides::GetDataType<VariableType>());
  }

  auto raw = fides::AllocateRawArray<VariableType>(bufSize / static_cast<size_t>(numComponents),
                                                   numComponents);
  VariableType* buffer = raw.template GetWritePointer<VariableType>();
  if (mode == adios2::Mode::Deferred)
  {
    // See ReadVariableInternal: keep the buffer alive until the Gets run.
    pendingBuffers.push_back(raw.Data);
  }

  for (size_t i = 0; i < blocks.size(); ++i)
  {
    if (blockSizes[i] == 0)
    {
      continue;
    }
    auto blockId = blocks[i];
    varADIOS2.SetBlockSelection(blockId);
    reader->Get(varADIOS2, buffer, mode);
    // The next block goes right after this one, so advance by this block's
    // size.
    buffer += blockSizes[i];
  }

  return raw;
}

template <typename VariableType>
size_t GetNumberOfBlocksInternal(adios2::IO& adiosIO,
                                 std::shared_ptr<adios2::Engine> reader,
                                 const std::string& varName)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  auto blocksInfo = reader->BlocksInfo(varADIOS2, reader->CurrentStep());
  return blocksInfo.size();
}

template <typename VariableType>
std::vector<size_t> GetVariableShapeInternal(adios2::IO& adiosIO,
                                             std::shared_ptr<adios2::Engine> fidesNotUsed(reader),
                                             const std::string& varName)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  return varADIOS2.Shape();
}

template <typename VariableType>
size_t GetVariableStepsInternal(adios2::IO& adiosIO, const std::string& varName)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  return varADIOS2 ? varADIOS2.Steps() : 0;
}

template <typename VariableType>
std::vector<fides::RawArray> ReadVariableBlocksInternal(
  adios2::IO& adiosIO,
  std::shared_ptr<adios2::Engine> reader,
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  bool streaming,
  EngineType engineType,
  adios2::Mode mode,
  std::vector<std::shared_ptr<void>>& pendingBuffers,
  IsVector isit = IsVector::Auto,
  bool isMultiBlock = false,
  bool createSharedPoints = false)
{
  std::vector<fides::RawArray> arrays;
  if (selections.Has(fides::keys::BLOCK_SELECTION()) &&
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data.empty())
  {
    return arrays;
  }
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);

  if (!varADIOS2)
  {
    throw std::runtime_error("adiosIO.InquireVariable() failed on variable " + varName);
  }

  size_t step = 0;
  if (!SelectVariableStep(*reader, varADIOS2, selections, streaming, step))
  {
    return arrays;
  }
  auto blocksInfo = reader->BlocksInfo(varADIOS2, step);
  if (blocksInfo.empty())
  {
    return arrays;
  }
  std::vector<size_t> blocksToReallyRead;
  if (!selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    size_t nBlocks = blocksInfo.size();
    blocksToReallyRead.resize(nBlocks);
    std::iota(blocksToReallyRead.begin(), blocksToReallyRead.end(), 0);
  }
  else
  {
    const std::vector<size_t>& blocksToRead =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    blocksToReallyRead = blocksToRead;
  }

  // Validate the whole selection before queuing any Get, so an invalid block
  // id does not leave a partially queued read behind.
  for (auto blockId : blocksToReallyRead)
  {
    if (blockId >= blocksInfo.size())
    {
      throw std::invalid_argument("Cannot read block " + std::to_string(blockId) +
                                  " for variable " + varName + "; there are only " +
                                  std::to_string(blocksInfo.size()) + " blocks.");
    }
  }

  if (isMultiBlock)
  {
    if (engineType == EngineType::Inline)
    {
      throw std::runtime_error(
        "Inline engine is not supported when reading multiple blocks into a single "
        "contiguous array");
    }
    arrays.reserve(1);
    arrays.push_back(ReadMultiBlockVariableInternal<VariableType>(
      reader, varADIOS2, blocksToReallyRead, step, mode, pendingBuffers, isit));
  }
  else
  {
    arrays.reserve(blocksToReallyRead.size());
    for (auto blockId : blocksToReallyRead)
    {
      arrays.push_back(ReadVariableInternal<VariableType>(reader,
                                                          varADIOS2,
                                                          blockId,
                                                          engineType,
                                                          step,
                                                          mode,
                                                          pendingBuffers,
                                                          isit,
                                                          createSharedPoints));
    }
  }

  return arrays;
}

template <typename VariableType>
std::vector<fides::RawArray> GetDimensionsInternal(adios2::IO& adiosIO,
                                                   std::shared_ptr<adios2::Engine> reader,
                                                   const std::string& varName,
                                                   const fides::metadata::MetaData& selections,
                                                   bool streaming,
                                                   bool createSharedPoints = false)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  size_t step = 0;
  if (!SelectVariableStep(*reader, varADIOS2, selections, streaming, step))
  {
    // The variable is absent from the selected step, as when reading step
    // by step: there are no dimensions to report.
    return {};
  }

  auto blocksInfo = reader->BlocksInfo(varADIOS2, step);
  if (blocksInfo.empty())
  {
    throw std::runtime_error("blocksInfo is 0 for variable: " + varName);
  }

  std::vector<size_t> blocksToReallyRead;
  if (!selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    size_t nBlocks = blocksInfo.size();
    blocksToReallyRead.resize(nBlocks);
    std::iota(blocksToReallyRead.begin(), blocksToReallyRead.end(), 0);
  }
  else
  {
    const std::vector<size_t>& blocksToRead =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
    if (blocksToRead.empty())
    {
      return std::vector<fides::RawArray>();
    }
    blocksToReallyRead = blocksToRead;
  }

  std::vector<fides::RawArray> arrays;
  arrays.reserve(blocksToReallyRead.size());

  for (auto blockId : blocksToReallyRead)
  {
    const auto memoryRequirements =
      GetVariableMemoryRequirements(blocksInfo, varADIOS2, blockId, createSharedPoints);
    std::vector<size_t> shape = memoryRequirements.Count;
    std::reverse(shape.begin(), shape.end());
    std::vector<size_t> start = memoryRequirements.Start;
    std::reverse(start.begin(), start.end());
    shape.insert(shape.end(), start.begin(), start.end());

    // Store the shape/start data as a RawArray of size_t
    // A scalar has no dimensions: nothing to copy (memcpy must not get the
    // null data() of an empty vector).
    auto raw = fides::AllocateRawArray<size_t>(shape.size());
    if (!shape.empty())
    {
      std::memcpy(raw.GetWritePointer<size_t>(), shape.data(), shape.size() * sizeof(size_t));
    }
    arrays.push_back(std::move(raw));
  }

  return arrays;
}

template <typename VariableType>
bool GetVariableBlockMinMaxInternal(adios2::IO& adiosIO,
                                    std::shared_ptr<adios2::Engine> reader,
                                    const std::string& varName,
                                    const fides::metadata::MetaData& selections,
                                    bool streaming,
                                    std::vector<std::pair<double, double>>& ranges)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  if (!varADIOS2)
  {
    return false;
  }

  size_t step = 0;
  if (!SelectVariableStep(*reader, varADIOS2, selections, streaming, step))
  {
    ranges.clear();
    return true;
  }
  auto blocksInfo = reader->BlocksInfo(varADIOS2, step);
  if (blocksInfo.empty())
  {
    ranges.clear();
    return true;
  }

  std::vector<size_t> blocksToRead;
  if (selections.Has(fides::keys::BLOCK_SELECTION()))
  {
    blocksToRead =
      selections.Get<fides::metadata::Vector<size_t>>(fides::keys::BLOCK_SELECTION()).Data;
  }
  else
  {
    blocksToRead.resize(blocksInfo.size());
    std::iota(blocksToRead.begin(), blocksToRead.end(), 0);
  }

  ranges.clear();
  ranges.reserve(blocksToRead.size());
  for (auto blockId : blocksToRead)
  {
    if (blockId >= blocksInfo.size())
    {
      std::stringstream ss;
      ss << __FILE__ << ":" << __LINE__;
      ss << " Cannot read block metadata " << blockId << " for variable " << varADIOS2.Name()
         << "; there are only " << blocksInfo.size() << " blocks.";
      throw std::invalid_argument(ss.str());
    }
    const auto& blockInfo = blocksInfo[blockId];
    if (blockInfo.IsValue)
    {
      ranges.emplace_back(static_cast<double>(blockInfo.Value),
                          static_cast<double>(blockInfo.Value));
    }
    else if (blockInfo.Min <= blockInfo.Max)
    {
      ranges.emplace_back(static_cast<double>(blockInfo.Min), static_cast<double>(blockInfo.Max));
    }
    else
    {
      // Min/max information seems to be missing from at least one block. It is unlikely the
      // information will be provided for some blocks but not others, so just fail the entire
      // operation for simplicity.
      ranges.clear();
      return false;
    }
  }
  return true;
}

// Since this is grabbing a scalar variable, ADIOS should always be
// able to return the actual value immediately. The value is that of the
// selected step, chosen as for arrays (see SelectVariableStep): none when
// the variable is not in that step.
template <typename VariableType>
std::vector<fides::RawArray> GetScalarVariableInternal(adios2::IO& adiosIO,
                                                       std::shared_ptr<adios2::Engine> reader,
                                                       const std::string& varName,
                                                       const fides::metadata::MetaData& selections,
                                                       bool streaming)
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  if (!varADIOS2)
  {
    throw std::runtime_error("adiosIO.InquireVariable() failed on variable " + varName);
  }
  size_t step = 0;
  if (!SelectVariableStep(*reader, varADIOS2, selections, streaming, step))
  {
    return {};
  }

  auto raw = fides::AllocateRawArray<VariableType>(1);
  VariableType* buffer = raw.template GetWritePointer<VariableType>();
  // because we're getting a single value, we can use sync mode here
  // I think for most engines, it doesn't actually matter to specify this for
  // a single value (it will still be performed in sync),
  // but for Inline engine, you'll get an error if you don't specify sync mode
  reader->Get(varADIOS2, buffer, adios2::Mode::Sync);

  std::vector<fides::RawArray> retVal;
  retVal.push_back(std::move(raw));
  return retVal;
}

template <typename VariableType>
std::vector<fides::RawArray> GetTimeArrayInternal(
  adios2::IO& adiosIO,
  std::shared_ptr<adios2::Engine> reader,
  const std::string& varName,
  const fides::metadata::MetaData& fidesNotUsed(selections))
{
  auto varADIOS2 = adiosIO.InquireVariable<VariableType>(varName);
  auto numSteps = varADIOS2.Steps();
  varADIOS2.SetStepSelection({ varADIOS2.StepsStart(), numSteps });

  auto raw = fides::AllocateRawArray<VariableType>(numSteps);
  VariableType* buffer = raw.template GetWritePointer<VariableType>();
  reader->Get(varADIOS2, buffer, adios2::Mode::Sync);

  std::vector<fides::RawArray> retVal;
  retVal.push_back(std::move(raw));
  return retVal;
}

#define fidesTemplateMacro(call)                 \
  switch (type[0])                               \
  {                                              \
    case 'c':                                    \
    {                                            \
      using fides_TT = char;                     \
      return call;                               \
      break;                                     \
    }                                            \
    case 'f':                                    \
    {                                            \
      using fides_TT = float;                    \
      return call;                               \
      break;                                     \
    }                                            \
    case 'd':                                    \
    {                                            \
      using fides_TT = double;                   \
      return call;                               \
      break;                                     \
    }                                            \
    case 'i':                                    \
      if (type == "int")                         \
      {                                          \
        using fides_TT = int;                    \
        return call;                             \
      }                                          \
      else if (type == "int8_t")                 \
      {                                          \
        using fides_TT = int8_t;                 \
        return call;                             \
      }                                          \
      else if (type == "int16_t")                \
      {                                          \
        using fides_TT = int16_t;                \
        return call;                             \
      }                                          \
      else if (type == "int32_t")                \
      {                                          \
        using fides_TT = int32_t;                \
        return call;                             \
      }                                          \
      else if (type == "int64_t")                \
      {                                          \
        using fides_TT = int64_t;                \
        return call;                             \
      }                                          \
      break;                                     \
    case 'l':                                    \
      if (type == "long long int")               \
      {                                          \
        using fides_TT = long long int;          \
        return call;                             \
      }                                          \
      else if (type == "long int")               \
      {                                          \
        using fides_TT = long int;               \
        return call;                             \
      }                                          \
      break;                                     \
    case 's':                                    \
      if (type == "short")                       \
      {                                          \
        using fides_TT = short;                  \
        return call;                             \
      }                                          \
      else if (type == "signed char")            \
      {                                          \
        using fides_TT = signed char;            \
        return call;                             \
      }                                          \
      break;                                     \
    case 'u':                                    \
      if (type == "unsigned char")               \
      {                                          \
        using fides_TT = unsigned char;          \
        return call;                             \
      }                                          \
      else if (type == "unsigned int")           \
      {                                          \
        using fides_TT = unsigned int;           \
        return call;                             \
      }                                          \
      else if (type == "unsigned long int")      \
      {                                          \
        using fides_TT = unsigned long int;      \
        return call;                             \
      }                                          \
      else if (type == "unsigned long long int") \
      {                                          \
        using fides_TT = unsigned long long int; \
        return call;                             \
      }                                          \
      else if (type == "uint8_t")                \
      {                                          \
        using fides_TT = uint8_t;                \
        return call;                             \
      }                                          \
      else if (type == "uint16_t")               \
      {                                          \
        using fides_TT = uint16_t;               \
        return call;                             \
      }                                          \
      else if (type == "uint32_t")               \
      {                                          \
        using fides_TT = uint32_t;               \
        return call;                             \
      }                                          \
      else if (type == "uint64_t")               \
      {                                          \
        using fides_TT = uint64_t;               \
        return call;                             \
      }                                          \
      break;                                     \
  }

std::vector<fides::RawArray> ADIOSDataSource::GetVariableDimensions(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  fides::FieldAssociation association)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    // previously we were throwing an error if the variable could not be found,
    // but it's possible that a variable may just not be available on a certain timestep.
    return std::vector<fides::RawArray>();
  }

  const std::string& type = itr->second["Type"];
  if (type.empty())
  {
    throw std::runtime_error("Variable type unavailable.");
  }

  if (this->AdiosEngineType == EngineType::Inline)
  {
    // in the inline case, Fides can't read from other blocks,
    // so we'll just set to false so we don't end up with junk
    // data.
    this->CreateSharedPoints = false;
  }

  const bool createSharedPoints =
    this->CreateSharedPoints && association != fides::FieldAssociation::Cells;

  fidesTemplateMacro(GetDimensionsInternal<fides_TT>(
    this->AdiosIO, this->Reader, itr->first, selections, this->StreamingMode, createSharedPoints));

  throw std::runtime_error("Unsupported variable type " + type);
}

bool ADIOSDataSource::GetVariableBlockMinMax(const std::string& varName,
                                             const fides::metadata::MetaData& selections,
                                             std::vector<std::pair<double, double>>& ranges)
{
  ranges.clear();
  if (!this->Reader || this->AdiosEngineType == EngineType::Inline)
  {
    return false;
  }

  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    return false;
  }
  const std::string& type = itr->second["Type"];
  if (!TypeHasMinMax(type))
  {
    return false;
  }

  fidesTemplateMacro(GetVariableBlockMinMaxInternal<fides_TT>(
    this->AdiosIO, this->Reader, itr->first, selections, this->StreamingMode, ranges));

  return false;
}

std::vector<fides::RawArray> ADIOSDataSource::GetScalarVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    // previously we were throwing an error if the variable could not be found,
    // but it's possible that a variable may just not be available on a certain timestep.
    return std::vector<fides::RawArray>();
  }

  const std::string& type = itr->second["Type"];
  if (type.empty())
  {
    throw std::runtime_error("Variable type unavailable.");
  }

  fidesTemplateMacro(GetScalarVariableInternal<fides_TT>(
    this->AdiosIO, this->Reader, itr->first, selections, this->StreamingMode));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::vector<fides::RawArray> ADIOSDataSource::GetTimeArray(
  const std::string& varName,
  const fides::metadata::MetaData& selections)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }

  if (this->AdiosEngineType != EngineType::BPFile)
  {
    throw std::runtime_error("A full time array can only be read when using BP files");
  }

  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    // previously we were throwing an error if the variable could not be found,
    // but it's possible that a variable may just not be available on a certain timestep.
    return std::vector<fides::RawArray>();
  }

  const std::string& type = itr->second["Type"];
  if (type.empty())
  {
    throw std::runtime_error("Variable type unavailable.");
  }

  fidesTemplateMacro(
    GetTimeArrayInternal<fides_TT>(this->AdiosIO, this->Reader, itr->first, selections));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::vector<fides::RawArray> ADIOSDataSource::ReadVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  IsVector isit,
  ReadMode mode)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    // previously we were throwing an error if the variable could not be found,
    // but it's possible that a variable may just not be available on a certain timestep.
    return std::vector<fides::RawArray>();
  }
  const std::string& type = itr->second["Type"];
  if (type.empty())
  {
    throw std::runtime_error("Variable type unavailable.");
  }

  if (this->AdiosEngineType == EngineType::Inline)
  {
    // in the inline case, Fides can't read from other blocks,
    // so we'll just set to false so we don't end up with junk
    // data.
    this->CreateSharedPoints = false;
  }

  const adios2::Mode adiosMode = ToAdiosMode(mode);

  fidesTemplateMacro(ReadVariableBlocksInternal<fides_TT>(this->AdiosIO,
                                                          this->Reader,
                                                          itr->first,
                                                          selections,
                                                          this->StreamingMode,
                                                          this->AdiosEngineType,
                                                          adiosMode,
                                                          this->PendingBuffers,
                                                          isit,
                                                          false,
                                                          this->CreateSharedPoints));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::vector<fides::RawArray> ADIOSDataSource::ReadMultiBlockVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  ReadMode mode)
{
  return this->ReadMultiBlockVariable(varName, selections, IsVector::No, mode);
}

std::vector<fides::RawArray> ADIOSDataSource::ReadMultiBlockVariable(
  const std::string& varName,
  const fides::metadata::MetaData& selections,
  IsVector isit,
  ReadMode mode)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    // previously we were throwing an error if the variable could not be found,
    // but it's possible that a variable may just not be available on a certain timestep.
    return std::vector<fides::RawArray>();
  }
  const std::string& type = itr->second["Type"];
  if (type.empty())
  {
    throw std::runtime_error("Variable type unavailable.");
  }

  const adios2::Mode adiosMode = ToAdiosMode(mode);

  fidesTemplateMacro(ReadVariableBlocksInternal<fides_TT>(this->AdiosIO,
                                                          this->Reader,
                                                          itr->first,
                                                          selections,
                                                          this->StreamingMode,
                                                          this->AdiosEngineType,
                                                          adiosMode,
                                                          this->PendingBuffers,
                                                          isit,
                                                          true));

  throw std::runtime_error("Unsupported variable type " + type);
}

size_t ADIOSDataSource::GetNumberOfBlocks(const std::string& varName)
{
  return this->GetNumberOfBlocks(varName, "");
}

size_t ADIOSDataSource::GetNumberOfBlocks(const std::string& varName, const std::string& group)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  fides::metadata::MetaData selections;
  selections.Set<fides::metadata::String>(fides::keys::GROUP_SELECTION(), group);
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    return 0;
  }
  const std::string& type = itr->second["Type"];

  fidesTemplateMacro(GetNumberOfBlocksInternal<fides_TT>(this->AdiosIO, this->Reader, itr->first));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::set<std::string> ADIOSDataSource::GetGroupNames(const std::string& name) const
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot retrieve groups without setting the adios engine.");
  }
  auto itr = this->AvailGroups.find(name);
  if (itr != this->AvailGroups.end())
  {
    return itr->second;
  }
  else
  {
    return {};
  }
}

size_t ADIOSDataSource::GetNumberOfSteps()
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variable without setting the adios engine.");
  }
  size_t nSteps;
  try
  {
    nSteps = this->Reader->Steps();
  }
  // This is here to handle cases that do not support Steps()
  // such as the SST engine.
  catch (std::invalid_argument&)
  {
    nSteps = 0;
  }
  return nSteps;
}

bool ADIOSDataSource::IsWrittenOnce(const std::string& varName)
{
  if (this->StreamingMode || !this->Reader || this->GetNumberOfSteps() <= 1)
  {
    return false;
  }
  auto var = this->AvailVars.find(varName);
  if (var == this->AvailVars.end())
  {
    return false;
  }
  const std::string& type = var->second["Type"];

  fidesTemplateMacro(GetVariableStepsInternal<fides_TT>(this->AdiosIO, var->first) == 1);

  // fidesTemplateMacro does not cover long double, string or complex variables,
  // so those are never reported as written once. Fides does not read variables
  // of these types as arrays.
  return false;
}

void ADIOSDataSource::DoAllReads()
{
  // It's possible for a data source to exist, but not have the adios reader
  // be opened, so don't throw an error here.
  if (this->Reader)
  {
    this->Reader->PerformGets();
    // All deferred Gets have been served; their buffers are no longer ours to pin.
    this->PendingBuffers.clear();
  }
}

StepStatus ADIOSDataSource::BeginStep()
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variables without setting the adios engine.");
  }

  if (this->MostRecentStepStatus != StepStatus::EndOfStream)
  {
    if (this->DoNotCallNextBeginStep)
    {
      // this is necessary so we can appropriately handle BP5/SST when streaming and
      // the json info is in the adios file. if streaming, we have to call BeginStep
      // before we can read the json info. We'll handle this internally to try not to
      // complicate things for the user, so we need to make sure that when the user
      // calls PrepareNextStep that we don't call it on that source again or we'll
      // get an error about BeginStep being called twice.
      this->DoNotCallNextBeginStep = false;
      return this->MostRecentStepStatus;
    }

    auto retVal = this->Reader->BeginStep();
    switch (retVal)
    {
      case adios2::StepStatus::OK:
        this->Refresh();
        this->MostRecentStepStatus = StepStatus::OK;
        break;
      case adios2::StepStatus::NotReady:
        this->MostRecentStepStatus = StepStatus::NotReady;
        break;
      case adios2::StepStatus::EndOfStream:
        this->MostRecentStepStatus = StepStatus::EndOfStream;
        break;
      case adios2::StepStatus::OtherError:
        this->MostRecentStepStatus = StepStatus::OtherError;
        break;
      default:
        throw std::runtime_error("DataSource::BeginStep received unknown StepStatus from ADIOS");
    }
  }
  return this->MostRecentStepStatus;
}

size_t ADIOSDataSource::CurrentStep()
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot get step without setting the adios engine.");
  }

  return this->Reader->CurrentStep();
}

void ADIOSDataSource::EndStep()
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot read variables without setting the adios engine.");
  }

  if (this->MostRecentStepStatus == StepStatus::OK)
  {
    this->Reader->EndStep();
    this->PendingBuffers.clear();
  }
}

std::vector<size_t> ADIOSDataSource::GetVariableShape(std::string& varName)
{
  return this->GetVariableShape(varName, "");
}

std::vector<size_t> ADIOSDataSource::GetVariableShape(std::string& varName,
                                                      const std::string& group)
{
  if (!this->Reader)
  {
    throw std::runtime_error("Cannot get variable size without setting the adios engine.");
  }
  fides::metadata::MetaData selections;
  selections.Set<fides::metadata::String>(fides::keys::GROUP_SELECTION(), group);
  auto itr = this->FindVariable(varName, selections);
  if (itr == this->AvailVars.end())
  {
    throw std::runtime_error("Variable " + varName + " was not found.");
  }
  const std::string& type = itr->second["Type"];

  fidesTemplateMacro(GetVariableShapeInternal<fides_TT>(this->AdiosIO, this->Reader, itr->first));

  throw std::runtime_error("Unsupported variable type " + type);
}

std::string ADIOSDataSource::GetAttributeType(const std::string& attrName)
{
  return this->GetAttributeType(attrName, "");
}

std::string ADIOSDataSource::GetAttributeType(const std::string& attrName, const std::string& group)
{
  fides::metadata::MetaData selections;
  selections.Set<fides::metadata::String>(fides::keys::GROUP_SELECTION(), group);
  auto itr = this->FindAttribute(attrName, selections);
  if (itr == this->AvailAtts.end())
  {
    // Attributes can be optional so just return empty string if it isn't found
    return "";
  }
  return itr->second["Type"];
}

std::set<std::string> ADIOSDataSource::GetAttributeNames(const std::string& prefix)
{
  std::set<std::string> result;
  // Match "<prefix>/" so a prefix of "shape/vtkDGHex" does not also pick
  // up a sibling like "shape/vtkDGHexFoo/...". An empty prefix lists the
  // top-level components of every attribute name.
  const std::string match = prefix.empty() ? std::string() : prefix + "/";
  for (const auto& entry : this->AvailAtts)
  {
    const std::string& name = entry.first;
    if (name.size() <= match.size() || name.compare(0, match.size(), match) != 0)
    {
      continue;
    }
    const std::string rest = name.substr(match.size());
    const auto slash = rest.find('/');
    result.insert(slash == std::string::npos ? rest : rest.substr(0, slash));
  }
  return result;
}

}
}
