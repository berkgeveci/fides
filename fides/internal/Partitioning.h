//============================================================================
//  Copyright (c) Kitware, Inc.
//  All rights reserved.
//  See LICENSE.txt for details.
//  This software is distributed WITHOUT ANY WARRANTY; without even
//  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
//  PURPOSE.  See the above copyright notice for more information.
//
//============================================================================

#ifndef fides_datamodel_Partitioning_H_
#define fides_datamodel_Partitioning_H_

#include <fides/internal/DataModel.h>

#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace fides
{
namespace datamodel
{

struct Value;

/// A run of consecutive units (ADIOS blocks of the partitioned arrays).
struct UnitRange
{
  int64_t Start = 0;
  int64_t Count = 0;
};

/// \brief The \c partitioning of a data model: partitions made of groups
/// of units instead of one partition per ADIOS block.
///
/// A unit is one ADIOS block of every partitioned array (a plane, for a
/// code that writes one block per plane). With \c count units and a
/// \c group_size, there are count / group_size groups (at least one); the
/// first count % groups of them hold one more unit. With more than one
/// group, every group also holds the first \c overlap units of the next
/// one, and with \c wrap the last group's overlap continues at unit 0.
/// A single group holds every unit and no overlap.
///
/// \code
///   "partitioning": {
///     "type": "unit_groups",
///     "count": { "source": "scalar", "data_source": "3d", "variable": "nphi" },
///     "group_size": 2,
///     "overlap": 1,
///     "wrap": true
///   }
/// \endcode
///
/// \c count is an integer, a Value, or the number of ADIOS blocks of a
/// variable ({"source": "number_of_blocks", "data_source": ..., "variable":
/// ..., "static": ...}). \c group_size "all" puts every unit in one group.
/// The reader records each partition's
/// units in the IR (\c units), and partitioned arrays record the units they
/// hold (\c values_units), so consumers need no knowledge of this object.
class UnitPartitioning
{
public:
  UnitPartitioning();
  ~UnitPartitioning();

  void ProcessJSON(const rapidjson::Value& json, DataSourcesType& sources);

  /// The number of units (reads \c count when it is a Value, in the step
  /// and group that \c selections select, without their block selection;
  /// within a read, see \c BeginRead, only the first time). A count that
  /// the data does not hold is an error, or 0 with \c zeroIfMissing.
  int64_t NumberOfUnits(const std::unordered_map<std::string, std::string>& paths,
                        DataSourcesType& sources,
                        const fides::metadata::MetaData& selections,
                        bool zeroIfMissing = false);

  /// Between \c BeginRead and \c EndRead (one read of the data model, in
  /// which every component asks for the number of units), the count read
  /// from the data is read once and kept, for the selections it was read
  /// with. Outside, it is read every time.
  void BeginRead();
  void EndRead();

  /// Every group, for \c numberOfUnits units. With wrap, an overlap that
  /// would make a group hold a unit twice is refused.
  std::vector<UnitRange> Groups(int64_t numberOfUnits) const;

  /// The groups \c BLOCK_SELECTION selects (all of them without it), with
  /// their group ids. A selected id that is not a group's is refused.
  std::vector<std::pair<size_t, UnitRange>> Selected(
    const std::unordered_map<std::string, std::string>& paths,
    DataSourcesType& sources,
    const fides::metadata::MetaData& selections);

  /// The units an array reads for \c group: the group's units and
  /// \c extraUnits more, wrapped around or cut at the end.
  std::vector<size_t> UnitsToRead(const UnitRange& group,
                                  int64_t extraUnits,
                                  int64_t numberOfUnits) const;

  /// One more than the highest unit UnitsToRead lists for \c group: the
  /// units an array must have for the group to be read, known without
  /// listing them.
  int64_t UnitsNeeded(const UnitRange& group, int64_t extraUnits, int64_t numberOfUnits) const;

  /// Refuses \c extraUnits for \c numberOfUnits units when, with wrap, a
  /// group would read past its first unit again; \c what names the array.
  void CheckExtraUnits(int64_t extraUnits, int64_t numberOfUnits, const std::string& what) const;

  /// The number of partitions (groups), for the step and group
  /// \c selections select: 0 when the data does not hold the count there
  /// (the variables of a file may all be in groups), as the number of
  /// blocks of a variable that is not found.
  size_t NumberOfPartitions(const std::unordered_map<std::string, std::string>& paths,
                            DataSourcesType& sources,
                            const fides::metadata::MetaData& selections);

  /// Write \c units ({start, count, total, partitions, overlap, wrap}) for
  /// \c group.
  void RecordUnits(conduit::Node& node,
                   const UnitRange& group,
                   int64_t numberOfUnits,
                   size_t numberOfPartitions) const;

private:
  /// The number of blocks of the count's variable, in the step and group
  /// of \c countSelections.
  int64_t NumberOfBlocks(const std::unordered_map<std::string, std::string>& paths,
                         DataSourcesType& sources,
                         const fides::metadata::MetaData& countSelections);

  std::unique_ptr<Value> Count;
  /// A count from the number of blocks of a variable
  /// ({"source": "number_of_blocks", "data_source", "variable", "static"}).
  bool CountFromBlocks = false;
  std::string BlocksDataSource;
  std::string BlocksVariable;
  bool BlocksStatic = false;
  /// For a static variable: its number of blocks, per group, once counted.
  std::map<std::string, int64_t> StaticNumberOfBlocks;
  /// group_size "all": every unit in a single group.
  bool AllInOneGroup = false;
  int64_t ConstantCount = -1;
  int64_t GroupSize = 1;
  int64_t Overlap = 0;
  bool Wrap = false;
  bool Reading = false;
  std::optional<int64_t> CountOfRead;
  std::optional<DataModelBase::ReadCacheKey> CountOfReadKey;
};

}
}

#endif
