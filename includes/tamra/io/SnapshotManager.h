/*
 *
 *  Copyright (c) 2025 Sofiane BOUSABAA
 *  Licensed under the MIT License (see LICENSE file in project root)
 *
 *  Description: Class that handles tree snapshot and restore.
 */

#pragma once

#include <array>
#include <fstream>
#include <functional>
#include <iostream>
#include <istream>
#include <memory>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <tamra/mesh/traversal/tree_iterator_types.h>
#include <tamra/io/inout_utils.h>
#include <tamra/mesh/RootCellEntry.h>


// Enumeration for snapshot portability strategies.
// Possible values are:
// - `SFC_COMPRESSED`:    Assumes restart uses the same SFC (efficient in storage, I/O, and repartitioning)
// - `PORTABLE_EXPLICIT`: More compatible (larger files and potentially more expensive redistribution, because cells from one old partition may be scattered across many new partitions)
enum class SnapshotPortability {
    SFC_COMPRESSED,
    PORTABLE_EXPLICIT
};

class SnapshotMetadata {
 public:
  unsigned version;
  unsigned subversion;
  bool binary;
  unsigned size;
  unsigned min_level;
  unsigned max_level;
  std::string iterator_str_tag;

  SnapshotMetadata() {}
};

template<typename TreeType>
class SnapshotManager {
  using CellType = typename TreeType::CellType;
  using CellDataType = typename CellType::CellDataType;
  static constexpr unsigned VERSION_NUMBER = 1;
  static constexpr unsigned SUBVERSION_NUMBER = 0;

 public:
  struct CellSnapshot {
    std::function<void(const CellDataType&, std::ostream&, bool)> dump;
    std::function<void(CellDataType&, std::istream&, bool)> restore;
  };

  //-----------------------------------------------------------//
  //  VARIABLES                                                //
  //-----------------------------------------------------------//
 private:
  // Process rank
  const unsigned rank;
  // Number of process
  const unsigned size;
  // Binary file format
  const bool binary;
  // Cell stream callbacks
  CellSnapshot cell_snapshot;
  // Metadata
  SnapshotMetadata metadata;

  //-----------------------------------------------------------//
  //  CONSTRUCTORS, DESTRUCTOR AND INITIALIZATION              //
  //-----------------------------------------------------------//
 public :
  // Constructor
  SnapshotManager(const unsigned rank, const unsigned size, const bool binary = false);
  SnapshotManager(const unsigned rank, const unsigned size, const bool binary, CellSnapshot cell_snapshot);
  // Destructor
  ~SnapshotManager() = default;

  //-----------------------------------------------------------//
  //  METHODS                                                  //
  //-----------------------------------------------------------//
 public:
  // Dump the snapshot metadata to an output stream
  void dumpMetaAndTree(const TreeType& tree, std::ostream& os);
  // Dump the snapshot metadata and a canonical empty-partition tree to an output stream
  void dumpMetaAndEmptyPartitionTree(const TreeType& tree, std::ostream& os);
  // Read the snapshot metadata and restore the tree from an input stream
  TreeType readMetaAndRestore(std::istream& is);
  // Read the snapshot metadata and merge the tree from an input stream
  void readMetaAndMerge(std::istream& is, TreeType& tree);
  void readMetaAndMerge(std::istream& is, TreeType& tree, typename TreeType::ExtrapolationFunctionType extrapolation_function, typename TreeType::MergeFunctionType merge_function);
  // Dump the tree metadata and data to a string representation
  std::string dumpMetaAndTreeToString(const TreeType& tree);
  // Dump the tree metadata and data to a file
  void dumpMetaAndTreeToFile(const TreeType& tree, const std::string& filename);
  // Read the tree metadata and restore the tree data from a string representation
  TreeType readMetaAndRestoreFromString(const std::string& snapshot_string);
  // Read the tree metadata and restore the tree data from a file
  TreeType readMetaAndRestoreFromFile(const std::string& filename);
  // Dump the tree metadata to a string representation
  std::string dumpMetaToString(const TreeType& tree);
  // Read the tree metadata from a string representation
  void readMetaFromString(const std::string& snapshot_string);
  // Dump the tree data to a string representation
  std::string dumpToString(const TreeType& tree);
  // Restore the tree data from a string representation
  TreeType restoreFromString(const std::string& snapshot_string);
 private:
  // Dump the snapshot metadata to an output stream
  void dumpMeta(const TreeType& tree, std::ostream& os);
  // Read the snapshot metadata from an input stream
  void readMeta(std::istream& is);
  // Dump the tree data to an output stream
  void dump(const TreeType& tree, std::ostream& os);
  // Restore the tree data from an input stream
  TreeType restore(std::istream& is);
  // Dump the tree root cells and their neighbors to an output stream
  void dumpRootCells(const TreeType& tree, std::ostream& os);
  // Restore the tree root cells and their neighbors from an input stream
  void restoreRootCells(TreeType& tree, std::istream& is);
  // Dump the tree leaf cells structure to an output stream
  void dumpLeafCells(const TreeType& tree, std::ostream& os);
  // Restore the tree leaf cells structure from an input stream using a specific iterator type
  void restoreLeafCells(TreeType& tree, std::istream& is, const std::string& iterator_type);
  // Restore the tree leaf cells structure from an input stream using a specific templated iterator type
  template<typename IteratorType>
  void restoreLeafCellsWithIterator(TreeType& tree, std::istream& is);
  // Dump the tree cells data to an output stream
  void dumpCellData(const TreeType& tree, std::ostream& os, const bool empty_partition = false);
  // Restore the tree cells data from an input stream
  void restoreCellData(TreeType& tree, std::istream& is);
  // Set a parent to belong to this rank if any child does, otherwise mark it as non-owned
  bool backPropagateOwnershipFlags(const std::shared_ptr<CellType> &cell) const;
  // Dump a canonical empty-partition tree payload to an output stream
  void dumpEmptyPartitionTree(const TreeType& tree, std::ostream& os);
  // Dump the canonical empty-partition leaf topology to an output stream
  void dumpEmptyPartitionLeafCells(const TreeType& tree, std::ostream& os);
};

#include "SnapshotManager.tpp"
