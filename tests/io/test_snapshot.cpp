#include <doctest.h>

#include <cstring>
#include <iomanip>
#include <memory>
#include <vector>

#include <tamra/io/SnapshotManager.h>
#include <tamra/mesh/Cell.h>
#include <tamra/mesh/Tree.h>
#include <tamra/mesh/RootCellEntry.h>


namespace core::manager::snapshot {
template<int Nx, int Ny, int Nz>
class TestCellData : public CellData {
 public:
  unsigned imin;   // Minimum i-coordinate
  unsigned imax;   // Maximum i-coordinate
  unsigned jmin;   // Minimum j-coordinate
  unsigned jmax;   // Maximum j-coordinate
  unsigned kmin;   // Minimum k-coordinate
  unsigned kmax;   // Maximum k-coordinate

  // Constructor
  TestCellData()
  : imin(0), imax(0), jmin(0), jmax(0), kmin(0), kmax(0) {}
  // Destructor
  ~TestCellData() = default;

  // Extrapolate from current cell to child cells
  void extrapolateToChild(TestCellData &child_cell_data, const unsigned sibling_number) const {
    const unsigned i = sibling_number % Nx,
                    j = (sibling_number / Nx) % Ny,
                    k = (sibling_number / (Nx * Ny));

    child_cell_data.imin = imin + (  i   * (imax-imin)) / Nx;
    child_cell_data.imax = imin + ((i+1) * (imax-imin)) / Nx;
    child_cell_data.jmin = jmin + (  j   * (jmax-jmin)) / Ny;
    child_cell_data.jmax = jmin + ((j+1) * (jmax-jmin)) / Ny;
    if constexpr (Nz > 0) {
      child_cell_data.kmin = kmin + (  k   * (kmax-kmin)) / Nz;
      child_cell_data.kmax = kmin + ((k+1) * (kmax-kmin)) / Nz;
    }
  }
  // Conversion as vector of double for data communication
  void fromVectorOfData(const std::vector<double> &buffer) override {
    std::memcpy(&imin, &buffer[0], sizeof(double));
    std::memcpy(&imax, &buffer[1], sizeof(double));
    std::memcpy(&jmin, &buffer[2], sizeof(double));
    std::memcpy(&jmax, &buffer[3], sizeof(double));
    if constexpr (Nz > 0) {
      std::memcpy(&kmin, &buffer[4], sizeof(double));
      std::memcpy(&kmax, &buffer[5], sizeof(double));
    }
  }
  std::vector<double> toVectorOfData() const override {
    std::vector<double> data(getDataSize());
    std::memcpy(&data[0], &imin, sizeof(double));
    std::memcpy(&data[1], &imax, sizeof(double));
    std::memcpy(&data[2], &jmin, sizeof(double));
    std::memcpy(&data[3], &jmax, sizeof(double));
    if constexpr (Nz > 0) {
      std::memcpy(&data[4], &kmin, sizeof(double));
      std::memcpy(&data[5], &kmax, sizeof(double));
    }
    return data;
  }
  unsigned getDataSize() const override {
    if constexpr (Nz > 0)
      return 6;
    else
      return 4;
  }
  // Dump the cell data to an output stream
  void dump(std::ostream& os, const bool binary) const override {
    if (!binary) {
      os << " " << imin << " " << imax;
      os << " " << jmin << " " << jmax;
      if constexpr (Nz > 0)
        os << " " << kmin << " " << kmax;
    } else {
      os.write(reinterpret_cast<const char*>(&imin), sizeof(unsigned));
      os.write(reinterpret_cast<const char*>(&imax), sizeof(unsigned));
      os.write(reinterpret_cast<const char*>(&jmin), sizeof(unsigned));
      os.write(reinterpret_cast<const char*>(&jmax), sizeof(unsigned));
      if constexpr (Nz > 0) {
        os.write(reinterpret_cast<const char*>(&kmin), sizeof(unsigned));
        os.write(reinterpret_cast<const char*>(&kmax), sizeof(unsigned));
      }
    }
  }
  // Restore the cell data from an input stream
  void restore(std::istream& is, const bool binary) override {
    if (!binary) {
      is >> imin >> imax;
      is >> jmin >> jmax;
      if constexpr (Nz > 0)
        is >> kmin >> kmax;
    } else {
      is.read(reinterpret_cast<char*>(&imin), sizeof(unsigned));
      is.read(reinterpret_cast<char*>(&imax), sizeof(unsigned));
      is.read(reinterpret_cast<char*>(&jmin), sizeof(unsigned));
      is.read(reinterpret_cast<char*>(&jmax), sizeof(unsigned));
      if constexpr (Nz > 0) {
        is.read(reinterpret_cast<char*>(&kmin), sizeof(unsigned));
        is.read(reinterpret_cast<char*>(&kmax), sizeof(unsigned));
      }
    }
  }
  bool isEqual(const TestCellData &cell_data) const {
    bool equal = true;
    equal &= (imin == cell_data.imin);
    equal &= (imax == cell_data.imax);
    equal &= (jmin == cell_data.jmin);
    equal &= (jmax == cell_data.jmax);
    if constexpr (Nz > 0) {
      equal &= (kmin == cell_data.kmin);
      equal &= (kmax == cell_data.kmax);
    }
    return equal;
  }
};

template<typename CellType>
void initialize_tree_cells_limits(std::shared_ptr<CellType> cell) {
  if (cell->isLeaf())
    return;

  const auto &cell_data = cell->getCellData();
  for (unsigned n{0}; n<CellType::child_count; ++n) {
    auto &child_cell_data = cell->getChildCell(n)->getCellData();
    cell_data.extrapolateToChild(child_cell_data, n);
    initialize_tree_cells_limits<CellType>(cell->getChildCell(n));
  }
}

template<typename CellType>
void check_cells_data(std::shared_ptr<CellType> cell, std::shared_ptr<CellType> restored_cell) {
  // Verify the coordinates
  CHECK(cell->getCellData().isEqual(restored_cell->getCellData()));
  CHECK(cell->isLeaf() == restored_cell->isLeaf()); // Both split or both leaves

  if (cell->isLeaf())
    return;

  const auto &cell_data = cell->getCellData();
  for (unsigned n{0}; n<CellType::child_count; ++n) {
    auto &child_cell_data = cell->getChildCell(n)->getCellData();
    cell_data.extrapolateToChild(child_cell_data, n);
    check_cells_data<CellType>(cell->getChildCell(n), restored_cell->getChildCell(n));
  }
}

void printSnapshotDebug(const std::string& snapshot) {
  const bool binary = snapshot.find("BINARY 1") != std::string::npos;

  constexpr const char* tag = "CELL_DATA";
  const auto pos = snapshot.find(tag);
  if (pos == std::string::npos) {
    std::cout << snapshot << std::endl;
    return;
  }

  const auto payload_pos = snapshot.find('\n', pos);
  if (payload_pos == std::string::npos) {
    std::cout << snapshot << std::endl;
    return;
  }

  // Print everything up to and including CELL_DATA line
  std::cout.write(snapshot.data(), payload_pos + 1);
  if (!binary) {
    std::cout << "\n[TEXT PAYLOAD]\n";
    std::cout.write(
      snapshot.data() + payload_pos + 1,
      snapshot.size() - payload_pos - 1
    );

    std::cout << std::endl;
    return;
  }

  std::cout << "\n[BINARY PAYLOAD]\n";
  const unsigned char* data = reinterpret_cast<const unsigned char*>(snapshot.data());

  for (std::size_t i = payload_pos + 1; i < snapshot.size(); ++i) {
    std::cout
      << std::hex
      << std::setw(2)
      << std::setfill('0')
      << static_cast<unsigned>(data[i])
      << ' ';

    if ((i - payload_pos - 1) % 16 == 15)
      std::cout << '\n';
  }

  std::cout << std::dec << std::endl;
}
}

// Snapshot of a binary tree with 1 root cell and 2 leaf cells
//                │   A   │
// structure  ->  └───┴───┘
TEST_CASE("[core][manager][snapshot] Snapshot of a binary tree with 1 root cell and 2 leaf cells") {
  using Cell1D = Cell<2>;
  using BinaryTree = Tree<Cell1D>;

  // Create root cell
  auto cell_a = std::make_shared<Cell1D>(nullptr);

  // Create root cell entries
  RootCellEntry<Cell1D> entry_a{cell_a};
  std::vector<RootCellEntry<Cell1D>> entries { entry_a };

  // Construction of the tree
  unsigned min_level{1}, max_level{2};
  BinaryTree tree(min_level, max_level);
  tree.createRootCells(entries);

  // Count number of leaf cells
  int leaf_cell_count = cell_a->countLeaves();
  CHECK(leaf_cell_count == 2);

  // Create a snapshot manager
  SnapshotManager<BinaryTree> snapshot_manager(0, 1);
  // Dump the tree to a string representation
  std::string snapshot_string = snapshot_manager.dumpMetaAndTreeToString(tree);
  // Restore the tree from the snapshot string
  SnapshotManager<BinaryTree> restore_manager(0, 1);
  BinaryTree restored_tree = restore_manager.readMetaAndRestoreFromString(snapshot_string);

  CHECK(tree.getRootCells().size() == restored_tree.getRootCells().size());
  CHECK(tree.countOwnedLeaves() == restored_tree.countOwnedLeaves());
}

// Restore complementary partitions from two snapshot strings into one tree.
TEST_CASE("[core][manager][snapshot] Restore and merge complementary binary partitions") {
  using Cell1D = Cell<2>;
  using BinaryTree = Tree<Cell1D>;

  auto first_root = std::make_shared<Cell1D>(nullptr);
  RootCellEntry<Cell1D> first_entry{first_root};
  BinaryTree first_tree(1, 1, 0, 2);
  first_tree.createRootCells({first_entry});
  first_root->markOwnedRecurs();
  first_root->getChildCell(1)->markRemoteRecurs();
  first_root->getChildCell(0)->getCellData().setValue(10.0);
  first_root->getChildCell(1)->getCellData().setValue(20.0);

  auto second_root = std::make_shared<Cell1D>(nullptr);
  RootCellEntry<Cell1D> second_entry{second_root};
  BinaryTree second_tree(1, 1, 1, 2);
  second_tree.createRootCells({second_entry});
  second_root->markOwnedRecurs();
  second_root->getChildCell(0)->markRemoteRecurs();
  second_root->getChildCell(0)->getCellData().setValue(10.0);
  second_root->getChildCell(1)->getCellData().setValue(20.0);

  std::cout << second_root->isOwned() << std::endl; // Should be true

  SnapshotManager<BinaryTree> first_snapshot_manager(0, 2);
  SnapshotManager<BinaryTree> second_snapshot_manager(1, 2);
  const std::string first_snapshot = first_snapshot_manager.dumpMetaAndTreeToString(first_tree);
  const std::string second_snapshot = second_snapshot_manager.dumpMetaAndTreeToString(second_tree);

  SnapshotManager<BinaryTree> restore_manager(0, 1);
  BinaryTree restored_tree = restore_manager.readMetaAndRestoreFromString(first_snapshot);

  std::istringstream second_snapshot_stream(second_snapshot);
  restore_manager.readMetaAndMerge(second_snapshot_stream, restored_tree);

  CHECK(restored_tree.countOwnedLeaves() == 2);
  CHECK(restored_tree.getRootCells()[0]->getChildCell(0)->getCellData().getValue() == 10.0);
  CHECK(restored_tree.getRootCells()[0]->getChildCell(1)->getCellData().getValue() == 20.0);
}

// Snapshot of a quadtree with 1 root cell and 10 leaf cells
//                ┌───┬───┬───────┐
//                │   │   │       │
//                ├───┼───┤       │
//                │   │   │       │
// structure  ->  ├───┴───┼───┬───┤
//                │       │   │   │
//                │       ├───┼───┤
//                │       │   │   │
//                └───────┴───┴───┘
// Number of leaf cells should be 10
TEST_CASE("[core][manager][snapshot] Snapshot of a quadtree with 1 root cell and 10 leaf cells") {
  using Cell2D = Cell<2,2>;
  using QuadTree = Tree<Cell2D>;

  // Create root cell
  auto cell_a = std::make_shared<Cell2D>(nullptr);

  // Create root cell entries
  RootCellEntry<Cell2D> entry_a{cell_a};
  std::vector<RootCellEntry<Cell2D>> entries { entry_a };

  // Construction of the tree
  unsigned min_level{1}, max_level{2};
  QuadTree tree(min_level, max_level);
  tree.createRootCells(entries);

  //Splitting some cells
  cell_a->getChildCell(1)->split(max_level);
  cell_a->getChildCell(2)->split(max_level);

  // Count number of leaf cells
  int leaf_cell_count = tree.countOwnedLeaves();
  CHECK(leaf_cell_count == 10);

  // Create a snapshot manager
  SnapshotManager<QuadTree> snapshot_manager(0, 1);
  // Dump the tree to a string representation
  std::string snapshot_string = snapshot_manager.dumpMetaAndTreeToString(tree);
  // Restore the tree from the snapshot string
  SnapshotManager<QuadTree> restore_manager(0, 1);
  QuadTree restored_tree = restore_manager.readMetaAndRestoreFromString(snapshot_string);

  CHECK(leaf_cell_count == restored_tree.countOwnedLeaves());
  auto A_restored = restored_tree.getRootCells()[0];
  CHECK( A_restored->getChildCell(0)->isLeaf());
  CHECK(!A_restored->getChildCell(1)->isLeaf());
  CHECK(!A_restored->getChildCell(2)->isLeaf());
  CHECK( A_restored->getChildCell(3)->isLeaf());
}

// Restore a snapshot from a different tree iterator type
//                ┌─┬─┬───┬───────┐
//                ├─┼─┤   │       │
//                ├─┴─┼───┤       │
//                │   │   │       │
// structure  ->  ├───┴───┼───┬───┤
//                │       │   │   │
//                │       ├───┼─┬─┤
//                │       │   ├─┼─┤
//                └───────┴───┴─┴─┘
// Number of leaf cells should be 16
TEST_CASE("[core][manager][snapshot] Restore a snapshot from a different tree iterator type") {
  using Cell2D = Cell<2,2>;
  using ExportQuadTree = Tree<Cell2D, MortonIterator<Cell2D>>;
  using ImportQuadTree = Tree<Cell2D, HilbertIterator<Cell2D>>;

  // Create root cell
  auto cell_a = std::make_shared<Cell2D>(nullptr);

  // Create root cell entries
  RootCellEntry<Cell2D> entry_a{cell_a};
  std::vector<RootCellEntry<Cell2D>> entries { entry_a };

  // Construction of the tree
  unsigned min_level{1}, max_level{3};
  ExportQuadTree tree(min_level, max_level);
  tree.createRootCells(entries);

  //Splitting some cells
  cell_a->getChildCell(1)->split(max_level);
  cell_a->getChildCell(1)->getChildCell(1)->split(max_level);
  cell_a->getChildCell(2)->split(max_level);
  cell_a->getChildCell(2)->getChildCell(2)->split(max_level);

  // Count number of leaf cells
  int leaf_cell_count = tree.countOwnedLeaves();
  CHECK(leaf_cell_count == 16);

  // Create a snapshot manager
  SnapshotManager<ExportQuadTree> snapshot_manager(0, 1, true);
  // Dump the tree to a string representation
  std::string snapshot_string = snapshot_manager.dumpMetaAndTreeToString(tree);
  // Restore the tree from the snapshot string
  SnapshotManager<ImportQuadTree> restore_manager(0, 1, true);
  ImportQuadTree restored_tree = restore_manager.readMetaAndRestoreFromString(snapshot_string);

  CHECK(leaf_cell_count == restored_tree.countOwnedLeaves());
  auto A_restored = restored_tree.getRootCells()[0];
  CHECK( A_restored->getChildCell(0)->isLeaf());
  CHECK(!A_restored->getChildCell(1)->isLeaf());
  CHECK(!A_restored->getChildCell(2)->isLeaf());
  CHECK( A_restored->getChildCell(3)->isLeaf());
  CHECK(!A_restored->getChildCell(1)->getChildCell(1)->isLeaf());
  CHECK( A_restored->getChildCell(1)->getChildCell(0)->isLeaf());
  CHECK(!A_restored->getChildCell(2)->getChildCell(2)->isLeaf());
  CHECK( A_restored->getChildCell(2)->getChildCell(0)->isLeaf());
}

// Snapshot of a quadtree with 4 root cells (binary mode)
//                ┌───┬───┬───┬───┐
//                │   │   │   │   │
//                ├── C ──┼── D ──┤
//                │   │   │   │   │
// structure  ->  ├───┼───┼───┼───┤
//                │   │   │   │   │
//                ├── A ──┼── B ──┤
//                │   │   │   │   │
//                └───┴───┴───┴───┘
TEST_CASE("[core][manager][snapshot] Snapshot of a quadtree with 4 root cells (binary mode)") {
  using Cell2D = Cell<2,2>;
  using QuadTree = Tree<Cell2D>;

  // Create 4 root cells
  auto cell_a = std::make_shared<Cell2D>(nullptr);
  auto cell_b = std::make_shared<Cell2D>(nullptr);
  auto cell_c = std::make_shared<Cell2D>(nullptr);
  auto cell_d = std::make_shared<Cell2D>(nullptr);

  // Create root cell entries
  RootCellEntry<Cell2D> entry_a{cell_a}, entry_b{cell_b}, entry_c{cell_c}, entry_d{cell_d};
  entry_a.setNeighbor(1, cell_b);   // A +x -> B
  entry_a.setNeighbor(3, cell_c);   // A +y -> C
  entry_b.setNeighbor(0, cell_a);   // B -x -> A
  entry_b.setNeighbor(3, cell_d);   // B +y -> D
  entry_c.setNeighbor(1, cell_d);   // C +x -> D
  entry_c.setNeighbor(2, cell_a);   // C -y -> A
  entry_d.setNeighbor(0, cell_c);   // D -x -> C
  entry_d.setNeighbor(2, cell_b);   // D -y -> B
  std::vector<RootCellEntry<Cell2D>> entries { entry_a, entry_b, entry_c, entry_d };

  QuadTree tree;
  tree.createRootCells(entries);

  // Create a snapshot manager
  SnapshotManager<QuadTree> snapshot_manager(0, 1, true);
  // Dump the tree to a string representation
  std::string snapshot_string = snapshot_manager.dumpMetaAndTreeToString(tree);
  // Restore the tree from the snapshot string
  SnapshotManager<QuadTree> restore_manager(0, 1, true);
  QuadTree restored_tree = restore_manager.readMetaAndRestoreFromString(snapshot_string);

  CHECK(16 == restored_tree.countOwnedLeaves());
  auto A_restored = restored_tree.getRootCells()[0],
       B_restored = restored_tree.getRootCells()[1],
       C_restored = restored_tree.getRootCells()[2],
       D_restored = restored_tree.getRootCells()[3];
  CHECK(A_restored->getNeighborCell(1) == B_restored);
  CHECK(A_restored->getNeighborCell(3) == C_restored);
  CHECK(B_restored->getNeighborCell(0) == A_restored);
  CHECK(B_restored->getNeighborCell(3) == D_restored);
  CHECK(C_restored->getNeighborCell(1) == D_restored);
  CHECK(C_restored->getNeighborCell(2) == A_restored);
  CHECK(D_restored->getNeighborCell(0) == C_restored);
  CHECK(D_restored->getNeighborCell(2) == B_restored);
}

// Snapshot of a quadtree with cell data (restore from string)
//                 root A   root B
//                ┌───┬─┬─┐┌─┬─┬───┐
//                │   ├─┼─┤├─┼─┤   │
// structure  ->  ├─┬─┼─┼─┤├─┴─┼─┬─┤
//                ├─┼─┼─┼─┤│   ├─┼─┤
//                └─┴─┴─┴─┘└───┴─┴─┘
// The cell data is composed of the positions i, j, k
TEST_CASE("[core][manager][snapshot] Snapshot of a quadtree with cell data (restore from string)") {
  static constexpr int Nx = 2, Ny = 2, Nz = 0;
  using Cell2D = Cell<Nx,Ny,Nz, core::manager::snapshot::TestCellData<Nx, Ny, Nz>>;
  using QuadTree = Tree<Cell2D>;
  // Create 4 root cells
  auto cell_a = std::make_shared<Cell2D>(nullptr);
  auto cell_b = std::make_shared<Cell2D>(nullptr);

  // Create root cell entries
  RootCellEntry<Cell2D> entry_a{cell_a}, entry_b{cell_b};
  entry_a.setNeighbor(1, cell_b);          // A +x -> B
  entry_b.setNeighbor(0, cell_a);          // B -x -> A
  std::vector<RootCellEntry<Cell2D>> entries { entry_a, entry_b };

  // Create the tree
  unsigned max_level{2};
  QuadTree tree(1, max_level);
  tree.createRootCells(entries);

  // Mesh until min level
  tree.meshAtMinLevel();

  //Splitting some cells
  cell_a->getChildCell(0)->split(max_level);
  cell_a->getChildCell(1)->split(max_level);
  cell_a->getChildCell(3)->split(max_level);
  cell_b->getChildCell(1)->split(max_level);
  cell_b->getChildCell(2)->split(max_level);

  // Set root cells data
  cell_a->getCellData().imin = 0    ; cell_a->getCellData().imax = Nx*Nx;
  cell_a->getCellData().jmin = 0    ; cell_a->getCellData().jmax = Ny*Ny;
  cell_b->getCellData().imin = Nx*Nx; cell_b->getCellData().imax = 2*Nx*Nx;
  cell_b->getCellData().jmin = 0    ; cell_b->getCellData().jmax = Ny*Ny;
  core::manager::snapshot::initialize_tree_cells_limits(cell_a);
  core::manager::snapshot::initialize_tree_cells_limits(cell_b);

  std::string snapshot_string;
  if (false) {
    // This code generates the snapshot string below.
    // It is not executed in the test because we restore from the string directly.
    // We keep it here for reference and for future modifications of the test.

    // Create a snapshot manager
    SnapshotManager<QuadTree> snapshot_manager(0, 1);
    // Dump the tree to a string representation
    snapshot_string = snapshot_manager.dumpMetaAndTreeToString(tree);
    // Print the snapshot string for debugging
    std::cout << "Snapshot string:\n";
    core::manager::snapshot::printSnapshotDebug(snapshot_string);
  } else {
    // String representation of the snapshot of the tree with cell data
    snapshot_string =
      "TAMRA_SNAPSHOT_METADATA\n"
      "VERSION 1 0\n"
      "BINARY 0\n"
      "MPI_SIZE 1\n"
      "LEVELS 1 2\n"
      "ITERATOR M123\n"
      "TAMRA_SNAPSHOT_DATA\n"
      "ROOT_CELLS 2\n"
      "ROOT_CELL 0 NEIGHBORS -1 1 -1 -1\n"
      "ROOT_CELL 1 NEIGHBORS 0 -1 -1 -1\n"
      "FIRST_LEAF_CELL 3 0 0 0\n"
      "PARTITION 0 22\n"
      "LEAF_LEVELS 23 2 2 2 2 2 2 2 2 1 2 2 2 2 1 2 2 2 2 2 2 2 2 1\n"
      "CELL_DATA 30\n"
      " 0 4 0 4 0 2 0 2 0 1 0 1 1 2 0 1 0 1 1 2 1 2 1 2 2 4 0 2 2 3 0 1 3 4 0 1 2 3 1 2\n"
      " 3 4 1 2 0 2 2 4 2 4 2 4 2 3 2 3 3 4 2 3 2 3 3 4 3 4 3 4 4 8 0 4 4 6 0 2 6 8 0 2\n"
      " 6 7 0 1 7 8 0 1 6 7 1 2 7 8 1 2 4 6 2 4 4 5 2 3 5 6 2 3 4 5 3 4 5 6 3 4 6 8 2 4";
  }

  // Restore the tree from the snapshot string
  SnapshotManager<QuadTree> restore_manager(0, 1);
  QuadTree restored_tree = restore_manager.readMetaAndRestoreFromString(snapshot_string);

  CHECK(23 == restored_tree.countOwnedLeaves());
  auto A_restored = restored_tree.getRootCells()[0],
       B_restored = restored_tree.getRootCells()[1];

  core::manager::snapshot::check_cells_data(cell_a, A_restored);
  core::manager::snapshot::check_cells_data(cell_b, B_restored);
}

TEST_CASE("[core][manager][snapshot] Stream callbacks and merge with rank-local cell slots") {
  struct Data {
    std::size_t slot = 0;
    double getLoad(bool is_leaf, const std::shared_ptr<void>) const { return is_leaf ? 1. : 0.; }
  };
  using CellType = Cell<2, 0, 0, Data>;
  using TreeType = Tree<CellType>;
  using Manager = SnapshotManager<TreeType>;

  for (bool binary : {false, true}) {
    std::vector<double> values{0., 10., 20., 21., 22.};
    Manager::CellSnapshot snapshot;
    snapshot.dump = [&](const Data &data, std::ostream &os, bool file_binary) {
      CHECK(file_binary == binary);
      CellData scalar;
      scalar.setValue(values.at(data.slot));
      scalar.dump(os, file_binary);
    };
    snapshot.restore = [&](Data &data, std::istream &is, bool file_binary) {
      CHECK(file_binary == binary);
      CellData scalar;
      scalar.restore(is, file_binary);
      data.slot = values.size();
      values.push_back(scalar.getValue());
    };

    TreeType first(1, 2, 0, 2), second(1, 2, 1, 2);
    auto a = std::make_shared<CellType>(nullptr), b = std::make_shared<CellType>(nullptr);
    first.createRootCells({RootCellEntry<CellType>{a}});
    second.createRootCells({RootCellEntry<CellType>{b}});
    a->getChildCell(1)->markRemote();
    a->getChildCell(0)->getCellData().slot = 1;
    b->getChildCell(0)->markRemote();
    auto right = b->getChildCell(1);
    right->getCellData().slot = 2;
    right->split(2);
    right->getChildCell(0)->getCellData().slot = 3;
    right->getChildCell(1)->getCellData().slot = 4;

    Manager writer_a(0, 2, binary, snapshot), writer_b(1, 2, binary, snapshot);
    const auto first_snapshot = writer_a.dumpMetaAndTreeToString(first);
    const auto second_snapshot = writer_b.dumpMetaAndTreeToString(second);
    std::stringstream empty;
    writer_b.dumpMetaAndEmptyPartitionTree(second, empty);

    // The default stream methods and the custom callbacks produce the same bytes.
    SnapshotManager<Tree<Cell<2>>> legacy(1, 2, binary);
    auto legacy_tree = legacy.readMetaAndRestoreFromString(second_snapshot);
    CHECK(legacy.dumpMetaAndTreeToString(legacy_tree) == second_snapshot);
    std::stringstream legacy_empty;
    legacy.dumpMetaAndEmptyPartitionTree(legacy_tree, legacy_empty);
    CHECK(legacy_empty.str() == empty.str());

    values.assign(8, -1.);
    Manager reader(0, 1, !binary, snapshot);
    auto empty_tree = reader.readMetaAndRestore(empty);
    CHECK(empty_tree.isEmpty());
    CHECK(empty_tree.countCells() == 3);
    CHECK(values.at(empty_tree.getRootCells()[0]->getChildCell(1)->getCellData().slot) == 20.);

    auto merged = reader.readMetaAndRestoreFromString(first_snapshot);
    std::istringstream input(second_snapshot);
    unsigned splits = 0;
    reader.readMetaAndMerge(input, merged,
      [&](const auto &cell) {
        ++splits;
        CHECK(values.at(cell->getCellData().slot) == 20.);
      },
      [](const auto &cell, const auto &other) {
        if (!cell->isOwned() && other->isOwned())
          cell->getCellData().slot = other->getCellData().slot;
      }
    );
    CHECK(splits == 1);
    std::vector<double> restored;
    merged.applyToOwnedLeaves([&](const auto &cell, unsigned) {
      restored.push_back(values.at(cell->getCellData().slot));
    });
    CHECK(restored == std::vector<double>{10., 21., 22.});
  }
}
