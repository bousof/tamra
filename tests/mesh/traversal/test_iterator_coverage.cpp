#include <doctest.h>

#include <algorithm>
#include <array>
#include <cstdlib>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <tamra/mesh/Cell.h>
#include <tamra/mesh/RootCellEntry.h>
#include <tamra/mesh/Tree.h>
#include <tamra/mesh/traversal/HilbertIterator.h>
#include <tamra/mesh/traversal/MortonIterator.h>

namespace {

template<typename CellType, typename IteratorType>
void check_traversal(const std::shared_ptr<CellType> &root, IteratorType &iterator) {
  const unsigned expected_count = 2 * CellType::child_count - 1;
  std::vector<std::shared_ptr<CellType>> forward, reverse, expected_owned, owned;
  iterator.toBegin();
  do {
    const auto cell = iterator.getCell();
    CHECK(cell->isLeaf());
    forward.push_back(cell);
  } while (forward.size() <= expected_count && iterator.next());
  CHECK(forward.size() == expected_count);
  const std::set<std::shared_ptr<CellType>> unique_cells(forward.begin(), forward.end());
  CHECK(unique_cells.size() == expected_count);

  iterator.toLast();
  do {
    reverse.push_back(iterator.getCell());
  } while (reverse.size() <= expected_count && iterator.prev());
  std::reverse(reverse.begin(), reverse.end());
  CHECK(reverse == forward);

  for (const auto &cell : forward) {
    const auto id = iterator.getCellId(cell);
    iterator.toCellId(id);
    CHECK(iterator.getCell() == cell);
    CHECK(iterator.getCellId() == id);
  }

  // Ownership partitions are contiguous in this iterator's curve order.
  REQUIRE(forward.size() == expected_count);
  forward.front()->markRemote();
  forward.back()->markRemote();
  expected_owned.assign(forward.begin() + 1, forward.end() - 1);
  if (iterator.toOwnedBegin()) {
    do {
      owned.push_back(iterator.getCell());
    } while (owned.size() <= expected_count && iterator.ownedNext());
  }
  CHECK(owned == expected_owned);
  owned.clear();
  if (iterator.toOwnedEnd()) {
    do {
      owned.push_back(iterator.getCell());
    } while (owned.size() <= expected_count && iterator.ownedPrev());
  }
  std::reverse(owned.begin(), owned.end());
  CHECK(owned == expected_owned);

  root->markRemoteRecurs();
  CHECK_FALSE(iterator.toOwnedBegin());
  CHECK_FALSE(iterator.toOwnedEnd());
  root->markOwnedRecurs();
}

template<typename CellType>
void check_sparse_traversal(unsigned max_level, unsigned root_count, const std::vector<unsigned> &siblings) {
  using IteratorType = MortonIterator<CellType, 213>;
  std::vector<RootCellEntry<CellType>> entries;
  for (unsigned i{0}; i < root_count; ++i)
    entries.emplace_back(std::make_shared<CellType>());
  Tree<CellType, IteratorType> tree(1, max_level);
  tree.createRootCells(entries);

  // Only the roots are split, regardless of the configured maximum level.
  std::vector<std::shared_ptr<CellType>> expected, visited;
  for (const auto &root : tree.getRootCells()) {
    REQUIRE(root->countLeaves() == siblings.size());
    for (unsigned sibling : siblings)
      expected.push_back(root->getChildCell(sibling));
  }
  tree.applyToOwnedLeaves([&](const auto &cell, unsigned) {
    REQUIRE(visited.size() < expected.size());
    CHECK(cell->isLeaf());
    visited.push_back(cell);
  });
  CHECK(visited == expected);

  IteratorType iterator(tree.getRootCells(), max_level);
  iterator.toLast();
  visited.clear();
  do {
    REQUIRE(visited.size() < expected.size());
    visited.push_back(iterator.getCell());
  } while (iterator.prev());
  std::reverse(visited.begin(), visited.end());
  CHECK(visited == expected);
  for (const auto &root : tree.getRootCells())
    root->clear();
}

template<typename CellType, typename IteratorType>
void check_root_traversal() {
  Tree<CellType, IteratorType> tree(1, 2);
  const auto &roots = tree.getRootCells();
  const auto make_iterator = [&](unsigned root_count) {
    std::vector<RootCellEntry<CellType>> entries;
    for (unsigned i{0}; i < root_count; ++i)
      entries.emplace_back(std::make_shared<CellType>());
    tree.createRootCells(entries);
    return IteratorType(roots, 2);
  };

  const auto check_root = [&](const IteratorType &iterator, unsigned i) {
    REQUIRE(iterator.getCell() == roots[i]);
    CHECK(iterator.getIndexPath() == std::vector<unsigned>{i});
    CHECK(iterator.getOrderPath() == std::vector<unsigned>{i});
    CHECK(iterator.getCellId() == iterator.getCellId(roots[i]));
    CHECK(iterator.idToOrderPath(iterator.getCellId()) == std::vector<unsigned>{i});
    constexpr int width = CellType::child_count * CellType::child_count;
    const int first = i * width;
    CHECK(iterator.getPartition() == std::make_pair(first, first + width - 1));
  };

  SUBCASE("Forward") {
    auto iterator = make_iterator(2);
    iterator.toBegin(0);
    check_root(iterator, 0);
    REQUIRE(iterator.next(0));
    check_root(iterator, 1);
    CHECK_FALSE(iterator.next(0));
    check_root(iterator, 0);

    // A normal leaf step can also start at a root.
    REQUIRE(iterator.next());
    CHECK(iterator.getCell()->isLeaf());
    CHECK(iterator.getOrderPath() == std::vector<unsigned>{1, 0});
  }
  SUBCASE("Reverse") {
    auto iterator = make_iterator(2);
    iterator.toLast(0);
    check_root(iterator, 1);
    REQUIRE(iterator.prev(0));
    check_root(iterator, 0);
    CHECK_FALSE(iterator.prev(0));
    check_root(iterator, 1);

    REQUIRE(iterator.prev());
    CHECK(iterator.getCell()->isLeaf());
    CHECK(iterator.getOrderPath() == std::vector<unsigned>{0, CellType::child_count - 1});
  }
  SUBCASE("One root") {
    auto iterator = make_iterator(1);
    roots.front()->getChildCell(0)->split(2);
    iterator.toBegin(0);
    check_root(iterator, 0);
    CHECK_FALSE(iterator.next(0));
    check_root(iterator, 0);
    iterator.toLast(0);
    check_root(iterator, 0);
    CHECK_FALSE(iterator.prev(0));
    check_root(iterator, 0);

    // Resume normal leaf traversal on the same adaptive tree.
    check_traversal(roots.front(), iterator);
  }
  SUBCASE("Owned subset") {
    auto iterator = make_iterator(4);
    roots.front()->markRemoteRecurs();
    roots.back()->markRemoteRecurs();

    REQUIRE(iterator.toOwnedBegin(0));
    check_root(iterator, 1);
    REQUIRE(iterator.ownedNext(0));
    check_root(iterator, 2);
    CHECK_FALSE(iterator.ownedNext(0));

    REQUIRE(iterator.toOwnedEnd(0));
    check_root(iterator, 2);
    REQUIRE(iterator.ownedPrev(0));
    check_root(iterator, 1);
    CHECK_FALSE(iterator.ownedPrev(0));
  }

  for (const auto &root : roots)
    root->clear();
}

} // namespace

using TraversalCell1D = Cell<2>;
using TraversalCell2D = Cell<2, 2>;
using TraversalCell3D = Cell<2, 2, 2>;

TEST_CASE_TEMPLATE("[core][traversal] Morton root traversal", CellType,
                   TraversalCell1D, TraversalCell2D, TraversalCell3D) {
  check_root_traversal<CellType, MortonIterator<CellType, 213>>();
}

TEST_CASE_TEMPLATE("[core][traversal] Hilbert root traversal", CellType,
                   TraversalCell1D, TraversalCell2D, TraversalCell3D) {
  check_root_traversal<CellType, HilbertIterator<CellType>>();
}

TEST_CASE("[core][traversal] Sparse trees with a high maximum level") {
  const std::vector<unsigned> octree_order{0, 2, 1, 3, 4, 6, 5, 7};
  SUBCASE("One octree at level 10") {
    check_sparse_traversal<TraversalCell3D>(10, 1, octree_order);
  }
  SUBCASE("One octree at level 11") {
    check_sparse_traversal<TraversalCell3D>(11, 1, octree_order);
  }
  SUBCASE("Two octrees at level 10") {
    check_sparse_traversal<TraversalCell3D>(10, 2, octree_order);
  }
  SUBCASE("Quadtree at level 16") {
    check_sparse_traversal<TraversalCell2D>(16, 1, {0, 2, 1, 3});
  }
  SUBCASE("Binary tree at level 32") {
    check_sparse_traversal<TraversalCell1D>(32, 1, {0, 1});
  }
}

TEST_CASE("[core][traversal] Traversal and cell IDs beyond the width of size_t") {
  constexpr unsigned max_level = std::numeric_limits<size_t>::digits + 1;
  auto root = std::make_shared<TraversalCell3D>();
  Tree<TraversalCell3D> tree(1, max_level);
  tree.createRootCells({RootCellEntry<TraversalCell3D>{root}});
  root->getChildCell(0)->split(max_level);

  MortonIterator<TraversalCell3D, 213> morton(tree.getRootCells(), max_level);
  HilbertIterator<TraversalCell3D> hilbert(tree.getRootCells(), max_level);
  morton.toBegin();
  CHECK_THROWS_AS(morton.getPartition(), std::overflow_error);
  check_traversal(root, morton);
  check_traversal(root, hilbert);

  // The first leaves still fit when only the first branch reaches max_level.
  morton.toIndexPath(std::vector<unsigned>(max_level + 1, 0), true);
  CHECK(morton.getPartition() == std::make_pair(0, 0));
  REQUIRE(morton.next());
  CHECK(morton.getPartition() == std::make_pair(1, 1));
  root->clear();
}

TEST_CASE("[core][traversal] Inclusive partitions follow curve order") {
  auto root = std::make_shared<TraversalCell2D>();
  Tree<TraversalCell2D> tree(1, 2);
  tree.createRootCells({RootCellEntry<TraversalCell2D>{root}});
  root->getChildCell(2)->split(2);

  MortonIterator<TraversalCell2D, 213> iterator(tree.getRootCells(), 2);
  iterator.toBegin(0);
  CHECK(iterator.getPartition() == std::make_pair(0, 15));
  // Sibling 2 is second on this curve, and sibling 1 is third.
  iterator.toIndexPath({0, 2}, false);
  CHECK(iterator.getPartition() == std::make_pair(4, 7));
  iterator.toIndexPath({0, 2, 1}, false);
  CHECK(iterator.getPartition() == std::make_pair(6, 6));
  iterator.toLast();
  CHECK(iterator.getPartition() == std::make_pair(12, 15));
  root->clear();
}

TEST_CASE("[core][traversal] Octree partitions at the 32-bit int limit" *
          doctest::skip(std::numeric_limits<int>::digits != 31)) {
  using IteratorType = MortonIterator<TraversalCell3D, 213>;
  auto root_a = std::make_shared<TraversalCell3D>();
  auto root_b = std::make_shared<TraversalCell3D>();
  Tree<TraversalCell3D, IteratorType> tree(1, 10);
  tree.createRootCells({RootCellEntry<TraversalCell3D>{root_a}, RootCellEntry<TraversalCell3D>{root_b}});

  // At level 10 the second root ends exactly at INT_MAX.
  const auto first = std::make_pair(0, 1073741823);
  const auto second = std::make_pair(1073741824, 2147483647);
  IteratorType iterator(tree.getRootCells(), 10);
  iterator.toLast(0);
  CHECK(iterator.getPartition() == second);

  // At level 11 only the first two children of the first root fit.
  IteratorType deeper(tree.getRootCells(), 11);
  deeper.toBegin(0);
  CHECK_THROWS_AS(deeper.getPartition(), std::overflow_error);
  deeper.toBegin();
  CHECK(deeper.getPartition() == first);
  REQUIRE(deeper.next());
  CHECK(deeper.getPartition() == second);
  REQUIRE(deeper.next());
  CHECK_THROWS_AS(deeper.getPartition(), std::overflow_error);
  CHECK(deeper.getCell() == root_a->getChildCell(1));
  REQUIRE(deeper.prev());
  CHECK(deeper.getPartition() == second);
  root_a->clear();
  root_b->clear();
}

TEST_CASE_TEMPLATE("[core][traversal] Morton adaptive traversal and ownership", CellType,
                   TraversalCell1D, TraversalCell2D, TraversalCell3D) {
  auto root = std::make_shared<CellType>(nullptr);
  Tree<CellType> tree(1, 2);
  tree.createRootCells({RootCellEntry<CellType>{root}});
  root->getChildCell(0)->split(2);
  MortonIterator<CellType> iterator(tree.getRootCells(), 2);
  check_traversal(root, iterator);
}

TEST_CASE_TEMPLATE("[core][traversal] Hilbert adaptive traversal and ownership", CellType,
                   TraversalCell1D, TraversalCell2D, TraversalCell3D) {
  auto root = std::make_shared<CellType>(nullptr);
  Tree<CellType> tree(1, 2);
  tree.createRootCells({RootCellEntry<CellType>{root}});
  root->getChildCell(0)->split(2);
  HilbertIterator<CellType> iterator(tree.getRootCells(), 2);
  check_traversal(root, iterator);
}

TEST_CASE_TEMPLATE("[core][traversal] Hilbert uniform traversal connects face neighbors", CellType,
                   TraversalCell1D, TraversalCell2D, TraversalCell3D) {
  auto root = std::make_shared<CellType>(nullptr);
  Tree<CellType> tree(1, 2);
  tree.createRootCells({RootCellEntry<CellType>{root}});
  for (const auto &child : root->getChildCells())
    child->split(2);

  // Build positions directly from topology, independently of iterator IDs.
  std::map<const CellType *, std::array<int, 3>> coordinates;
  for (const auto &child : root->getChildCells())
    for (const auto &grandchild : child->getChildCells()) {
      std::array<int, 3> position{};
      for (unsigned dimension{0}; dimension < CellType::dimension_count; ++dimension)
        position[dimension] = 2 * ((child->getSiblingNumber() >> dimension) & 1u)
                              + ((grandchild->getSiblingNumber() >> dimension) & 1u);
      coordinates.emplace(grandchild.get(), position);
    }

  HilbertIterator<CellType> iterator(tree.getRootCells(), 2);
  std::set<std::array<int, 3>> positions;
  std::array<int, 3> previous{};
  iterator.toBegin();
  const unsigned expected_count = CellType::child_count * CellType::child_count;
  unsigned visited = 0;
  do {
    const auto position = coordinates.at(iterator.getCell().get());
    if (visited != 0) {
      int distance = 0;
      for (unsigned dimension{0}; dimension < CellType::dimension_count; ++dimension)
        distance += std::abs(position[dimension] - previous[dimension]);
      CHECK(distance == 1);
    }
    CHECK(positions.insert(position).second);
    previous = position;
    ++visited;
  } while (visited <= expected_count && iterator.next());
  CHECK(visited == expected_count);
}
