#include <doctest.h>

#include <memory>
#include <numeric>
#include <vector>

#include <tamra/mesh/Tree.h>
#include <tamra/parallel/allreduce.h>
#include <tamra/parallel/wrapper.h>


namespace {

struct IndexedData {
  std::vector<std::size_t> slots;

  double getLoad(bool is_leaf, const std::shared_ptr<void>) const {
    return is_leaf ? 1. : 0.;
  }
};

using CellType = Cell<2, 0, 0, IndexedData>;
using TreeType = Tree<CellType>;

struct LocalStore {
  std::vector<unsigned> ids;
  std::vector<double> values;
  std::vector<unsigned> sizes;
  unsigned preparations = 0;

  // Pad each rank differently so a remote index cannot be used locally.
  explicit LocalStore(unsigned rank) : ids(100*rank), values(100*rank) {}

  void append(IndexedData &data, unsigned id, double value) {
    data.slots.push_back(ids.size());
    ids.push_back(id);
    values.push_back(value);
  }

  CellTransfer<IndexedData> transfer() {
    CellTransfer<IndexedData> result;
    result.pack = [this](const IndexedData &data, std::vector<double> &buffer) {
      for (auto slot : data.slots) {
        buffer.push_back(ids.at(slot));
        buffer.push_back(values.at(slot));
      }
    };
    result.prepareReceive = [this](const std::vector<unsigned> &lengths) {
      ++preparations;
      sizes = lengths;
      const auto count = std::accumulate(sizes.begin(), sizes.end(), std::size_t{0}) / 2;
      ids.reserve(ids.size() + count);
      values.reserve(values.size() + count);
    };
    result.unpack = [this](IndexedData &data, CellPayloadView view) {
      CHECK(preparations > 0);
      data.slots.clear();
      for (std::size_t i{view.offset}; i<view.offset+view.size; i+=2)
        append(data, static_cast<unsigned>(view.buffer.at(i)), view.buffer.at(i+1));
    };
    return result;
  }
};

} // namespace

TEST_CASE("[core][transfer] Refresh ghost slots before extrapolating the received data") {
  const unsigned rank = mpi_rank(), size = mpi_size();
  TreeType tree(1, 2, rank, size);
  auto root = std::make_shared<CellType>(nullptr);
  tree.createRootCells({RootCellEntry<CellType>{root}});
  root->markRemoteRecurs();
  LocalStore store(rank);
  for (unsigned i{0}; i<2; ++i)
    if (size == 1 || rank == i) {
      root->markOwned();
      root->getChildCell(i)->markOwned();
      store.append(root->getChildCell(i)->getCellData(), 40+i, 2.5+i);
    }

  // Rank 1 already has a finer ghost than its owner.
  if (rank == 1)
    root->getChildCell(0)->split(2);
  auto task = tree.buildGhostLayer();
  auto transfer = store.transfer();
  unsigned extrapolations = 0;
  auto extrapolate = [&](const auto &cell) {
    ++extrapolations;
    for (const auto &child : cell->getChildCells())
      child->getCellData().slots = cell->getCellData().slots;
  };
  for (unsigned pass{0}; pass<2; ++pass) {
    if (pass && rank < 2) {
      auto &slots = root->getChildCell(rank)->getCellData().slots;
      if (rank == 0)
        store.values.at(slots.front()) += 10.;
      else
        slots.clear();
    }
    tree.exchangeGhostValues(task, extrapolate, transfer);
    CHECK(task.is_finished);
    CHECK(store.preparations == (size == 1 ? 0 : pass+1));
    if (size == 1 || rank >= 2) {
      CHECK(store.sizes.empty());
      continue;
    }

    auto ghost = root->getChildCell(1-rank);
    const auto &slots = ghost->getCellData().slots;
    const bool empty = pass && rank == 0;
    CHECK(store.sizes == std::vector<unsigned>{empty ? 0u : 2u});
    CHECK(slots.size() == (empty ? 0 : 1));
    if (!slots.empty()) {
      CHECK(slots[0] != 100*(1-rank));
      CHECK(store.ids.at(slots[0]) == 41-rank);
      CHECK(store.values.at(slots[0]) == 3.5-rank+10*pass);
    }
    if (rank == 1) {
      CHECK(extrapolations == pass+1);
      CHECK(ghost->getChildCell(0)->getCellData().slots == slots);
    }
  }
}

TEST_CASE("[core][transfer] Empty ranks participate and agree on the exchange interface") {
  const unsigned rank = mpi_rank(), size = mpi_size();
  Tree<Cell<2>> tree(1, 1, rank, size);
  auto root = std::make_shared<Cell<2>>(nullptr);
  tree.createRootCells({RootCellEntry<Cell<2>>{root}});
  if (rank != 0)
    root->markRemoteRecurs();
  auto task = tree.buildGhostLayer();
  unsigned preparations = 0;
  CellTransfer<CellData> transfer;
  transfer.pack = [](const auto &, auto &) { FAIL("Unexpected pack"); };
  transfer.unpack = [](auto &, auto) { FAIL("Unexpected unpack"); };
  transfer.prepareReceive = [&](const auto &sizes) {
    CHECK(sizes.empty());
    ++preparations;
  };
  tree.exchangeGhostValues(task, {}, transfer);
  CHECK(preparations == (size > 1 ? 1 : 0));
  if (size > 1) {
    if (rank == 0)
      CHECK_THROWS_AS(tree.exchangeGhostValues(task), std::invalid_argument);
    else
      CHECK_THROWS_AS(tree.exchangeGhostValues(task, {}, transfer), std::invalid_argument);
  }
}

TEST_CASE("[core][transfer] All ranks report missing or failing callbacks") {
  const unsigned rank = mpi_rank(), size = mpi_size();
  TreeType tree(1, 1, rank, size);
  auto root = std::make_shared<CellType>(nullptr);
  tree.createRootCells({RootCellEntry<CellType>{root}});
  root->markRemoteRecurs();
  if (rank < 2) {
    root->markOwned();
    root->getChildCell(rank)->markOwned();
  }
  auto task = tree.buildGhostLayer();
  LocalStore store(rank);
  auto transfer = store.transfer();
  if (rank == 0)
    transfer.unpack = {};
  CHECK_THROWS_AS(tree.exchangeGhostValues(task, {}, transfer), std::invalid_argument);
  if (size > 1) {
    transfer = store.transfer();
    if (rank == 0)
      transfer.pack = [](const auto &, auto &) { throw std::runtime_error("pack"); };
    CHECK_THROWS_AS(tree.exchangeGhostValues(task, {}, transfer), std::runtime_error);
    transfer = store.transfer();
    if (rank == 1)
      transfer.unpack = [](auto &, auto) { throw std::runtime_error("unpack"); };
    CHECK_THROWS_AS(tree.exchangeGhostValues(task, {}, transfer), std::runtime_error);
  }
}
