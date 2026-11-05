#include "CellTransfer.h"

#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <utility>

#include <tamra/parallel/allreduce.h>
#include <tamra/parallel/alltoallv.h>
#include <tamra/parallel/wrapper.h>


namespace tamra::detail {

struct DefaultCellTransfer {};

// Check the selected interface before changing ownership.
template<typename TransferType>
void validate_cell_transfer(const TransferType &transfer, const unsigned size) {
  constexpr bool use_default = std::is_same_v<TransferType, DefaultCellTransfer>;
  bool valid = true;
  if constexpr (!use_default)
    valid = transfer.pack && transfer.unpack;

  if (size > 1) {
    const unsigned local[] = {use_default, valid};
    unsigned totals[2];
    array_sum_allreduce(local, totals, 2);
    valid = (totals[0] == 0 || totals[0] == size) && totals[1] == size;
  }
  if (!valid)
    throw std::invalid_argument("CellTransfer: all ranks must use the same interface with both pack and unpack");
}

// Report local callback errors on all ranks before the next collective.
template<typename Function>
void apply_cell_transfer(Function function) {
  std::exception_ptr error;
  try {
    function();
  } catch (...) {
    error = std::current_exception();
  }
  bool success;
  bool_and_allreduce(!error, success);
  if (error)
    std::rethrow_exception(error);
  if (!success)
    throw std::runtime_error("CellTransfer: failed on another rank");
}

// vector_alltoallv uses int for both counts and cumulative displacements.
template<typename T, typename BufferType>
void exchange_cell_buffers(const std::vector<std::vector<T>> &send_buffers, BufferType &recv_buffer) {
  constexpr std::size_t limit = std::numeric_limits<int>::max();
  std::vector<int> send_counts(send_buffers.size()), recv_counts;
  std::size_t total_send = 0;
  bool valid = true;
  for (std::size_t p{0}; p<send_buffers.size(); ++p) {
    if (send_buffers[p].size() > limit - total_send) {
      valid = false;
      break;
    }
    send_counts[p] = static_cast<int>(send_buffers[p].size());
    total_send += send_buffers[p].size();
  }
  scalar_alltoall(send_counts, recv_counts);
  const auto total_recv = std::accumulate(recv_counts.begin(), recv_counts.end(), std::uint64_t{0});
  bool_and_allreduce(valid && total_recv <= limit, valid);
  if (!valid)
    throw std::length_error("CellTransfer: MPI count or displacement exceeds int");
  vector_alltoallv(send_buffers, recv_buffer, recv_counts);
}

// Exchange packed records, then let the manager visit their destination cells.
template<typename CellType, typename TransferType, typename ReceiveFunction>
void exchange_cell_data(const std::vector<std::vector<std::shared_ptr<CellType>>> &cells_to_send,
                        const TransferType &transfer, ReceiveFunction receive) {
  using CellDataType = typename CellType::CellDataType;
  constexpr bool use_default = std::is_same_v<TransferType, DefaultCellTransfer>;
  std::vector<std::vector<unsigned>> send_sizes(cells_to_send.size());
  std::vector<std::vector<double>> send_buffers(cells_to_send.size());
  apply_cell_transfer([&]() {
    if (cells_to_send.size() != mpi_size())
      throw std::invalid_argument("CellTransfer: expected one send list per rank");
    for (std::size_t p{0}; p<cells_to_send.size(); ++p) {
      auto &buffer = send_buffers[p];
      send_sizes[p].reserve(cells_to_send[p].size());
      for (const auto &cell : cells_to_send[p]) {
        const auto offset = buffer.size();
        if constexpr (use_default) {
          const ParallelData &source = cell->getCellData();
          const auto data = source.toVectorOfData();
          buffer.insert(buffer.end(), data.begin(), data.end());
        } else
          transfer.pack(cell->getCellData(), buffer);
        if (buffer.size() < offset || buffer.size() - offset > std::numeric_limits<unsigned>::max())
          throw std::length_error("CellTransfer: invalid packed cell size");
        send_sizes[p].push_back(static_cast<unsigned>(buffer.size() - offset));
      }
    }
  });

  std::vector<unsigned> sizes;
  std::vector<double> buffer;
  exchange_cell_buffers(send_sizes, sizes);
  exchange_cell_buffers(send_buffers, buffer);

  apply_cell_transfer([&]() {
    if constexpr (!use_default)
      if (transfer.prepareReceive)
        transfer.prepareReceive(sizes);

    std::size_t index = 0, offset = 0;
    receive([&](const std::shared_ptr<CellType> &cell) {
      if (index >= sizes.size() || sizes[index] > buffer.size() - offset)
        throw std::runtime_error("CellTransfer: missing cell data");
      const auto length = sizes[index++];
      if constexpr (use_default) {
        auto data = std::make_unique<CellDataType>();
        ParallelData &destination = *data;
        destination.fromVectorOfData(std::vector<double>(buffer.begin() + offset, buffer.begin() + offset + length));
        cell->setCellData(std::move(data));
      } else
        transfer.unpack(cell->getCellData(), {buffer, offset, length});
      offset += length;
    });
    if (index != sizes.size() || offset != buffer.size())
      throw std::runtime_error("CellTransfer: unused cell data");
  });
}

} // namespace tamra::detail
