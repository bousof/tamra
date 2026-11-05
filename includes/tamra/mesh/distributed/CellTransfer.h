/*
 *
 *  Copyright (c) 2026 Sofiane BOUSABAA
 *  Licensed under the MIT License (see LICENSE file in project root)
 *
 *  Description: Application callbacks for exchanging cell data.
 */

#pragma once

#include <cstddef>
#include <functional>
#include <vector>


// Only [offset, offset + size) belongs to this cell. Both counts are in doubles.
struct CellPayloadView {
  const std::vector<double> &buffer;
  std::size_t offset;
  std::size_t size;
};

// Borrowed for one synchronous exchange. Use the same overload on every rank.
template<typename CellDataType>
struct CellTransfer {
  // Append one cell, including cells already marked remote by load balancing.
  std::function<void(const CellDataType&, std::vector<double>&)> pack;
  // Replace the destination contents. The view is valid only during unpack.
  std::function<void(CellDataType&, CellPayloadView)> unpack;
  // Optional allocation before unpacking, in source rank and cell order.
  std::function<void(const std::vector<unsigned>&)> prepareReceive{};
};

#include "CellTransfer.tpp"
