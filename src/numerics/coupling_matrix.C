// The libMesh Finite Element Library.
// Copyright (C) 2002-2026 Benjamin S. Kirk, John W. Peterson, Roy H. Stogner

// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// Lesser General Public License for more details.

// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA


#include "libmesh/coupling_matrix.h"

// C++ includes
#include <algorithm>
#include <iterator>


namespace libMesh {

CouplingMatrix & CouplingMatrix::operator&= (const CouplingMatrix & other)
{
  // The location of an entry depends on the size of its matrix
  libmesh_assert_equal_to(this->_size, other._size);

  // Both matrices have sorted ranges, so we can merge those in order
  rc_type all_ranges;
  all_ranges.reserve(this->_ranges.size() + other._ranges.size());
  std::merge(this->_ranges.begin(), this->_ranges.end(),
             other._ranges.begin(), other._ranges.end(),
             std::back_inserter(all_ranges));

  // Ranges in a matrix should not touch, so we join any which overlap
  // or are contiguous
  this->_ranges.clear();
  for (const auto & range : all_ranges)
    if (this->_ranges.empty() || range.first > this->_ranges.back().second + 1)
      this->_ranges.push_back(range);
    else
      this->_ranges.back().second = std::max(this->_ranges.back().second, range.second);

  // Behave like a standard modification operator
  return *this;
}

}
