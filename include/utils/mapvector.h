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



#ifndef LIBMESH_MAPVECTOR_H
#define LIBMESH_MAPVECTOR_H

// C++ Includes   -----------------------------------
#include <algorithm>
#include <cstddef>
#include <functional>
#include <map>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace libMesh
{

/**
 * Memory for many objects of one size, freed when the pool is
 * destroyed.  An object which is given back is the next to be reused.
 *
 * Objects allocated one after another are adjacent, except for a gap in
 * every 4 KiB.  Without it, the nodes near the root of a std::map which
 * was filled in order are a power of two times their size apart, and so
 * compete for the same few cache lines.
 *
 * \author Benjamin S. Kirk
 * \date 2026
 */
class NodePool
{
public:
  NodePool() = default;
  NodePool(const NodePool &) = delete;
  NodePool & operator=(const NodePool &) = delete;

  /**
   * Makes the first block large enough for \p n objects.
   */
  void reserve(std::size_t n) { _n_reserved = n; }

  void * allocate(std::size_t size)
  {
    // The first request sets the size of the objects in the pool
    if (!_size && size >= sizeof(void *))
      _size = size;

    if (size != _size)
      return ::operator new(size);

    if (_free)
      {
        void * p = _free;
        _free = *static_cast<void **>(p);
        return p;
      }

    // Leave a gap
    if (++_n_carved % this->objects_per_gap() == 0 && _next != _end)
      _next += _size;

    if (_next == _end)
      this->new_block();

    void * p = _next;
    _next += _size;
    return p;
  }

  void deallocate(void * p, std::size_t size)
  {
    if (size != _size)
      {
        ::operator delete(p);
        return;
      }

    _free = new (p) void *(_free);
  }

private:
  std::size_t objects_per_gap() const
  { return std::max(std::size_t(4096) / _size, std::size_t(2)); }

  void new_block()
  {
    // Each block is half as large again as the last
    std::size_t n = std::max(_n_last_block + _n_last_block / 2, std::size_t(32));
    if (_blocks.empty())
      n = std::max(n, _n_reserved + _n_reserved / (this->objects_per_gap() - 1) + 1);

    _blocks.emplace_back(new char[n * _size]);
    _next = _blocks.back().get();
    _end = _next + n * _size;
    _n_last_block = n;
  }

  std::vector<std::unique_ptr<char[]>> _blocks;
  char * _next = nullptr;
  char * _end = nullptr;
  void * _free = nullptr;
  std::size_t _size = 0;
  std::size_t _n_reserved = 0;
  std::size_t _n_last_block = 0;
  std::size_t _n_carved = 0;
};


/**
 * Allocates from a \p NodePool that belongs to the container, so that
 * the memory is freed with the container.  A copy of the container gets
 * a pool of its own.
 *
 * \author Benjamin S. Kirk
 * \date 2026
 */
template <typename T>
class NodePoolAllocator
{
public:
  static_assert(alignof(T) <= alignof(std::max_align_t),
                "NodePool does not support over-aligned types");

  typedef T value_type;
  typedef std::true_type propagate_on_container_move_assignment;
  typedef std::true_type propagate_on_container_swap;
  typedef std::false_type is_always_equal;

  NodePoolAllocator() : _pool(std::make_shared<NodePool>()) {}

  // Moving copies, because a moved-from container still needs a pool
  NodePoolAllocator(const NodePoolAllocator &) = default;
  NodePoolAllocator & operator=(const NodePoolAllocator &) = default;

  template <typename U>
  NodePoolAllocator(const NodePoolAllocator<U> & o) : _pool(o._pool) {}

  NodePoolAllocator select_on_container_copy_construction() const
  { return NodePoolAllocator(); }

  void reserve(std::size_t n) { _pool->reserve(n); }

  T * allocate(std::size_t n)
  { return static_cast<T *>(_pool->allocate(n * sizeof(T))); }

  void deallocate(T * p, std::size_t n)
  { _pool->deallocate(p, n * sizeof(T)); }

  template <typename U>
  bool operator==(const NodePoolAllocator<U> & o) const { return _pool == o._pool; }

  template <typename U>
  bool operator!=(const NodePoolAllocator<U> & o) const { return _pool != o._pool; }

private:
  template <typename U> friend class NodePoolAllocator;

  std::shared_ptr<NodePool> _pool;
};


/**
 * This \p mapvector templated class is intended to provide the
 * performance characteristics of a std::map with an interface more
 * closely resembling that of a std::vector, for use with
 * DistributedMesh.
 *
 * \author  Roy H. Stogner
 */

template <typename Val, typename index_t=unsigned int>
class mapvector :
  public std::map<index_t, Val, std::less<index_t>,
                  NodePoolAllocator<std::pair<const index_t, Val>>>
{
public:
  typedef std::map<index_t, Val, std::less<index_t>,
                   NodePoolAllocator<std::pair<const index_t, Val>>> maptype;

  class veclike_iterator
  {
  public:
    veclike_iterator(const typename maptype::iterator & i)
      : it(i) {}

    Val & operator*() const { return it->second; }

    index_t index() const { return it->first; }

    veclike_iterator & operator++() { ++it; return *this; }

    veclike_iterator operator++(int)
    {
      veclike_iterator i = *this;
      ++(*this);
      return i;
    }

    bool operator==(const veclike_iterator & other) const
    {
      return it == other.it;
    }

    bool operator!=(const veclike_iterator & other) const
    {
      return it != other.it;
    }

  private:
    friend class mapvector;

    typename maptype::iterator it;
  };

  class const_veclike_iterator
  {
  public:
    const_veclike_iterator(const typename maptype::const_iterator & i)
      : it(i) {}

    const_veclike_iterator(const veclike_iterator & i)
      : it(i.it) {}

    const Val & operator*() const { return it->second; }

    index_t index() const { return it->first; }

    const_veclike_iterator & operator++() { ++it; return *this; }

    const_veclike_iterator operator++(int)
    {
      veclike_iterator i = *this;
      ++(*this);
      return i;
    }

    bool operator==(const const_veclike_iterator & other) const
    {
      return it == other.it;
    }

    bool operator!=(const const_veclike_iterator & other) const
    {
      return it != other.it;
    }

  private:
    friend class mapvector;

    typename maptype::const_iterator it;
  };

  class const_reverse_veclike_iterator
  {
  public:
    const_reverse_veclike_iterator(const typename maptype::const_reverse_iterator & i)
      : it(i) {}

    const_reverse_veclike_iterator(const const_veclike_iterator & i)
      : it(i.it) {}

    const_reverse_veclike_iterator(const veclike_iterator & i)
      : it(i.it) {}

    const Val & operator*() const { return it->second; }

    const_reverse_veclike_iterator & operator++() { ++it; return *this; }

    const_reverse_veclike_iterator operator++(int)
    {
      const_reverse_veclike_iterator i = *this;
      ++(*this);
      return i;
    }

    bool operator==(const const_reverse_veclike_iterator & other) const
    {
      return it == other.it;
    }

    bool operator!=(const const_reverse_veclike_iterator & other) const
    {
      return it != other.it;
    }

  private:
    friend class mapvector;

    typename maptype::const_reverse_iterator it;
  };

  /**
   * Moves the entries to new memory, in order, and frees the memory they
   * were in.  Invalidates iterators.
   */
  void compact()
  {
    typename maptype::allocator_type allocator;
    allocator.reserve(this->size());

    maptype packed(allocator);
    for (const auto & entry : static_cast<const maptype &>(*this))
      packed.emplace_hint(packed.end(), entry);

    maptype::swap(packed);
  }

  veclike_iterator find (const index_t & k)
  {
    return veclike_iterator(maptype::find(k));
  }

  const_veclike_iterator find (const index_t & k) const
  {
    return const_veclike_iterator(maptype::find(k));
  }

  Val & operator[] (const index_t & k)
  {
    return maptype::operator[](k);
  }

  Val operator[] (const index_t & k) const
  {
    auto it = this->maptype::find(k);
    return it == this->end().it? Val() : it->second;
  }

  void erase(index_t i)
  {
    maptype::erase(i);
  }

  veclike_iterator erase(const veclike_iterator & pos)
  {
    return veclike_iterator(maptype::erase(pos.it));
  }

  veclike_iterator begin()
  {
    return veclike_iterator(maptype::begin());
  }

  const_veclike_iterator begin() const
  {
    return const_veclike_iterator(maptype::begin());
  }

  veclike_iterator end()
  {
    return veclike_iterator(maptype::end());
  }

  const_veclike_iterator end() const
  {
    return const_veclike_iterator(maptype::end());
  }
};

} // namespace libMesh

#endif // LIBMESH_MAPVECTOR_H
