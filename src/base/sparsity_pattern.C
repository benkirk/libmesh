// The libMesh Finite Element Library.
// Copyright (C) 2002-2026 Benjamin S. Kirk, John W. Peterson, Roy H. Stogner

// This library is free software; you can redistribute it and/or
// modify it under the terms of the GNU Lesser General Public
// License as published by the Free Software Foundation; either
// version 2.1 of the License, or (at your option) any later version.

// This library is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// Lesser General Public  License for more details.

// You should have received a copy of the GNU Lesser General Public
// License along with this library; if not, write to the Free Software
// Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA



// Local includes
#include "libmesh/sparsity_pattern.h"

// libMesh includes
#include "libmesh/coupling_matrix.h"
#include "libmesh/dof_map.h"
#include "libmesh/elem.h"
#include "libmesh/ghosting_functor.h"
#include "libmesh/hashword.h"
#include "libmesh/parallel_algebra.h"
#include "libmesh/parallel.h"
#include "libmesh/parallel_sync.h"
#include "libmesh/utility.h"
#include "libmesh/reduced_dof_map.h"

// TIMPI includes
#include "timpi/communicator.h"

// C++ includes
#include <numeric> // std::iota, std::partial_sum
#include <set>


namespace libMesh
{
namespace SparsityPattern
{

//-------------------------------------------------------
// we need to implement these constructors here so that
// a full DofMap definition is available.
Build::Build (const DofMap & dof_map_in,
              const CouplingMatrix * dof_coupling_in,
              const std::vector<GhostingFunctor *> & coupling_functors_in,
              const bool implicit_neighbor_dofs_in,
              const bool need_full_sparsity_pattern_in,
              const bool calculate_constrained_in,
              const ReducedDofMap * const reduced_in,
              const unsigned int block_size_in) :
  ParallelObject(dof_map_in),
  dof_map(dof_map_in),
  dof_coupling(dof_coupling_in),
  coupling_functors(coupling_functors_in),
  implicit_neighbor_dofs(implicit_neighbor_dofs_in),
  need_full_sparsity_pattern(need_full_sparsity_pattern_in),
  calculate_constrained(calculate_constrained_in),
  reduced(reduced_in),
  block_size(block_size_in),
  sparsity_pattern(),
  nonlocal_pattern(),
  n_nz(),
  n_oz(),
  block_n_nz(),
  block_n_oz()
{
  libmesh_assert_greater(block_size, 0);
}



Build::Build (Build & other, Threads::split) :
  ParallelObject(other),
  dof_map(other.dof_map),
  dof_coupling(other.dof_coupling),
  coupling_functors(other.coupling_functors),
  implicit_neighbor_dofs(other.implicit_neighbor_dofs),
  need_full_sparsity_pattern(other.need_full_sparsity_pattern),
  calculate_constrained(other.calculate_constrained),
  reduced(other.reduced),
  block_size(other.block_size),
  hashed_dof_sets(other.hashed_dof_sets),
  sparsity_pattern(),
  nonlocal_pattern(),
  n_nz(),
  n_oz(),
  block_n_nz(),
  block_n_oz()
{}



#if defined(__GNUC__) && (__GNUC__ < 4) && !defined(__INTEL_COMPILER)

void _dummy_function(void) {}

#endif



void Build::connected_dofs(const Elem * elem,
                           std::vector<dof_id_type> & dofs_vi,
                           unsigned int vi,
                           std::vector<dof_id_type> & full_dofs,
                           std::vector<dof_id_type> & unretained_dofs)
{
  if (this->reduced)
  {
    // We build a sparsity pattern that will match the size of the reduced system. This is so that
    // we have the data necessary to init the reduced system matrix
    dofs_vi.clear();

    // We'll record unretained dofs because we must check whether they're constrained later.
    // If they're constrained we must be sure to add the constraining dofs to dofs_vi
    unretained_dofs.clear();

    auto total_and_retained_from_scalar_dofs_functor =
        [&dofs_vi, &unretained_dofs, this](const Elem & /*elem*/,
                                           std::vector<dof_id_type> & dof_indices,
                                           const std::vector<dof_id_type> & scalar_dof_indices)
    {
      dof_indices.insert(dof_indices.end(), scalar_dof_indices.begin(), scalar_dof_indices.end());
      for (const auto scalar_dof : scalar_dof_indices)
        (this->reduced->retains_scalar_dof(scalar_dof) ? dofs_vi : unretained_dofs)
            .push_back(scalar_dof);
    };

    auto total_and_retained_from_field_dofs_functor =
        [&dofs_vi, &unretained_dofs, this](const Elem & functor_elem,
                                           const unsigned int node_num,
                                           const unsigned int var_num,
                                           std::vector<dof_id_type> & dof_indices,
                                           const dof_id_type field_dof)
    {
      dof_indices.push_back(field_dof);
      (this->reduced->retains_field_dof(functor_elem, node_num, var_num, field_dof)
           ? dofs_vi
           : unretained_dofs)
          .push_back(field_dof);
    };

    dof_map.dof_indices(elem,
                        full_dofs,
                        vi,
                        total_and_retained_from_scalar_dofs_functor,
                        total_and_retained_from_field_dofs_functor,
                        elem->p_level());

#ifdef LIBMESH_ENABLE_CONSTRAINTS
    // DofMap::constrain_element_matrix() moves the couplings of each constrained dof to its
    // constraining dofs. An unretained constrained dof is absent from dofs_vi, so the
    // find_connected_dofs() call below does not see it. Add its constraining dofs here.
    // DofMap::process_constraints() expands each constraint row until it references only
    // unconstrained dofs, before we build reduced sparsity patterns, so one level of lookup
    // is sufficient here
    const auto & constraints = dof_map.get_dof_constraints();
    for (const auto unretained : unretained_dofs)
      if (const auto it = constraints.find(unretained); it != constraints.end())
        for (const auto & [constraining_dof, weight] : it->second)
          {
            libmesh_ignore(weight);
            dofs_vi.push_back(constraining_dof);
          }
#endif
  }
  else
    dof_map.dof_indices (elem, dofs_vi, vi);

#ifdef LIBMESH_ENABLE_CONSTRAINTS
  dof_map.find_connected_dofs (dofs_vi);
#endif
}



std::vector<Build::VariableGroup>
Build::group_variables(const CouplingMatrix * coupling) const
{
  const unsigned int n_var = dof_map.n_variables();

  // Without a coupling matrix every variable is coupled to every other
  if (!coupling)
    {
      std::vector<unsigned int> all(n_var);
      std::iota(all.begin(), all.end(), 0u);
      return {{all, all}};
    }

  libmesh_assert_equal_to (coupling->size(), n_var);

  std::map<std::vector<unsigned int>, std::vector<unsigned int>> cols_to_rows;
  std::vector<unsigned int> cols;
  for (const auto vi : make_range(n_var))
    {
      cols.clear();
      ConstCouplingRow ccr(vi, *coupling);
      for (const auto & vj : ccr)
        cols.push_back(cast_int<unsigned int>(vj));

      if (!cols.empty())
        cols_to_rows[cols].push_back(vi);
    }

  std::vector<VariableGroup> groups;
  for (auto & [group_cols, group_rows] : cols_to_rows)
    groups.push_back({std::move(group_rows), group_cols});

  return groups;
}



bool Build::already_coupled(std::vector<dof_id_type> rows,
                            std::vector<dof_id_type> cols)
{
  // The same dofs may come in another order
  std::sort(rows.begin(), rows.end());
  std::sort(cols.begin(), cols.end());

  const auto hash = Utility::hashword2(Utility::hashword(rows),
                                       Utility::hashword(cols));

  // if insert failed, we have already seen these dofs
  return !hashed_dof_sets.insert(hash).second;
}



void Build::operator()(const ConstElemRange & range)
{
  // Store the dof couplings specified by library and user coupling
  // functors.  This algorithm should be linear in the (# of
  // elements)*(# nodes per element)
  const unsigned int n_var = dof_map.n_variables();

  // The dofs of each variable on an element and on one it is coupled to
  std::vector<std::vector<dof_id_type>> element_dofs(n_var), partner_dofs(n_var);
  std::vector<dof_id_type> full_dofs, unretained_dofs, rows, cols;

  // The groups for each coupling matrix we have seen, and where in our
  // couplings we put the rows of each group on the current element.
  struct Grouping
  {
    std::vector<VariableGroup> groups;
    std::vector<unsigned int> col_vars;
    std::vector<Couplings::List> rows;
    const Elem * elem;
  };
  std::map<const CouplingMatrix *, Grouping> groupings;

  auto gather = [](const std::vector<unsigned int> & vars,
                   const std::vector<std::vector<dof_id_type>> & var_dofs,
                   std::vector<dof_id_type> & dofs)
    {
      dofs.clear();
      for (const auto v : vars)
        dofs.insert(dofs.end(), var_dofs[v].begin(), var_dofs[v].end());
    };

  for (const auto & elem : range)
    {
      // Make some fake element iterators defining a range
      // pointing to only this element.
      Elem * const * elempp = const_cast<Elem * const *>(&elem);
      Elem * const * elemend = elempp+1;

      const MeshBase::const_element_iterator fake_elem_it =
        MeshBase::const_element_iterator(elempp,
                                         elemend,
                                         Predicates::NotNull<Elem * const *>());

      const MeshBase::const_element_iterator fake_elem_end =
        MeshBase::const_element_iterator(elemend,
                                         elemend,
                                         Predicates::NotNull<Elem * const *>());

      GhostingFunctor::map_type elements_to_couple;
      DofMap::CouplingMatricesSet temporary_coupling_matrices;

      dof_map.merge_ghost_functor_outputs(elements_to_couple,
                                          temporary_coupling_matrices,
                                          dof_map.coupling_functors_begin(),
                                          dof_map.coupling_functors_end(),
                                          fake_elem_it,
                                          fake_elem_end,
                                          DofObject::invalid_processor_id);

      // It only makes sense to compute hashes and see if we can skip
      // doing work when there are a "large" amount of DOFs for a given
      // variable on a given element.  The cutoff for "large" is somewhat
      // arbitrarily chosen based on a test case with a spider node that
      // resulted in O(10^3) dofs per variable for O(10^3) elements.
      // Hashes can collide, so we should not use them on typical elements.
      bool large_element = false;
      for (const auto vi : make_range(n_var))
        {
          this->connected_dofs(elem, element_dofs[vi], vi, full_dofs, unretained_dofs);
          large_element = large_element || element_dofs[vi].size() > 256;
        }

      for (const auto & [partner, ghost_coupling] : elements_to_couple)
        {
          const auto [it, inserted] = groupings.try_emplace(ghost_coupling);
          Grouping & grouping = it->second;
          if (inserted)
            {
              grouping.groups = this->group_variables(ghost_coupling);
              std::set<unsigned int> col_vars;
              for (const auto & group : grouping.groups)
                col_vars.insert(group.cols.begin(), group.cols.end());
              grouping.col_vars.assign(col_vars.begin(), col_vars.end());
            }

          const bool new_rows = inserted || grouping.elem != elem;
          grouping.elem = elem;
          grouping.rows.resize(grouping.groups.size());

          if (partner != elem)
            for (const auto vj : grouping.col_vars)
              this->connected_dofs(partner, partner_dofs[vj], vj, full_dofs, unretained_dofs);

          for (const auto g : index_range(grouping.groups))
            {
              const VariableGroup & group = grouping.groups[g];
              Couplings::List & row_list = grouping.rows[g];

              if (new_rows || large_element)
                gather(group.rows, element_dofs, rows);
              if (new_rows)
                row_list = couplings.add_list(rows.begin(), rows.end());
              if (row_list.begin == row_list.end)
                continue;

              const bool same_list = (partner == elem && group.rows == group.cols);
              if (!same_list || large_element)
                gather(group.cols, partner == elem ? element_dofs : partner_dofs, cols);

              // there might be 0 dofs for the other variables on the same
              // element (when subdomain variables do not overlap)
              if (!same_list && cols.empty())
                continue;

              if (large_element && this->already_coupled(rows, cols))
                continue;

              couplings.rows_and_cols.emplace_back
                (row_list, same_list ? row_list : couplings.add_list(cols.begin(), cols.end()));
            }
        }

      // Another temporary matrix might be given the same address
      if (!temporary_coupling_matrices.empty())
        groupings.clear();
    }
}



void Build::join (const Build & other)
{
  // Append the other thread's couplings to ours
  const std::size_t offset = couplings.dofs.size();
  couplings.dofs.insert(couplings.dofs.end(),
                        other.couplings.dofs.begin(),
                        other.couplings.dofs.end());

  couplings.rows_and_cols.reserve(couplings.rows_and_cols.size() +
                                  other.couplings.rows_and_cols.size());
  for (const auto & [rows, cols] : other.couplings.rows_and_cols)
    couplings.rows_and_cols.push_back({{rows.begin + offset, rows.end + offset},
                                       {cols.begin + offset, cols.end + offset}});

  // Combine the other thread's hashed_dof_sets with ours.
  hashed_dof_sets.insert(other.hashed_dof_sets.begin(),
                         other.hashed_dof_sets.end());
}



void Build::parallel_sync ()
{
  parallel_object_only();
  libmesh_assert(this->comm().verify(need_full_sparsity_pattern));

  this->exchange_couplings();
  this->count_entries();
}



void Build::exchange_couplings ()
{
  const dof_id_type
    first_dof = dof_map.first_dof(),
    end_dof   = dof_map.end_dof();

  // For each processor, a series of: a number of rows, those rows, a
  // number of columns, and those columns.
  std::map<processor_id_type, std::vector<dof_id_type>> to_send;

  std::map<processor_id_type, std::vector<dof_id_type>> rows_by_owner;
  processor_id_type owner = 0;

  for (const auto & [rows, cols] : couplings.rows_and_cols)
    {
      rows_by_owner.clear();

      for (const auto i : make_range(rows.begin, rows.end))
        {
          const dof_id_type row = couplings.dofs[i];
          if (row >= first_dof && row < end_dof)
            continue;

          // The owner is often the same as last time
          if (row < dof_map.first_dof(owner) || row >= dof_map.end_dof(owner))
            owner = dof_map.dof_owner(row);

          rows_by_owner[owner].push_back(row);
        }

      for (const auto & [pid, their_rows] : rows_by_owner)
        {
          auto & data = to_send[pid];
          data.push_back(cast_int<dof_id_type>(their_rows.size()));
          data.insert(data.end(), their_rows.begin(), their_rows.end());
          data.push_back(cast_int<dof_id_type>(cols.end - cols.begin));
          data.insert(data.end(),
                      couplings.dofs.begin() + cols.begin,
                      couplings.dofs.begin() + cols.end);
        }
    }

  auto receive =
    [this](processor_id_type, const std::vector<dof_id_type> & data)
    {
      auto next_list = [this, &data](std::size_t & pos)
        {
          const auto first = data.begin() + pos + 1, last = first + data[pos];
          pos += data[pos] + 1;
          return couplings.add_list(first, last);
        };

      for (std::size_t pos = 0; pos != data.size();)
        {
          const Couplings::List rows = next_list(pos);
          const Couplings::List cols = next_list(pos);
          couplings.rows_and_cols.emplace_back(rows, cols);
        }
    };

  Parallel::push_parallel_vector_data(this->comm(), to_send, receive);
}



void Build::count_entries ()
{
  const dof_id_type
    first_dof    = dof_map.first_dof(),
    end_dof      = dof_map.end_dof(),
    n_local_dofs = dof_map.n_local_dofs();

  // Number the dofs we see from 0: first our own, and then the others
  // in order.
  std::vector<dof_id_type> nonlocal_dofs;
  for (const auto dof : couplings.dofs)
    if (dof < first_dof || dof >= end_dof)
      nonlocal_dofs.push_back(dof);
  std::sort(nonlocal_dofs.begin(), nonlocal_dofs.end());
  nonlocal_dofs.erase(std::unique(nonlocal_dofs.begin(), nonlocal_dofs.end()),
                      nonlocal_dofs.end());

  for (auto & dof : couplings.dofs)
    if (dof >= first_dof && dof < end_dof)
      dof -= first_dof;
    else
      dof = n_local_dofs + cast_int<dof_id_type>
        (std::distance(nonlocal_dofs.begin(),
                       std::lower_bound(nonlocal_dofs.begin(), nonlocal_dofs.end(), dof)));

  // Find which couplings each of our rows is in
  std::vector<std::size_t> row_begin(n_local_dofs + 1, 0);
  for (const auto & [rows, cols] : couplings.rows_and_cols)
    for (const auto i : make_range(rows.begin, rows.end))
      if (couplings.dofs[i] < n_local_dofs)
        row_begin[couplings.dofs[i] + 1]++;
  std::partial_sum(row_begin.begin(), row_begin.end(), row_begin.begin());

  std::vector<dof_id_type> row_couplings(row_begin.back());
  {
    std::vector<std::size_t> next(row_begin.begin(), row_begin.end() - 1);
    for (const auto c : index_range(couplings.rows_and_cols))
      {
        const Couplings::List & rows = couplings.rows_and_cols[c].first;
        for (const auto i : make_range(rows.begin, rows.end))
          if (couplings.dofs[i] < n_local_dofs)
            row_couplings[next[couplings.dofs[i]]++] = cast_int<dof_id_type>(c);
      }
  }

  // Rows which are in the same couplings have the same columns.  The
  // rows of a fully coupled node all are, and they are usually next to
  // each other.
  auto same_as_previous = [&row_begin, &row_couplings](const dof_id_type i)
    {
      return std::equal(row_couplings.begin() + row_begin[i-1],
                        row_couplings.begin() + row_begin[i],
                        row_couplings.begin() + row_begin[i],
                        row_couplings.begin() + row_begin[i+1]);
    };

  // Calls \p f with every column of a row, repeating some columns
  auto for_each_column = [this, &row_begin, &row_couplings](const dof_id_type i, const auto & f)
    {
      for (const auto c : make_range(row_begin[i], row_begin[i+1]))
        {
          const Couplings::List & cols = couplings.rows_and_cols[row_couplings[c]].second;
          for (const auto j : make_range(cols.begin, cols.end))
            f(couplings.dofs[j]);
        }
    };

  n_nz.assign (n_local_dofs, 0);
  n_oz.assign (n_local_dofs, 0);
  sparsity_pattern.resize (n_local_dofs);

  // The last row in which we saw each column
  std::vector<dof_id_type> last_row(n_local_dofs + nonlocal_dofs.size(),
                                    DofObject::invalid_id);

  for (const auto i : make_range(n_local_dofs))
    {
      Row & row = sparsity_pattern[i];

      if (i > 0 && same_as_previous(i))
        {
          n_nz[i] = n_nz[i-1];
          n_oz[i] = n_oz[i-1];
          if (need_full_sparsity_pattern)
            row = sparsity_pattern[i-1];
          continue;
        }

      for_each_column(i, [&](const dof_id_type col)
        {
          if (last_row[col] == i)
            return;

          last_row[col] = i;
          (col < n_local_dofs ? n_nz : n_oz)[i]++;
          if (need_full_sparsity_pattern)
            row.push_back(col < n_local_dofs ? first_dof + col :
                          nonlocal_dofs[col - n_local_dofs]);
        });

      if (need_full_sparsity_pattern)
        std::sort(row.begin(), row.end());
    }

  if (block_size > 1)
    {
      libmesh_assert_equal_to(first_dof % block_size, 0);
      libmesh_assert_equal_to(n_local_dofs % block_size, 0);

      const dof_id_type n_local_blocks = n_local_dofs / block_size;

      // Number the blocks we see like the dofs
      std::vector<dof_id_type> nonlocal_blocks(nonlocal_dofs.size());
      dof_id_type n_blocks = n_local_blocks;
      for (const auto i : index_range(nonlocal_dofs))
        {
          if (i == 0 || nonlocal_dofs[i] / block_size != nonlocal_dofs[i-1] / block_size)
            n_blocks++;
          nonlocal_blocks[i] = n_blocks - 1;
        }

      block_n_nz.assign (n_local_blocks, 0);
      block_n_oz.assign (n_local_blocks, 0);
      last_row.assign (n_blocks, DofObject::invalid_id);

      for (const auto b : make_range(n_local_blocks))
        for (const auto i : make_range(b * block_size, (b+1) * block_size))
          if (i == b * block_size || !same_as_previous(i))
            for_each_column(i, [&](const dof_id_type col)
              {
                const dof_id_type col_block = col < n_local_dofs ?
                  col / block_size : nonlocal_blocks[col - n_local_dofs];

                if (last_row[col_block] == b)
                  return;

                last_row[col_block] = b;
                (col_block < n_local_blocks ? block_n_nz : block_n_oz)[b]++;
              });
    }

  // We are done with these, and they use a lot of memory
  couplings = Couplings();
}



void Build::raise_block_counts (const std::vector<dof_id_type> & old_n_nz,
                                const std::vector<dof_id_type> & old_n_oz)
{
  const dof_id_type
    n_local_blocks    = dof_map.n_local_dofs() / block_size,
    n_nonlocal_blocks = dof_map.n_dofs() / block_size - n_local_blocks;

  // We are only told how many entries were added to a row, not where,
  // so every one of them might be in a block of its own.
  auto raise = [this](std::vector<dof_id_type> & block_counts,
                      const std::vector<dof_id_type> & old_counts,
                      const std::vector<dof_id_type> & new_counts,
                      const dof_id_type n_col_blocks)
    {
      libmesh_assert_equal_to(old_counts.size(), new_counts.size());

      for (const auto i : index_range(new_counts))
        if (new_counts[i] > old_counts[i])
          {
            dof_id_type & count = block_counts[i / block_size];
            count = std::min(count + (new_counts[i] - old_counts[i]), n_col_blocks);
          }
    };

  raise(block_n_nz, old_n_nz, n_nz, n_local_blocks);
  raise(block_n_oz, old_n_oz, n_oz, n_nonlocal_blocks);
}



void Build::apply_extra_sparsity_object(SparsityPattern::AugmentSparsityPattern & asp)
{
  std::vector<dof_id_type> old_n_nz, old_n_oz;
  if (block_size > 1)
    {
      old_n_nz = n_nz;
      old_n_oz = n_oz;
    }

  asp.augment_sparsity_pattern (sparsity_pattern, n_nz, n_oz);

  if (block_size > 1)
    this->raise_block_counts (old_n_nz, old_n_oz);
}



void Build::apply_extra_sparsity_function(void (*func)(SparsityPattern::Graph & sparsity,
                                                       std::vector<dof_id_type> & n_nz,
                                                       std::vector<dof_id_type> & n_oz,
                                                       void * context),
                                          void * context)
{
  std::vector<dof_id_type> old_n_nz, old_n_oz;
  if (block_size > 1)
    {
      old_n_nz = n_nz;
      old_n_oz = n_oz;
    }

  func(sparsity_pattern, n_nz, n_oz, context);

  if (block_size > 1)
    this->raise_block_counts (old_n_nz, old_n_oz);
}


std::size_t Build::n_nonzeros() const
{
  // At some point I'll remember that "C++17" compilers don't always
  // come with complete C++17 standard libraries.
  // std::size_t total_nonzeros = std::reduce(n_nz.begin(), n_nz.end(), std::size_t(0));
  // total_nonzeros += std::reduce(n_oz.begin(), n_oz.end(), std::size_t(0));

  std::size_t total_nonzeros = 0;
  for (auto nnzi : n_nz)
    total_nonzeros += nnzi;
  for (auto nozi : n_oz)
    total_nonzeros += nozi;

  this->comm().sum(total_nonzeros);
  return total_nonzeros;
}


} // namespace SparsityPattern
} // namespace libMesh
