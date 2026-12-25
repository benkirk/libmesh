#include <libmesh/equation_systems.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/elem.h>
#include <libmesh/dof_map.h>
#include <libmesh/coupling_matrix.h>
#include <libmesh/dirichlet_boundaries.h>
#include <libmesh/ghosting_functor.h>
#include <libmesh/mesh_refinement.h>
#include <libmesh/partitioner.h>
#include <libmesh/sparsity_pattern.h>
#include <libmesh/zero_function.h>
#include <libmesh/replicated_mesh.h>

#include <timpi/parallel_implementation.h>

#include "test_comm.h"
#include "libmesh_cppunit.h"

#include <algorithm>
#include <functional>
#include <regex>
#include <set>
#include <string>

using namespace libMesh;

#ifdef LIBMESH_ENABLE_CONSTRAINTS
// This class is used by testConstraintLoopDetection
class MyConstraint : public System::Constraint
{
private:

  System & _sys;

public:

  MyConstraint( System & sys ) : Constraint(), _sys(sys) {}

  virtual ~MyConstraint() {}

  void constrain()
  {
    {
      const dof_id_type constrained_dof_index = 0;
      DofConstraintRow constraint_row;
      constraint_row[1] = 1.0;
      _sys.get_dof_map().add_constraint_row( constrained_dof_index, constraint_row, 0., true);
    }
    {
      const dof_id_type constrained_dof_index = 1;
      DofConstraintRow constraint_row;
      constraint_row[0] = 1.0;
      _sys.get_dof_map().add_constraint_row( constrained_dof_index, constraint_row, 0., true);
    }
  }
};

class GhostDofConstraint : public System::Constraint
{
private:

  System & _sys;

public:

  GhostDofConstraint(System & sys) : Constraint(), _sys(sys) {}

  void constrain() override
  {
    const unsigned int sys_num = _sys.number();

    // Constrain the interface DOF on node 3 by the distant DOF on node 0.
    // On the processor owning element 3, both DOFs are nonlocal, but only
    // node 3 is directly needed by the local element.
    const dof_id_type constrained_dof =
      _sys.get_mesh().node_ref(3).dof_number(sys_num, 0, 0);
    const dof_id_type dependency_dof =
      _sys.get_mesh().node_ref(0).dof_number(sys_num, 0, 0);

    // This represents constrained_dof = dependency_dof.
    DofConstraintRow constraint_row;
    constraint_row[dependency_dof] = 1.;
    _sys.get_dof_map().add_constraint_row(constrained_dof, constraint_row);
  }
};

class GhostDofConstraintPartitioner : public Partitioner
{
public:

  std::unique_ptr<Partitioner> clone() const override
  {
    return std::make_unique<GhostDofConstraintPartitioner>(*this);
  }

  virtual bool partitions_from_scratch () const override { return true; }

protected:

  void _do_partition(MeshBase & mesh, const unsigned int n) override
  {
    // Keep the first three elements on processor 0 and move the final
    // element to another processor, creating a processor interface at node 3.
    for (auto & elem : mesh.active_element_ptr_range())
      elem->processor_id() = 0;

    if (n > 1)
      mesh.elem_ref(3).processor_id() = n - 1;
  }
};
#endif


// Couples every element to element 0, with a coupling matrix of its own
class CoupleToFirstElem : public GhostingFunctor
{
public:
  CoupleToFirstElem(const MeshBase & mesh, const CouplingMatrix & coupling) :
    GhostingFunctor(mesh), _coupling(coupling) {}

  virtual std::unique_ptr<GhostingFunctor> clone () const override
  { return std::make_unique<CoupleToFirstElem>(*this->get_mesh(), _coupling); }

  virtual void operator() (const MeshBase::const_element_iterator & range_begin,
                           const MeshBase::const_element_iterator & range_end,
                           processor_id_type p,
                           map_type & coupled_elements) override
  {
    const Elem * const first = this->get_mesh()->elem_ptr(0);
    if (first->processor_id() == p)
      return;

    for (const auto & elem : as_range(range_begin, range_end))
      if (elem != first)
        coupled_elements.emplace(first, &_coupling);
  }

private:
  const CouplingMatrix & _coupling;
};


// Couples every element to itself, with one of several coupling matrices
class CoupleWithinElem : public GhostingFunctor
{
public:
  CoupleWithinElem(const MeshBase & mesh, const std::vector<CouplingMatrix> & couplings) :
    GhostingFunctor(mesh), _couplings(couplings) {}

  virtual std::unique_ptr<GhostingFunctor> clone () const override
  { return std::make_unique<CoupleWithinElem>(*this->get_mesh(), _couplings); }

  virtual void operator() (const MeshBase::const_element_iterator & range_begin,
                           const MeshBase::const_element_iterator & range_end,
                           processor_id_type p,
                           map_type & coupled_elements) override
  {
    for (const auto & elem : as_range(range_begin, range_end))
      if (elem->processor_id() != p)
        coupled_elements.emplace(elem, &_couplings[elem->id() % _couplings.size()]);
  }

private:
  const std::vector<CouplingMatrix> & _couplings;
};


class DofMapTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( DofMapTest );

  CPPUNIT_TEST( testDofOwnerOnEdge3 );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testDofOwnerOnQuad9 );
  CPPUNIT_TEST( testDofOwnerOnTri6 );
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testDofOwnerOnHex27 );
#endif

#if defined(LIBMESH_ENABLE_EXCEPTIONS)
  CPPUNIT_TEST( testBadElemFECombo );
#endif

#if defined(LIBMESH_ENABLE_CONSTRAINTS) && defined(LIBMESH_ENABLE_EXCEPTIONS) && LIBMESH_DIM > 1
  CPPUNIT_TEST( testConstraintLoopDetection );
#endif

#if defined(LIBMESH_ENABLE_CONSTRAINTS)
  CPPUNIT_TEST( testGhostConstraintSendList );
#endif

  CPPUNIT_TEST( testArrayDofIndices );

#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testBlockCountsFullCoupling );
  CPPUNIT_TEST( testBlockCountsPartialCoupling );
  CPPUNIT_TEST( testBlockCountsOtherSpaces );
  CPPUNIT_TEST( testBlockCountsCouplingFunctor );
#ifdef LIBMESH_ENABLE_DIRICHLET
  CPPUNIT_TEST( testBlockCountsDirichlet );
#endif
#ifdef LIBMESH_ENABLE_AMR
  CPPUNIT_TEST( testBlockCountsHangingNodes );
#endif
  CPPUNIT_TEST( testBlockCountsExtraSparsity );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

public:
  void setUp()
  {}

  void tearDown()
  {}

  void testDofOwner(const ElemType elem_type)
  {
    Mesh mesh(*TestCommWorld);

    EquationSystems es(mesh);
    System &sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", THIRD, HIERARCHIC);

    const unsigned int n_elem_per_side = 3;
    const std::unique_ptr<Elem> test_elem = Elem::build(elem_type);
    const unsigned int ymax = test_elem->dim() > 1;
    const unsigned int zmax = test_elem->dim() > 2;
    const unsigned int ny = ymax * n_elem_per_side;
    const unsigned int nz = zmax * n_elem_per_side;

    MeshTools::Generation::build_cube (mesh,
                                       n_elem_per_side,
                                       ny,
                                       nz,
                                       0., 1.,
                                       0., ymax,
                                       0., zmax,
                                       elem_type);

    es.init();

    DofMap & dof_map = sys.get_dof_map();
    for (dof_id_type id = 0; id != dof_map.n_dofs(); ++id)
      {
        const processor_id_type pid = dof_map.dof_owner(id);
        CPPUNIT_ASSERT(dof_map.first_dof(pid) <= id);
        CPPUNIT_ASSERT(id < dof_map.end_dof(pid));
      }
  }



  void testDofOwnerOnEdge3() { LOG_UNIT_TEST; testDofOwner(EDGE3); }
  void testDofOwnerOnQuad9() { LOG_UNIT_TEST; testDofOwner(QUAD9); }
  void testDofOwnerOnTri6()  { LOG_UNIT_TEST; testDofOwner(TRI6); }
  void testDofOwnerOnHex27() { LOG_UNIT_TEST; testDofOwner(HEX27); }

#if defined(LIBMESH_ENABLE_EXCEPTIONS)
  void testBadElemFECombo()
  {
    LOG_UNIT_TEST;

    Mesh mesh(*TestCommWorld);

    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", SECOND);

    MeshTools::Generation::build_square (mesh,4,4,-1., 1.,-1., 1., QUAD4);

    // We need at least one element per processor to make sure
    // everyone throws and we don't get out of sync before going on to
    // future tests.
    dof_id_type min_local_elem = mesh.n_local_elem();
    mesh.comm().min(min_local_elem);

    if (!min_local_elem)
      return;

    // We can't just CPPUNIT_ASSERT_THROW, because we want to make
    // sure we were thrown from the right place with the right error
    // message!
    bool threw_desired_exception = false;
    try {
      es.init();
    }
    catch (libMesh::LogicError & e) {
      std::regex msg_regex("only supports FEInterface::max_order");
      CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
      threw_desired_exception = true;
    }
    catch (...) {
      CPPUNIT_ASSERT_MESSAGE("Unexpected exception type thrown", false);
    }

    // If we have more than 4*4 processors, or a poor partitioner, we
    // might not get an exception on every processor
    mesh.comm().max(threw_desired_exception);

    CPPUNIT_ASSERT(threw_desired_exception);
  }
#endif

#if defined(LIBMESH_ENABLE_CONSTRAINTS) && defined(LIBMESH_ENABLE_EXCEPTIONS)
  void testConstraintLoopDetection()
  {
    LOG_UNIT_TEST;
    Mesh mesh(*TestCommWorld);

    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", FIRST);

    MyConstraint my_constraint(sys);
    sys.attach_constraint_object(my_constraint);

    MeshTools::Generation::build_square (mesh,4,4,-1., 1.,-1., 1., QUAD4);

    // Tell the dof_map to check for constraint loops
    DofMap & dof_map = sys.get_dof_map();
    dof_map.set_error_on_constraint_loop(true);

    CPPUNIT_ASSERT_THROW_MESSAGE("Constraint loop not detected", es.init(), libMesh::LogicError);
  }
#endif

#if defined(LIBMESH_ENABLE_CONSTRAINTS)
  void testGhostConstraintSendList()
  {
    LOG_UNIT_TEST;

    if (TestCommWorld->size() == 1)
      return;

    ReplicatedMesh mesh(*TestCommWorld);
    mesh.partitioner() = std::make_unique<GhostDofConstraintPartitioner>();

    // Build this four-element line:
    //
    //   node:  0 ----- 1 ----- 2 ----- 3 ----- 4
    //   elem:     0       1       2       3
    //   owner:    0       0       0     remote
    //
    // Node 3 remains owned by processor 0, so its DOF is ghosted on the
    // processor owning element 3. Node 0 is too distant to be ghosted by
    // the ordinary element-neighbor send-list construction.
    MeshTools::Generation::build_line(mesh, 4, 0., 4., EDGE2);
    const processor_id_type ghost_dof_processor = mesh.elem_ref(3).processor_id();
    mesh.node_ref(3).processor_id() = 0;

    EquationSystems es(mesh);
    // The default route should not ghost dependencies of constrained ghost DOFs.
    System & default_sys = es.add_system<System>("DefaultSystem");
    default_sys.add_variable("u", FIRST);
    // The enabled route should add those dependencies to the send list.
    System & ghost_sys = es.add_system<System>("GhostSystem");
    ghost_sys.add_variable("u", FIRST);

    GhostDofConstraint default_constraint(default_sys);
    default_sys.attach_constraint_object(default_constraint);
    GhostDofConstraint ghost_constraint(ghost_sys);
    ghost_sys.attach_constraint_object(ghost_constraint);

    // Enable the new behavior only for GhostSystem so DefaultSystem provides
    // a control route using the original send-list behavior.
    DofMap & ghost_dof_map = ghost_sys.get_dof_map();
    ghost_dof_map.ghost_constraints_needed();
    es.init();

    // Only the processor owning element 3 has the constrained DOF as a ghost
    // supported by one of its local elements.
    if (mesh.processor_id() == ghost_dof_processor)
      {
        const Elem & local_elem = mesh.elem_ref(3);
        CPPUNIT_ASSERT_EQUAL(mesh.processor_id(), local_elem.processor_id());

        auto verify_send_list = [&local_elem](System & sys, const bool dependency_is_ghosted)
        {
          DofMap & dof_map = sys.get_dof_map();
          const dof_id_type ghost_constrained_dof =
            sys.get_mesh().node_ref(3).dof_number(sys.number(), 0, 0);
          const dof_id_type dependency_dof =
            sys.get_mesh().node_ref(0).dof_number(sys.number(), 0, 0);

          CPPUNIT_ASSERT(!dof_map.local_index(ghost_constrained_dof));
          CPPUNIT_ASSERT(!dof_map.local_index(dependency_dof));

          // Verify that the nonlocal constrained DOF is supported by this
          // processor's local element, making it a constrained ghost DOF.
          std::vector<dof_id_type> local_dofs;
          dof_map.dof_indices(&local_elem, local_dofs);
          CPPUNIT_ASSERT(std::find(local_dofs.begin(), local_dofs.end(), ghost_constrained_dof) !=
                         local_dofs.end());

          const auto & send_list = dof_map.get_send_list();
          // The constrained DOF is always ghosted because the local element
          // uses it; its distant dependency is ghosted only when requested.
          CPPUNIT_ASSERT(std::binary_search(send_list.begin(), send_list.end(),
                                            ghost_constrained_dof));
          // This assertion is false for the control route and true for the
          // route with ghost constraint dependency expansion enabled.
          CPPUNIT_ASSERT_EQUAL(dependency_is_ghosted,
                               std::binary_search(send_list.begin(), send_list.end(),
                                                  dependency_dof));
        };

        verify_send_list(default_sys, false);
        verify_send_list(ghost_sys, true);
      }
  }
#endif

  void testArrayDofIndicesWithType(const FEType & fe_type)
  {
    Mesh mesh(*TestCommWorld);
    EquationSystems es(mesh);
    auto & sys = es.add_system<System>("SimpleSystem");
    const auto last_var = sys.add_variable_array({"u0", "u1"}, fe_type);
    MeshTools::Generation::build_square (mesh,1,1,-1., 1.,-1., 1., QUAD9);
    es.init();
    auto & dof_map = sys.get_dof_map();
    const auto * const elem = mesh.query_elem_ptr(0);
    if (elem)
    {
      std::vector<dof_id_type> array_dofs, work_dofs, dofs;
      dof_map.array_dof_indices(elem, array_dofs, last_var);
      // Make sure there are no duplicates
      std::sort(array_dofs.begin(), array_dofs.end());
      auto it = std::unique(array_dofs.begin(), array_dofs.end());
      array_dofs.erase(it, array_dofs.end());
      CPPUNIT_ASSERT_EQUAL(static_cast<std::size_t>(dof_map.n_dofs()), array_dofs.size());
      dof_map.dof_indices(elem, work_dofs, last_var);
      dofs = work_dofs;
      dof_map.dof_indices(elem, work_dofs, last_var - 1);
      dofs.insert(dofs.end(), work_dofs.begin(), work_dofs.end());
      std::sort(dofs.begin(), dofs.end());
      CPPUNIT_ASSERT(array_dofs == dofs);
    }
  }

  void testArrayDofIndices()
  {
    LOG_UNIT_TEST;
    for (int i = 1; i < 3; ++i)
    {
      testArrayDofIndicesWithType({i, LAGRANGE});
      testArrayDofIndicesWithType({i, HIERARCHIC});
      testArrayDofIndicesWithType({i, MONOMIAL});
      testArrayDofIndicesWithType({i, L2_LAGRANGE});
    }
  }

  // Builds a system of three like variables, lets \p setup change it,
  // and compares the block counts of its sparsity pattern with the
  // blocks found in the whole pattern.
  void checkBlockCounts(const FEType & type,
                        const ElemType elem_type,
                        const std::function<void(MeshBase &, System &)> & setup,
                        const bool refine = false)
  {
    constexpr unsigned int bs = 3;

    ReplicatedMesh mesh(*TestCommWorld);
    MeshTools::Generation::build_cube (mesh, 3, 3, 3, 0., 1., 0., 1., 0., 1., elem_type);

    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variables({"u", "v", "w"}, type);
    setup(mesh, sys);

#ifdef LIBMESH_ENABLE_AMR
    if (refine)
      {
        mesh.elem_ref(0).set_refinement_flag(Elem::REFINE);
        mesh.elem_ref(13).set_refinement_flag(Elem::REFINE);
        MeshRefinement(mesh).refine_elements();
      }
#else
    libmesh_ignore(refine);
#endif

    es.init();

    DofMap & dof_map = sys.get_dof_map();
    CPPUNIT_ASSERT_EQUAL(bs, dof_map.block_size());

    dof_map.clear_sparsity();
    dof_map.compute_sparsity(mesh);
    const SparsityPattern::Build & sp = *dof_map.get_sparsity_pattern();
    CPPUNIT_ASSERT_EQUAL(bs, sp.get_block_size());
    const std::vector<dof_id_type>
      block_n_nz = sp.get_block_n_nz(), block_n_oz = sp.get_block_n_oz();

    // The same pattern, with every entry kept
    dof_map.full_sparsity_pattern_needed();
    const auto full = dof_map.build_sparsity(mesh);
    const SparsityPattern::Graph & rows = full->get_sparsity_pattern();

    const dof_id_type first = dof_map.first_dof(), end = dof_map.end_dof();
    CPPUNIT_ASSERT_EQUAL(std::size_t(end - first), rows.size());

    // That pattern should be what every element, ours or not, couples
    std::vector<std::set<dof_id_type>> expected_rows(rows.size());
    std::vector<dof_id_type> dofs_i, dofs_j;
    for (const auto & elem : mesh.active_element_ptr_range())
      {
        // Two functors may couple the same elements, in different ways
        std::vector<std::pair<const Elem *, const CouplingMatrix *>> all_partners;
        for (auto * functor : as_range(dof_map.coupling_functors_begin(),
                                       dof_map.coupling_functors_end()))
          {
            GhostingFunctor::map_type partners;
            Elem * const * elem_ptr = &elem;
            (*functor)(MeshBase::const_element_iterator
                       (elem_ptr, elem_ptr+1, Predicates::NotNull<Elem * const *>()),
                       MeshBase::const_element_iterator
                       (elem_ptr+1, elem_ptr+1, Predicates::NotNull<Elem * const *>()),
                       DofObject::invalid_processor_id, partners);
            all_partners.insert(all_partners.end(), partners.begin(), partners.end());
          }
        for (const auto & [partner, functor_coupling] : all_partners)
          for (const auto vi : make_range(sys.n_vars()))
            for (const auto vj : make_range(sys.n_vars()))
              {
                if (functor_coupling && !(*functor_coupling)(vi,vj))
                  continue;
                dof_map.dof_indices(elem, dofs_i, vi);
                dof_map.dof_indices(partner, dofs_j, vj);
                for (const auto i : dofs_i)
                  if (i >= first && i < end)
                    expected_rows[i-first].insert(dofs_j.begin(), dofs_j.end());
              }
      }

    // Every processor has to ask this, however many rows it has
    const bool constrained = dof_map.n_constrained_dofs();

    for (const auto i : index_range(rows))
      {
        // Constraints can only add entries
        if (constrained)
          CPPUNIT_ASSERT(std::includes(rows[i].begin(), rows[i].end(),
                                       expected_rows[i].begin(), expected_rows[i].end()));
        else
          CPPUNIT_ASSERT(std::equal(rows[i].begin(), rows[i].end(),
                                    expected_rows[i].begin(), expected_rows[i].end()));
        CPPUNIT_ASSERT_EQUAL(dof_id_type(rows[i].size()),
                             full->get_n_nz()[i] + full->get_n_oz()[i]);
      }

    CPPUNIT_ASSERT_EQUAL(rows.size() / bs, block_n_nz.size());
    CPPUNIT_ASSERT_EQUAL(rows.size() / bs, block_n_oz.size());

    for (const auto b : index_range(block_n_nz))
      {
        std::set<dof_id_type> on, off;
        for (const auto i : make_range(b*bs, (b+1)*bs))
          for (const auto j : rows[i])
            (j >= first && j < end ? on : off).insert(j/bs);

        CPPUNIT_ASSERT_EQUAL(dof_id_type(on.size()), block_n_nz[b]);
        CPPUNIT_ASSERT_EQUAL(dof_id_type(off.size()), block_n_oz[b]);
      }
  }

  void testBlockCountsFullCoupling()
  {
    LOG_UNIT_TEST;
    checkBlockCounts({FIRST, LAGRANGE}, HEX8, [](MeshBase &, System &) {});
  }

  void testBlockCountsPartialCoupling()
  {
    LOG_UNIT_TEST;

    CouplingMatrix diagonal(3), one_way(3);
    for (const auto i : make_range(3u))
      {
        diagonal(i,i) = true;
        one_way(i,i) = true;
      }
    one_way(0,2) = true;

    for (CouplingMatrix * coupling : {&diagonal, &one_way})
      checkBlockCounts({FIRST, LAGRANGE}, HEX8, [coupling](MeshBase &, System & sys)
                       { sys.get_dof_map()._dof_coupling = coupling; });
  }

  // With several dofs on an object a block is not one node's variables
  void testBlockCountsOtherSpaces()
  {
    LOG_UNIT_TEST;

    CouplingMatrix diagonal(3);
    for (const auto i : make_range(3u))
      diagonal(i,i) = true;

    for (CouplingMatrix * coupling : {static_cast<CouplingMatrix *>(nullptr), &diagonal})
      {
        checkBlockCounts({THIRD, HIERARCHIC}, HEX27, [coupling](MeshBase &, System & sys)
                         { sys.get_dof_map()._dof_coupling = coupling; });
        checkBlockCounts({FIRST, MONOMIAL}, HEX8, [coupling](MeshBase &, System & sys)
                         {
                           sys.get_dof_map()._dof_coupling = coupling;
                           sys.get_dof_map().set_implicit_neighbor_dofs(true);
                         });
      }
  }

  void testBlockCountsCouplingFunctor()
  {
    LOG_UNIT_TEST;

    CouplingMatrix coupling(3);
    coupling(0,1) = true;
    std::unique_ptr<CoupleToFirstElem> functor;

    checkBlockCounts({FIRST, LAGRANGE}, HEX8, [&](MeshBase & mesh, System & sys)
                     {
                       functor = std::make_unique<CoupleToFirstElem>(mesh, coupling);
                       sys.get_dof_map().add_coupling_functor(*functor, /*to_mesh=*/false);
                     });

    // Where this functor and the system couple different variables of an
    // element, the library makes a temporary matrix for that element.
    CouplingMatrix system_coupling(3);
    system_coupling(0,0) = true;
    system_coupling(0,1) = true;
    std::vector<CouplingMatrix> couplings(2, system_coupling);
    couplings[0](0,2) = true;
    couplings[1](0,2) = true;
    couplings[1](1,0) = true;
    std::unique_ptr<CoupleWithinElem> within_elem;

    checkBlockCounts({FIRST, LAGRANGE}, HEX8, [&](MeshBase & mesh, System & sys)
                     {
                       sys.get_dof_map()._dof_coupling = &system_coupling;
                       within_elem = std::make_unique<CoupleWithinElem>(mesh, couplings);
                       sys.get_dof_map().add_coupling_functor(*within_elem, /*to_mesh=*/false);
                     });
  }

#ifdef LIBMESH_ENABLE_DIRICHLET
  void testBlockCountsDirichlet()
  {
    LOG_UNIT_TEST;
    checkBlockCounts({FIRST, LAGRANGE}, HEX8, [](MeshBase &, System & sys)
                     {
                       ZeroFunction<Number> zero;
                       sys.get_dof_map().add_dirichlet_boundary
                         (DirichletBoundary({0, 2}, {1}, zero));
                     });
  }
#endif

#ifdef LIBMESH_ENABLE_AMR
  void testBlockCountsHangingNodes()
  {
    LOG_UNIT_TEST;

    CouplingMatrix diagonal(3);
    for (const auto i : make_range(3u))
      diagonal(i,i) = true;

    for (CouplingMatrix * coupling : {static_cast<CouplingMatrix *>(nullptr), &diagonal})
      checkBlockCounts({FIRST, LAGRANGE}, HEX8, [coupling](MeshBase &, System & sys)
                       { sys.get_dof_map()._dof_coupling = coupling; },
                       /*refine=*/true);
  }
#endif

  // User code can only tell us how many entries it adds to each row
  void testBlockCountsExtraSparsity()
  {
    LOG_UNIT_TEST;

    ReplicatedMesh mesh(*TestCommWorld);
    MeshTools::Generation::build_cube (mesh, 6, 6, 6, 0., 1., 0., 1., 0., 1., HEX8);

    EquationSystems es(mesh);
    System & sys = es.add_system<System> ("SimpleSystem");
    sys.add_variables({"u", "v", "w"}, FIRST);
    es.init();

    DofMap & dof_map = sys.get_dof_map();
    dof_map.compute_sparsity(mesh);
    const std::vector<dof_id_type>
      n_nz = dof_map.get_sparsity_pattern()->get_block_n_nz(),
      n_oz = dof_map.get_sparsity_pattern()->get_block_n_oz();

    // Three blocks of rows: one gets an entry in two of its rows, one
    // gets dense rows, and one has its counts lowered.
    if (n_nz.size() < 3)
      return;

    dof_map.attach_extra_sparsity_function
      ([](SparsityPattern::Graph &, std::vector<dof_id_type> & nz,
          std::vector<dof_id_type> & oz, void * context)
       {
         const DofMap & dm = *static_cast<const DofMap *>(context);
         nz[0]++;
         nz[2]++;
         for (const auto i : make_range(3u, 6u))
           {
             nz[i] = dm.n_local_dofs();
             oz[i] = dm.n_dofs() - dm.n_local_dofs();
           }
         nz[6] = 0;
       }, &dof_map);
    dof_map.clear_sparsity();
    dof_map.compute_sparsity(mesh);

    const std::vector<dof_id_type>
      & new_n_nz = dof_map.get_sparsity_pattern()->get_block_n_nz(),
      & new_n_oz = dof_map.get_sparsity_pattern()->get_block_n_oz();
    const dof_id_type
      n_local_blocks = dof_map.n_local_dofs() / 3,
      n_blocks       = dof_map.n_dofs() / 3;

    CPPUNIT_ASSERT_EQUAL(std::min(n_nz[0] + 2, n_local_blocks), new_n_nz[0]);
    CPPUNIT_ASSERT_EQUAL(n_oz[0], new_n_oz[0]);
    CPPUNIT_ASSERT_EQUAL(n_local_blocks, new_n_nz[1]);
    CPPUNIT_ASSERT_EQUAL(n_blocks - n_local_blocks, new_n_oz[1]);
    CPPUNIT_ASSERT_EQUAL(n_nz[2], new_n_nz[2]);
    CPPUNIT_ASSERT_EQUAL(n_oz[2], new_n_oz[2]);
  }

};

CPPUNIT_TEST_SUITE_REGISTRATION( DofMapTest );
