#include <libmesh/equation_systems.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/dof_map.h>
#include <libmesh/elem.h>
#include <libmesh/default_coupling.h>
#include <libmesh/point_neighbor_coupling.h>
#include <libmesh/boundary_info.h>
#include <libmesh/ghost_point_neighbors.h>
#include <libmesh/mesh_refinement.h>
#include <libmesh/periodic_boundaries.h>
#include <libmesh/periodic_boundary.h>
#include <libmesh/replicated_mesh.h>

#include "test_comm.h"
#include "libmesh_cppunit.h"


using namespace libMesh;



Number cubic_point_neighbor_coupling_test (const Point& p,
                                           const Parameters&,
                                           const std::string&,
                                           const std::string&)
{
  const Real & x = p(0);
  const Real & y = LIBMESH_DIM > 1 ? p(1) : 0;
  const Real & z = LIBMESH_DIM > 2 ? p(2) : 0;

  return x*(1-x)*(1-x) + x*x*(1-y) + x*(1-y)*(1-z) + y*(1-y)*z + z*(1-z)*(1-z);
}



class PointNeighborCouplingTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( PointNeighborCouplingTest );

  CPPUNIT_TEST( testCouplingOnEdge3 );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testCouplingOnQuad9 );
  CPPUNIT_TEST( testCouplingOnTri6 );
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testCouplingOnHex27 );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

public:
  void setUp()
  {}

  void tearDown()
  {}

  void testCoupling(const ElemType elem_type)
  {
    Mesh mesh(*TestCommWorld);

    EquationSystems es(mesh);
    System &sys = es.add_system<System> ("SimpleSystem");
    sys.add_variable("u", THIRD, HIERARCHIC);

    // Remove the default DoF ghosting functors
    sys.get_dof_map().remove_coupling_functor
      (sys.get_dof_map().default_coupling());
    sys.get_dof_map().remove_algebraic_ghosting_functor
      (sys.get_dof_map().default_algebraic_ghosting());

    // Create a replacement functor
    PointNeighborCoupling point_neighbor_coupling;

    // This just re-sets the default; real users may want a real
    // coupling matrix instead.
    point_neighbor_coupling.set_dof_coupling(nullptr);

    point_neighbor_coupling.set_n_levels(3);

    sys.get_dof_map().add_algebraic_ghosting_functor
      (point_neighbor_coupling);

    const unsigned int n_elem_per_side = 5;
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
    sys.project_solution(cubic_point_neighbor_coupling_test, nullptr, es.parameters);

    for (const auto & elem : mesh.active_local_element_ptr_range())
      for (unsigned int s1=0; s1 != elem->n_neighbors(); ++s1)
        {
          const Elem * n1 = elem->neighbor_ptr(s1);
          if (!n1)
            continue;

          libmesh_assert(sys.get_dof_map().is_evaluable(*n1, 0));

          // Let's speed up this test by only checking the ghosted
          // elements which are most likely to break.
          if (n1->processor_id() == mesh.processor_id())
            continue;

          for (unsigned int s2=0; s2 != elem->n_neighbors(); ++s2)
            {
              const Elem * n2 = elem->neighbor_ptr(s2);
              if (!n2 ||
                  n2->processor_id() == mesh.processor_id())
                continue;

              libmesh_assert(sys.get_dof_map().is_evaluable(*n2, 0));

              for (unsigned int s3=0; s3 != elem->n_neighbors(); ++s3)
                {
                  const Elem * n3 = elem->neighbor_ptr(s3);
                  if (!n3 ||
                      n3->processor_id() == mesh.processor_id())
                    continue;

                  libmesh_assert(sys.get_dof_map().is_evaluable(*n3, 0));

                  Point p = n3->vertex_average();

                  LIBMESH_ASSERT_NUMBERS_EQUAL(sys.point_value(0,p,n3),
                                              cubic_point_neighbor_coupling_test(p,es.parameters,"",""),
                                              TOLERANCE*TOLERANCE);
                }
            }
        }
  }



  void testCouplingOnEdge3() { LOG_UNIT_TEST; testCoupling(EDGE3); }
  void testCouplingOnQuad9() { LOG_UNIT_TEST; testCoupling(QUAD9); }
  void testCouplingOnTri6()  { LOG_UNIT_TEST; testCoupling(TRI6); }
  void testCouplingOnHex27() { LOG_UNIT_TEST; testCoupling(HEX27); }

};

CPPUNIT_TEST_SUITE_REGISTRATION( PointNeighborCouplingTest );



// Checks that GhostPointNeighbors finds the same elements when it is
// told that it has been given all of a processor's elements.
class GhostPointNeighborsTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( GhostPointNeighborsTest );

  CPPUNIT_TEST( testEntirePartEdge3 );
#if LIBMESH_DIM > 1
  CPPUNIT_TEST( testEntirePartQuad4 );
  CPPUNIT_TEST( testEntirePartTri6 );
  CPPUNIT_TEST( testEntirePartMixedDim );
#ifdef LIBMESH_ENABLE_AMR
  CPPUNIT_TEST( testEntirePartRefined );
#endif
#ifdef LIBMESH_ENABLE_PERIODIC
  CPPUNIT_TEST( testEntirePartPeriodic );
#endif
#endif
#if LIBMESH_DIM > 2
  CPPUNIT_TEST( testEntirePartHex8 );
  CPPUNIT_TEST( testEntirePartHex27 );
  CPPUNIT_TEST( testEntirePartTet4 );
  CPPUNIT_TEST( testEntirePartPrism6 );
#endif

  CPPUNIT_TEST_SUITE_END();

private:

  // More parts than one so that there is something to ghost, whatever
  // the number of processors.
  static constexpr processor_id_type n_parts = 8;

  void build(UnstructuredMesh & mesh, ElemType elem_type);

  // Gives every element to one of n_parts blocks, some of which touch
  // only at an edge or a corner, or else to a scattered part.
  void assign_parts(MeshBase & mesh, bool blocks);

  // Returns the number of elements ghosted for all the parts
  std::size_t check_parts(MeshBase & mesh, GhostPointNeighbors & ghosting);

  void check_both_partitionings(MeshBase & mesh, GhostPointNeighbors & ghosting);

  void testEntirePart(ElemType elem_type);

public:

  void testEntirePartEdge3()  { LOG_UNIT_TEST; testEntirePart(EDGE3); }
  void testEntirePartQuad4()  { LOG_UNIT_TEST; testEntirePart(QUAD4); }
  void testEntirePartTri6()   { LOG_UNIT_TEST; testEntirePart(TRI6); }
  void testEntirePartHex8()   { LOG_UNIT_TEST; testEntirePart(HEX8); }
  void testEntirePartHex27()  { LOG_UNIT_TEST; testEntirePart(HEX27); }
  void testEntirePartTet4()   { LOG_UNIT_TEST; testEntirePart(TET4); }
  void testEntirePartPrism6() { LOG_UNIT_TEST; testEntirePart(PRISM6); }

  void testEntirePartMixedDim();
#ifdef LIBMESH_ENABLE_AMR
  void testEntirePartRefined();
#endif
#ifdef LIBMESH_ENABLE_PERIODIC
  void testEntirePartPeriodic();
#endif
};



void GhostPointNeighborsTest::build(UnstructuredMesh & mesh, ElemType elem_type)
{
  const unsigned int dim = Elem::build(elem_type)->dim();
  const unsigned int n = 6;
  MeshTools::Generation::build_cube (mesh,
                                     n, dim > 1 ? n : 0, dim > 2 ? n : 0,
                                     0., 1., 0., dim > 1, 0., dim > 2,
                                     elem_type);
}



void GhostPointNeighborsTest::assign_parts(MeshBase & mesh, bool blocks)
{
  for (Elem * elem : mesh.element_ptr_range())
    {
      const Point c = elem->vertex_average();
      processor_id_type part = 0;
      if (blocks)
        for (const auto d : make_range(LIBMESH_DIM))
          part += (c(d) > 0.5) << d;
      else
        part = (elem->id() * 5 + elem->id() / 7) % n_parts;
      elem->processor_id() = part;
    }
}



std::size_t GhostPointNeighborsTest::check_parts(MeshBase & mesh,
                                                 GhostPointNeighbors & ghosting)
{
  std::size_t n_ghosted = 0;

  for (const auto p : make_range(n_parts))
    {
      GhostingFunctor::map_type expected, found;
      ghosting(mesh.active_pid_elements_begin(p),
               mesh.active_pid_elements_end(p), p, expected);
      ghosting.ghost_entire_part(mesh.active_pid_elements_begin(p),
                                 mesh.active_pid_elements_end(p), p, found);
      CPPUNIT_ASSERT(expected == found);
      n_ghosted += expected.size();
    }

  return n_ghosted;
}



void GhostPointNeighborsTest::check_both_partitionings(MeshBase & mesh,
                                                       GhostPointNeighbors & ghosting)
{
  for (const bool blocks : {true, false})
    {
      this->assign_parts(mesh, blocks);
      CPPUNIT_ASSERT(this->check_parts(mesh, ghosting) > 0);
    }
}



void GhostPointNeighborsTest::testEntirePart(ElemType elem_type)
{
  ReplicatedMesh mesh(*TestCommWorld);
  this->build(mesh, elem_type);
  GhostPointNeighbors ghosting(mesh);
  this->check_both_partitionings(mesh, ghosting);
}



void GhostPointNeighborsTest::testEntirePartMixedDim()
{
  LOG_UNIT_TEST;

  ReplicatedMesh mesh(*TestCommWorld);
  this->build(mesh, QUAD4);

  // An edge between two vertices of one quad, along no side of it
  const Elem & quad = mesh.elem_ref(0);
  auto edge = Elem::build(EDGE2);
  edge->set_node(0, mesh.node_ptr(quad.node_id(0)));
  edge->set_node(1, mesh.node_ptr(quad.node_id(2)));
  mesh.add_elem(std::move(edge));
  mesh.prepare_for_use();

  GhostPointNeighbors ghosting(mesh);
  this->check_both_partitionings(mesh, ghosting);
}



#ifdef LIBMESH_ENABLE_AMR
void GhostPointNeighborsTest::testEntirePartRefined()
{
  LOG_UNIT_TEST;

  for (const ElemType elem_type : {QUAD4, TRI3
#if LIBMESH_DIM > 2
                                   , HEX8, TET4
#endif
       })
    {
      ReplicatedMesh mesh(*TestCommWorld);
      this->build(mesh, elem_type);

      MeshRefinement refinement(mesh);
      for (Elem * elem : mesh.active_element_ptr_range())
        if (elem->vertex_average()(0) < 0.4)
          elem->set_refinement_flag(Elem::REFINE);
      refinement.refine_elements();
      CPPUNIT_ASSERT(mesh.n_active_elem() < mesh.n_elem());

      GhostPointNeighbors ghosting(mesh);
      this->check_both_partitionings(mesh, ghosting);
    }
}
#endif



#ifdef LIBMESH_ENABLE_PERIODIC
void GhostPointNeighborsTest::testEntirePartPeriodic()
{
  LOG_UNIT_TEST;

  ReplicatedMesh mesh(*TestCommWorld);
  this->build(mesh, QUAD4);

  // A point locator covers the elements of the processors there are,
  // and we may be about to use more parts than that
  mesh.sub_point_locator();
  this->assign_parts(mesh, /*blocks=*/true);

  GhostPointNeighbors not_periodic(mesh);
  const std::size_t n_not_periodic = this->check_parts(mesh, not_periodic);

  // build_square() numbers the left side 3 and the right side 1
  PeriodicBoundary left_to_right(RealVectorValue(1., 0., 0.));
  left_to_right.myboundary = 3;
  left_to_right.pairedboundary = 1;
  PeriodicBoundaries periodic_bcs;
  periodic_bcs.emplace(left_to_right.myboundary, left_to_right.clone());
  periodic_bcs.emplace(left_to_right.pairedboundary,
                       left_to_right.clone(PeriodicBoundaryBase::INVERSE));

  GhostPointNeighbors periodic(mesh);
  periodic.set_periodic_boundaries(&periodic_bcs);
  periodic.mesh_reinit();
  CPPUNIT_ASSERT(this->check_parts(mesh, periodic) > n_not_periodic);
}
#endif

CPPUNIT_TEST_SUITE_REGISTRATION( GhostPointNeighborsTest );
