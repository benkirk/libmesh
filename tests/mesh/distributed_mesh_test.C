// libmesh includes
#include <libmesh/distributed_mesh.h>
#include <libmesh/elem.h>
#include <libmesh/mapvector.h>
#include <libmesh/mesh_generation.h>
#include <libmesh/utility.h>

// cppunit includes
#include "test_comm.h"
#include "libmesh_cppunit.h"

// C++ includes
#include <map>
#include <regex>

using namespace libMesh;


class DistributedMeshTest : public CppUnit::TestCase {
public:
  LIBMESH_CPPUNIT_TEST_SUITE( DistributedMeshTest );

  CPPUNIT_TEST( testRemoteElemError );
  CPPUNIT_TEST( testCopyConstructorUnsynchedIdCounts );
  CPPUNIT_TEST( testMapvectorCompact );

  CPPUNIT_TEST_SUITE_END();

private:

  typedef mapvector<const int *, dof_id_type> MapVector;
  typedef std::map<dof_id_type, const int *> Reference;

  void assertSame(const MapVector & mv, const Reference & reference)
  {
    CPPUNIT_ASSERT_EQUAL(reference.size(), mv.size());

    auto it = mv.begin();
    for (const auto & [index, value] : reference)
      {
        CPPUNIT_ASSERT_EQUAL(index, it.index());
        CPPUNIT_ASSERT(value == *it);
        CPPUNIT_ASSERT(value == mv[index]);
        ++it;
      }
    CPPUNIT_ASSERT(it == mv.end());
  }

public:
  void setUp()
  {}

  void tearDown()
  {}

  void testRemoteElemError()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);

    // Build enough elements to be sure some will be remote on 2
    // processors
    MeshTools::Generation::build_line(mesh, 10, EDGE2);

#ifdef LIBMESH_ENABLE_EXCEPTIONS
    if (mesh.n_processors() > 1)
      {
        // We only expect a throw if we can get to a remote_elem to
        // throw from, which can't happen if we're on 11+ procs
        bool threw_expected_error = true;
        try
        {
          for (const auto & elem : mesh.element_ptr_range())
            {
              threw_expected_error = false;
              for (const Elem * neigh : elem->neighbor_ptr_range())
                if (neigh && neigh->n_sides() != 2) // this should throw if not 2
                  CPPUNIT_ASSERT(false);
            }
        }
        catch (libMesh::LogicError & e)
        {
          std::regex msg_regex("merely a shim");
          CPPUNIT_ASSERT(std::regex_search(e.what(), msg_regex));
          threw_expected_error = true;
        }

        CPPUNIT_ASSERT(threw_expected_error);
      }
#endif // LIBMESH_ENABLE_EXCEPTIONS
  }

  void testCopyConstructorUnsynchedIdCounts()
  {
    LOG_UNIT_TEST;

    DistributedMesh mesh(*TestCommWorld);
    MeshTools::Generation::build_line(mesh, 10, EDGE2);

    CPPUNIT_ASSERT(mesh.preparation().has_synched_id_counts);

    mesh.unset_has_synched_id_counts();
    CPPUNIT_ASSERT(!mesh.preparation().has_synched_id_counts);

    DistributedMesh mesh_copy(mesh);
    CPPUNIT_ASSERT(!mesh_copy.preparation().has_synched_id_counts);
  }

  void testMapvectorCompact()
  {
    LOG_UNIT_TEST;

    const int values[2] = {};
    MapVector mv;
    Reference reference;

    // Fill out of order, across several blocks of memory
    const dof_id_type n = 1009;
    for (dof_id_type i = 0; i != n; ++i)
      {
        const dof_id_type index = (i * 611) % n;
        mv[index] = reference[index] = &values[i % 2];
      }
    assertSame(mv, reference);

    mv.compact();
    assertSame(mv, reference);

    // Reuse what we erase
    for (dof_id_type i = 0; i < n; i += 3)
      {
        mv.erase(i);
        reference.erase(i);
      }
    for (dof_id_type i = 0; i < n; i += 2)
      mv[n+i] = reference[n+i] = &values[1];
    assertSame(mv, reference);

    // A copy is independent of the original
    MapVector copy(mv);
    mv.clear();
    mv.compact();
    CPPUNIT_ASSERT(mv.empty());
    assertSame(copy, reference);

    mv[7] = &values[0];
    CPPUNIT_ASSERT_EQUAL(std::size_t(1), mv.size());

    // Both sides of a move are usable
    MapVector moved(std::move(copy));
    copy.clear();
    copy[3] = &values[0];
    assertSame(moved, reference);
    mv = std::move(moved);
    mv.compact();
    assertSame(mv, reference);
  }
};

CPPUNIT_TEST_SUITE_REGISTRATION( DistributedMeshTest );
