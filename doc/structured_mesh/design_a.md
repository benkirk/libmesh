# Deliverable A: structure over stored objects

Every cell and vertex remains a stored `Elem` or `Node`. The new classes add
knowledge of structure on top. Nothing in `Elem`, `Node`, `DofObject` or the
mesh iterators changes.

## Why an overlay

The library assumes stored objects in ways a proxy cannot satisfy today:

- element iterators return a reference to a stored pointer
  (`Elem * const &`, `include/mesh/mesh_base.h:2717`);
- `StoredRange` copies every pointer (`include/geom/stored_range.h:254`);
- `Elem` reaches its nodes through `Node ** _nodes`
  (`include/geom/elem.h:2394`), inline and non-virtual;
- `DofMap` and the partitioner write dof numbers and processor ids onto each
  object;
- `BoundaryInfo` is keyed by pointer (`include/mesh/boundary_info.h:1013`).

The consumers that matter (`MeshRefinement`, `Partitioner`,
`EquationSystems`, `BoundaryInfo`, `GhostingFunctor`) take `MeshBase &`, so a
subclass of an existing mesh class works with all of them at once.

## Layer 1: index space

`StructuredBlock` has no mesh dependency. It holds:

- cell extents `(ni,nj,nk)` (`nk = 0` in 2-D) and the element type:
  `QUAD4`, `QUAD9`, `HEX8` or `HEX27`;
- maps between (i,j,k) and a linear index, for cells and for nodes, including
  the mid-edge, mid-face and center nodes of the quadratic types;
- neighbor of a cell across a side, by formula;
- for each of the six faces, the map from face (i,j) to block (i,j,k);
- its place in the block tree: parent block, level, and nested block if any.

The node numbering generalizes the private helper
`MeshTools::Generation::Private::idx()` (`src/mesh/mesh_generation.C:82`).

Geometry is one of:

- **tensor product:** three 1-D coordinate arrays;
- **curvilinear:** stored coordinates per node.

## Layer 2: faces and patches

Each face of a block is tiled by patches. A patch is an (i,j) subset of the
face with one of three kinds.

- **Abutting.** The patch coincides with a patch of another block (or of the
  same block, for an O-grid). It stores the other block, face and range, and
  an index-orientation transform. A patch may cover part of a face, so faces
  need not match 1:1. Nodes are point-matched: coincident (block,i,j,k) are
  unified with a union-find and become one `Node`. For the quadratic types
  the mid-edge and mid-face nodes are unified too.
- **Physical.** The patch is a domain boundary and carries boundary ids.
- **Overset.** See [overset.md](overset.md).

When a grid file gives no connectivity, abutments are deduced by matching
face node coordinates within a tolerance.

### Boundary ids per face cell

A physical face stores one `boundary_id_type` per face cell, in a dense
array. Any subset of a face can therefore differ: a split at `i = const`, a
rectangle, or a checkerboard.

- `set_boundary_id(block, face, id)`: the whole face.
- `set_boundary_id(block, face, ij_range, id)`: a rectangle.
- `set_boundary_ids(block, face, functor(i,j))`: any pattern.

Later calls override earlier ones. Default ids on a single-block
`CartesianMesh` match `MeshTools::Generation::build_cube`. The array is
applied to `BoundaryInfo` per element side, so clients read ordinary side
ids, and children inherit them through refinement.

## Layer 3: mesh classes

`CartesianMesh`, `BlockStructuredMesh` and `CompositeMesh` derive from
`DistributedMesh`. That keeps `MeshCommunication`, which takes
`DistributedMesh &` (`include/mesh/mesh_communication.h:104`), and every
caller that takes `UnstructuredMesh &`, working unchanged.

All three implement one abstract `StructuredInterface`:

- `n_blocks()`, `block(b)`, `active_blocks()`;
- `elem_id(b,i,j,k)`, `node_id(b,i,j,k)`, and pointer forms
  `elem_ptr(b,i,j,k)`, `node_ptr(b,i,j,k)`;
- `ijk(const Elem &)`, `ijk(const Node &)`, each returning block and indices;
- ranges of cells or nodes along one index direction (grid lines);
- `block_is_uniform(b)`: true when no element of the active block carries
  element refinement.

New code keys by id where the library allows it, and the tables from (i,j,k)
to pointers are private. Both rules keep deliverable B open.

### How structure survives the library

- Each element carries two extra integers, its block and its linear cell
  index in that block, through `MeshBase::add_elem_integers`
  (`include/mesh/mesh_base.h:1073`). Nodes carry the same through
  `add_node_integers` (`include/mesh/mesh_base.h:1195`).
- Extra integers travel with objects in parallel communication, survive
  renumbering, and are copied to children on refinement
  (`src/geom/elem_refinement.C:124`).
- The reverse table, (i,j,k) to pointer, is one flat vector per block,
  rebuilt in `prepare_for_use` and null for remote cells.

## Refinement

Both modes use the existing hierarchical machinery in `MeshRefinement`, so
parent and child links, hanging-node constraints, projection and coarsening
are the library's own.

### Block refinement

`refine_block(b)` flags every active element of block `b` and refines. The
result is recorded as a **nested block**:

- extents are doubled in each direction;
- a child's fine (i,j,k) is twice its parent's plus the offset of its child
  number, fixed per element type;
- the child's extra integers are rewritten to the nested block and its fine
  index;
- the nested block is the active block; its parent remains as an inactive
  ancestor in the block tree.

Because the nested block is itself a `StructuredBlock`, everything in
`StructuredInterface` works on it: (i,j,k) access, grid lines, neighbor by
formula, and the structured partitioner. Nesting repeats to any depth.

- `MeshRefinement::uniformly_refine` on a structured mesh is block refinement
  of every active block.
- `coarsen_block(b)` removes a nested block and reactivates its parent.
- Where adjacent blocks sit at different levels, the interface has hanging
  nodes, constrained by the existing AMR constraints. Abutting patches record
  the level ratio. `MeshRefinement::face_level_mismatch_limit()`
  (`include/mesh/mesh_refinement.h:429`) applies as for any mesh; with a limit
  of one, block refinement propagates to neighbors as needed.
- To refine part of a block, split it first: `split_block(b, direction,
  index)` replaces one block by two that abut on a full face.

### Element refinement

Any element of any active block, at any nesting depth, may be refined
individually through the usual flags. Such a block reports
`block_is_uniform(b) == false`:

- the (i,j,k) of an element-refined cell names its ancestor in the block;
- structured algorithms skip the block and the generic path is used;
- coarsening the elements back restores `block_is_uniform(b)`.

Block refinement of a block that carries element refinement is refused;
coarsen the elements first.

## Overrides that deliver the payoffs

- **Neighbors.** `find_neighbors()` sets neighbors by formula for the cells
  of uniform blocks, within a block and across abutting patches. Element
  children and unstructured regions use the existing
  `UnstructuredMesh::find_neighbors` logic
  (`include/mesh/unstructured_mesh.h:296`), which is split so its
  child-neighbor pass can be called on its own.
- **Partitioning.** `StructuredPartitioner` derives from `Partitioner` and
  bisects recursively in index space, so each processor owns (i,j,k) boxes
  of the active blocks. It is the default partitioner for these classes.
- **Numbering.** Ids follow (i,j,k) order, so node-major dof numbering is
  banded and predictable by formula on uniform blocks.
- **Distributed construction.** Partition first, then let each processor
  build only its boxes and their ghost layer. No processor ever holds the
  whole mesh.
- **Assembly.** Driven by profiling a client application. The first
  candidate is an O(1) `has_affine_map()`, `volume()` and `hmin()` for
  tensor-product cells; `Hex8::has_affine_map` recomputes from the points on
  every call (`src/geom/cell_hex8.C:121`).

## Grid I/O

`Plot3DIO` derives from `MeshInput<MeshBase>` and reads and writes
multi-block grids: ASCII, C binary and Fortran unformatted; single and double
precision; with or without iblank. plot3d carries no boundary conditions, so
physical patches get default ids, one per block face, to be overridden with
the calls above.

## CompositeMesh

A `CompositeMesh` is one `DistributedMesh` holding several regions: block
trees and unstructured regions.

- Regions that meet conformingly share `Node`s. They are joined with the
  existing stitching code (`UnstructuredMesh::stitch_meshes`,
  `include/mesh/unstructured_mesh.h:229`).
- Elements of unstructured regions carry an invalid block number, and
  `ijk()` reports that they have none.
- Regions that overlap are coupled by overset patches.
- Partitioning uses the structured partitioner on block trees and the
  mesh's ordinary partitioner on unstructured regions, balanced by cell
  count.

## Verification

Unit tests are CppUnit, in `tests/mesh/`, run in serial and on 2, 4 and 7
processors.

- `CartesianMesh` equals `build_cube` on the same extents: coordinates,
  neighbors and boundary ids.
- (i,j,k), id and pointer round trips, before and after block refinement,
  element refinement and redistribution.
- Neighbors by formula equal those from `UnstructuredMesh::find_neighbors`.
- A face split at `i = const` and a checkerboard face read back through
  `BoundaryInfo::boundary_ids`, and survive refinement and redistribution.
- Block interfaces: the node count equals the unified count, and a Laplace
  solve across a rotated interface and across a partial-face interface
  reproduces a linear solution exactly.
- Block refinement: a nested block equals a block built directly at the fine
  extents (coordinates for tensor product, topology for all); two levels of
  nesting; adjacent blocks at different levels reproduce a linear solution
  exactly through the hanging-node constraints; `coarsen_block` restores the
  parent.
- Element refinement inside a nested block: `block_is_uniform` flips and
  returns, and the solve matches the same mesh built unstructured.
- plot3d write then read round trip, in each format.
- `CompositeMesh`: a structured block joined to an unstructured region,
  refined and in parallel, matches the same mesh built unstructured.
