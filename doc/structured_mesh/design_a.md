# Deliverable A: structure over stored objects

Every cell and vertex is a stored `Elem` or `Node`. The new classes add
structure on top; `Elem`, `Node`, `DofObject` and the iterators are untouched.

## Why an overlay

The library assumes stored objects in ways a proxy cannot satisfy:

- element iterators return a reference to a stored pointer
  (`Elem * const &`, `include/mesh/mesh_base.h:2717`);
- `StoredRange` holds a vector of pointers
  (`include/geom/stored_range.h:254`), and `MeshBase` caches such ranges for
  threading (`include/mesh/mesh_base.h:1943`);
- `Elem` reaches its nodes through `Node ** _nodes`
  (`include/geom/elem.h:2394`), inline and non-virtual;
- `DofMap` and the partitioner write dof numbers and processor ids onto each
  object;
- `BoundaryInfo` is keyed by pointer (`include/mesh/boundary_info.h:1013`).

`MeshRefinement`, `Partitioner`, `EquationSystems`, `BoundaryInfo` and
`GhostingFunctor` take `MeshBase &`, so a subclass of an existing mesh class
works with all of them at once.

## Layer 1: index space

`StructuredBlock` has no mesh dependency. It holds:

- cell extents `(ni,nj,nk)` (`nk = 0` in 2-D) and the element type:
  `QUAD4`, `QUAD9`, `HEX8` or `HEX27`;
- maps between (i,j,k) and a linear index, for cells and for nodes, including
  the mid-edge, mid-face and center nodes of the quadratic types;
- neighbor of a cell across a side, by formula;
- for each of the six faces, the map from face (i,j) to block (i,j,k);
- its place in the block tree: parent, level, and nested block if any.

The node numbering generalizes the private helper
`MeshTools::Generation::Private::idx()` (`src/mesh/mesh_generation.C:82`).

Geometry is **tensor product** (one spacing per direction) or
**curvilinear** (stored coordinates per node).

### Tensor-product spacing

`Spacing` is an abstract 1-D distribution of cells along one direction:
`n_cells()`, `coordinate(i)`, `width(i)`, `locate(x)` (the cell containing
`x`) and `is_uniform()`. A tensor-product block holds one per direction, and
algorithms ask the spacing, never an array.

- `UniformSpacing`: a minimum, a maximum and a cell count. It stores no
  array; `coordinate(i)` is the formula of `build_cube`
  (`src/mesh/mesh_generation.C:572`), `width` is one number and `locate` is
  one division.
- `TabulatedSpacing`: a strictly increasing coordinate array, for clustering.
  `locate` is a bisection.

The interface is open to other analytic spacings, such as geometric growth.

A block shares its spacings: one object may serve several directions, as
when a single array clusters toward the origin in each. The array and
anything derived from it are then held once, and `StructuredBlock` reports
the sharing through `same_spacing(d1, d2)`.

| Directions tabulated | Cell geometry | Stored |
|---|---|---|
| none | all cells congruent: one size, one Jacobian per block | nothing |
| some | varies only along the tabulated directions | those arrays |
| all | varies along every direction | one array per distinct spacing |

- `StructuredBlock::spacing(d)` returns the spacing of direction `d`, and
  `cells_are_congruent()` is true when every direction is uniform. Uniform
  here describes spacing; `block_is_uniform(b)` below describes refinement.
- Mid-edge, mid-face and center nodes of the quadratic types sit at cell
  midpoints in each direction.
- Block refinement asks each spacing for its refinement: uniform stays
  uniform, and a tabulated spacing gains its cell midpoints.

## Layer 2: faces and patches

Each face of a block is tiled by patches. A patch is an (i,j) subset of the
face with one of three kinds.

- **Abutting.** The patch coincides with a patch of another block (or of the
  same block, for an O-grid). It stores the other block, face and range, and
  an index-orientation transform. A patch may cover part of a face, so faces
  need not match 1:1. Nodes are point-matched: coincident (block,i,j,k) are
  unified with a union-find and become one `Node`, mid-edge and mid-face
  nodes of the quadratic types included.
- **Physical.** The patch is a domain boundary and carries boundary ids.
- **Overset.** See [overset.md](overset.md).

A periodic pair of faces is two physical patches whose ids are given to the
library's periodic boundaries (`MeshBase::add_periodic_boundaries`,
`include/mesh/mesh_base.h:2154`). It is not a patch kind.

Without connectivity in the grid file, abutments are deduced by matching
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
ids and children inherit them.

## Layer 3: mesh classes

`CartesianMesh`, `BlockStructuredMesh` and `CompositeMesh` derive from
`DistributedMesh`, so `MeshCommunication`, which takes `DistributedMesh &`
(`include/mesh/mesh_communication.h:104`), and every caller of
`UnstructuredMesh &` work unchanged.

All three implement one abstract `StructuredInterface`:

- `n_blocks()`, `block(b)`, `active_blocks()`;
- `elem_id(b,i,j,k)`, `node_id(b,i,j,k)`, and pointer forms
  `elem_ptr(b,i,j,k)`, `node_ptr(b,i,j,k)`;
- `ijk(const Elem &)`, `ijk(const Node &)`: block and indices;
- ranges of cells or nodes along one index direction (grid lines);
- `block_is_uniform(b)`: true when no element of the active block carries
  element refinement.

New code keys by id where the library allows, and the (i,j,k)-to-pointer
tables are private. Both rules keep deliverable B open.

### How structure survives the library

- Each element carries two extra integers, its block and its linear cell
  index in that block, through `MeshBase::add_elem_integers`
  (`include/mesh/mesh_base.h:1073`). Nodes carry the same through
  `add_node_integers` (`include/mesh/mesh_base.h:1195`).
- Extra integers travel with objects in parallel communication, survive
  renumbering, and are copied to children on refinement
  (`src/geom/elem_refinement.C:124`).
- The reverse table, (i,j,k) to pointer, is one flat vector per block, null
  for remote cells. It is rebuilt in the overrides of
  `renumber_nodes_and_elements`, `redistribute` and
  `update_post_partitioning`, the virtuals through which
  `complete_preparation()` renumbers and moves objects.
- The classes keep `MeshBase::Preparation`
  (`include/mesh/mesh_base.h:2184`) accurate, so `complete_preparation()`
  redoes only what a change invalidated. Editing a boundary id array unsets
  `has_boundary_id_sets`; a block operation unsets the neighbor and
  partition flags; each override sets its own flag when it finishes.

## Refinement

Both modes use `MeshRefinement`, so parent and child links, hanging-node
constraints, projection and coarsening are the library's own.

### Block refinement

`refine_block(b)` flags every active element of block `b` and refines. The
result is recorded as a **nested block**:

- extents are doubled in each direction;
- a child's fine (i,j,k) is twice its parent's plus the offset of its child
  number, fixed per element type;
- the child's extra integers name the nested block and its fine index;
- the nested block is the active block; its parent remains as an inactive
  ancestor in the block tree.

A nested block is a full `StructuredBlock`, and may itself be refined.

- `MeshRefinement::uniformly_refine` on a structured mesh is block refinement
  of every active block. Refinement ends in `prepare_for_use()`, and the
  `find_neighbors()` override records a nested block for every block whose
  active elements all sit one level down.
- `coarsen_block(b)` removes a nested block and reactivates its parent.
- Adjacent blocks at different levels meet in hanging nodes, constrained by
  the library's AMR constraints. Abutting patches record the level ratio.
  `MeshRefinement::face_level_mismatch_limit()`
  (`include/mesh/mesh_refinement.h:429`) applies; with a limit of one, block
  refinement propagates to neighbors as needed.
- To refine part of a block, split it first: `split_block(b, direction,
  index)` replaces one block by two that abut on a full face.

### Element refinement

Any element of any active block, at any nesting depth, may be refined
through the usual flags. Such a block reports `block_is_uniform(b) == false`:

- the (i,j,k) of an element-refined cell names its ancestor in the block;
- structured algorithms skip the block and the generic path is used;
- coarsening the elements back restores `block_is_uniform(b)`;
- block refinement of the block is refused until then.

## Overrides that deliver the payoffs

- **Neighbors.** `find_neighbors()` sets neighbors by formula for the cells
  of uniform blocks, within a block and across abutting patches, and honors
  the four flags of the base declaration
  (`include/mesh/unstructured_mesh.h:296`). Element children and
  unstructured regions use the `UnstructuredMesh` logic, which is split so
  its child-neighbor pass can be called on its own.
- **Partitioning.** `StructuredPartitioner` derives from `Partitioner` and
  bisects recursively in index space, so each processor owns (i,j,k) boxes
  of the active blocks. It is the default partitioner for these classes, and
  it reports `partitions_from_scratch()`
  (`include/partitioning/partitioner.h:243`).
- **Numbering.** Ids follow (i,j,k) order, so node-major dof numbering is
  banded and predictable by formula on uniform blocks.
- **Distributed construction.** Each processor builds only its own boxes.
- **Assembly.** Driven by profiling. The first candidate is an O(1)
  `has_affine_map()`, `volume()` and `hmin()` for tensor-product cells, from
  the widths of the three spacings; `Hex8::has_affine_map` compares points
  on every call (`src/geom/cell_hex8.C:95`). Where `cells_are_congruent()`
  holds, the three are constants of the block.
- **Point location.** A point in a tensor-product block is found with one
  `Spacing::locate` per direction.

## Grid I/O

`Plot3DIO` derives from `MeshInput<MeshBase>` and reads and writes
multi-block grids: ASCII, C binary and Fortran unformatted; single and double
precision; with or without iblank. plot3d carries no boundary conditions, so
physical patches get default ids, one per block face.

## CompositeMesh

A `CompositeMesh` is one `DistributedMesh` holding several regions: block
trees and unstructured regions.

- Regions that meet conformingly share `Node`s, joined by
  `UnstructuredMesh::stitch_meshes` (`include/mesh/unstructured_mesh.h:229`).
- Elements of unstructured regions carry an invalid block number, and
  `ijk()` reports that they have none.
- Regions that overlap are coupled by overset patches.
- Partitioning uses the structured partitioner on block trees and the
  ordinary partitioner on unstructured regions, balanced by cell count.

## Verification

CppUnit tests in `tests/mesh/`, run on 1, 2, 4 and 7 processors.

- `CartesianMesh` equals `build_cube`: coordinates, neighbors, boundary ids.
- Spacing: with none, one and all directions tabulated, node coordinates
  equal the tensor product of the spacings; a `TabulatedSpacing` holding
  evenly spaced points agrees with the `UniformSpacing` in `coordinate`,
  `width` and `locate`; `cells_are_congruent()` holds only with none; one
  array given for every direction is held once.
- (i,j,k), id and pointer round trips, before and after block refinement,
  element refinement and redistribution.
- Neighbors by formula equal those from `UnstructuredMesh::find_neighbors`.
- A split face and a checkerboard face read back through `BoundaryInfo`,
  and survive refinement and redistribution.
- Block interfaces: the node count equals the unified count, and a Laplace
  solve across a rotated and a partial-face interface is exact for a linear
  solution.
- Block refinement: a nested block equals a block built at the fine extents;
  two levels of nesting; adjacent blocks at different levels reproduce a
  linear solution exactly; `coarsen_block` restores the parent.
- `is_prepared()` holds after every operation above.
- Element refinement inside a nested block: `block_is_uniform` flips and
  returns, and the solve matches the same mesh built unstructured.
- plot3d write then read round trip, in each format.
- `CompositeMesh`: a block joined to an unstructured region, refined,
  matches the same mesh built unstructured.
