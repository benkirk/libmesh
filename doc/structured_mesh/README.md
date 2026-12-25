# Structured mesh specializations

Design for mesh classes that know their (i,j,k) structure. Read this page
first; each topic lives in exactly one of the documents below.

## Goals

- `CartesianMesh`: a tensor product of one abstract 1-D spacing per
  direction. Each is uniform, held as a formula, or tabulated, held as a
  coordinate array, so a mesh pays only for the directions it clusters.
- `BlockStructuredMesh`: multiple curvilinear blocks in the plot3d convention.
  Block faces need not match 1:1; different (block,i,j,k) on an interface are
  the same `Node`.
- `CompositeMesh`: a union of regions, structured and unstructured.
- Every class is parallel and refinable, in two modes that combine freely:
  - **block refinement:** a whole block is refined uniformly, giving a finer
    structured block logically nested in its parent;
  - **element refinement:** individual elements of any active block are
    refined with hanging nodes.
- Boundary ids per face cell, so one face can hold several ids in any pattern.
- Overset (overlapping) boundaries, mixed with abutting and physical ones.
- An existing discretization moves to these classes with little change, and
  every existing libMesh capability keeps working.

## Two deliverables

- **A, structure over stored objects.** Real `Elem` and `Node` objects stay;
  structure is an overlay. [design_a.md](design_a.md), [overset.md](overset.md).
- **B, proxies.** Blocks may be implicit, with no stored object per cell.
  Stacked on A. [design_b.md](design_b.md).
- [compatibility.md](compatibility.md): rules that protect existing behavior.

## Vocabulary

| Term | Meaning |
|---|---|
| block | one structured (i,j,k) index space with its geometry |
| nested block | the block produced by block-refining a parent block |
| active block | a block with no nested block; its cells are the active mesh |
| spacing | the 1-D distribution of cells along one direction of a tensor-product block |
| face patch | an (i,j) subset of a block face: abutting, physical or overset |
| handle | a value naming an element or node: mesh plus id (B) |
| cursor | an object yielding a temporary real `Elem` for a handle (B) |
| view | flat coordinate and dof arrays over an ijk range (B) |
| materialize | turn an implicit block into stored objects (B) |

## Stack

PRs stack on the `structured-mesh` branch, each based on the one before.

| PR | Content |
|---|---|
| A1 | index space, `CartesianMesh`, boundary ids, structured partitioner |
| A2 | `BlockStructuredMesh`, face patches, plot3d I/O |
| A3 | block refinement, structured algorithms, distributed construction |
| A4 | `CompositeMesh` |
| A5 | overset |
| B1 | handles |
| B2 | cursors |
| B3 | library internals by formula |
| B4 | implicit blocks |
| B5 | views and one matrix-free kernel |
