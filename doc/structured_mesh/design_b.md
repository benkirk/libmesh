# Deliverable B: proxies

In deliverable B a block may be **implicit**: it has no stored `Elem` or
`Node` per cell, and everything about a cell is computed from its indices.
The pointer API of [design_a.md](design_a.md) works for clients that do not
adopt the new one. This page fixes the direction and the invariants;
detailed design happens at the start of each B PR.

## One class, two storage states

Each block of a structured mesh is in one of two states:

- **implicit:** only the `StructuredBlock` and its geometry exist;
- **materialized:** the stored objects of deliverable A exist.

A block materializes when something needs stored objects:

- a pointer-API call reaches it (`elem_ptr`, an `Elem *` iterator, a
  `*_stored_range()` accessor, a `BoundaryInfo` call taking a pointer);
- it is mutated (`add_elem`, `delete_elem`, moving a node);
- one of its elements is refined individually.

Block refinement does not materialize: the nested block is itself a
`StructuredBlock`, and a parent or child is found by halving or doubling
indices. A block tree can stay implicit at any depth.

### The invariant

Ids, processor ids, subdomain ids, boundary ids and dof numbers are the same
in both states. Therefore:

- a block can materialize at any time without renumbering anything;
- processors may hold the same block in different states;
- deliverable A is the oracle for every test in B.

## Three tiers of API

### Handles: identity without storage

`ElemHandle` and `NodeHandle` are small value types, a mesh and an id. They
are copyable, hashable, and valid for the life of the mesh. Queries go
through the mesh:

    for (ElemHandle e : mesh.active_local_elems())
      {
        mesh.neighbor(e, side);
        mesh.processor_id(e);
        dof_map.dof_indices(e, di);
      }

- `MeshBase` declares these queries as virtuals whose default is written
  over `elem_ptr` and `node_ptr`, so every mesh class supports handles.
- Structured classes override them with formulas on implicit blocks.
- A handle range is an id interval. It splits for threads directly, with no
  vector of pointers to build or cache as `StoredRange` requires.

### Cursors: a real element on demand

An `ElemCursor` owns scratch storage, one per thread. `cursor.reinit(e)`
positions it on a handle and yields a real `const Elem &`, with real nodes
behind it, valid until the next `reinit`:

    ElemCursor cursor(mesh);
    for (ElemHandle e : mesh.active_local_elems())
      {
        cursor.reinit(e);
        fe->reinit(&cursor.elem());
      }

- On a materialized block the cursor returns the stored element at no cost.
- On an implicit block it fills its scratch element and nodes from the index
  space.
- `FE`, `FEMap` and quadrature are untouched, because they receive a real
  `Elem`. The precedent is `Elem::build_side_ptr` filling caller-owned
  scratch (`include/geom/elem.h:1048`).

### Views: no objects

A view exposes flat coordinate and dof arrays over an (i,j,k) range of a
uniform block. Kernels loop over indices and never see an `Elem`. This is
the tier for matrix-free and GPU work.

## Library internals

Internals move to handles one at a time. Each move is additive, beside the
pointer overloads.

- **Dof numbering.** `DofMapBase` declares virtual `dof_indices`
  (`include/base/dof_map_base.h:90`). `DofMap` gains handle overloads that
  compute numbers by formula on implicit blocks.
- **Processor ids.** From the structured partitioner's (i,j,k) boxes.
- **Boundary ids.** Served from the per-face-cell arrays.
- **Sparsity and ghosting.** Built from handles and index ranges.
- **Overset rows.** Keyed by id, so they survive materialization.

## Costs

- No pointer identity across cursor positions. Code that compares or stores
  `Elem *` or `Node *` must hold handles instead.
- A handle query is a virtual call where a pointer query is an inline
  dereference. Hot loops use cursors or views.
- A client that keeps the pointer API stays correct and saves nothing.
- Memory falls only as far as clients and internals have adopted handles.

## Open questions for the start of B

- The id scheme for a block tree, so that ids of nested blocks and their
  inactive ancestors are computable and stable.
- Whether formula dof numbering can equal what `DofMap` produces on stored
  objects. If not, deliverable A adopts the formula numbering, so that the
  invariant holds.
- Where materialization may be triggered. `elem_ptr` is const and may be
  called inside a threaded loop; materialization must happen at a
  non-threaded point or be guarded, and it must leave the mesh's
  `Preparation` flags true.
- How much per-object state a cursor must fill (dof numbers on the scratch
  objects, neighbor links) and what is left to handle queries.

## Verification

- Handles: every handle query equals the pointer query, on `ReplicatedMesh`,
  `DistributedMesh` and the structured classes.
- Cursors: a synthesized element equals the stored element field by field
  (nodes, coordinates, ids, subdomain, processor id), and `FE` data from the
  two are identical.
- Internals: dof indices, sparsity pattern and boundary ids by formula equal
  those from stored objects.
- Implicit blocks: a solve on implicit blocks equals the same solve
  materialized; an unmodified pointer-API client run on an implicit mesh
  passes; a block tree two levels deep stays implicit; memory and assembly
  time are reported against deliverable A.
- Views: a view-based residual equals the assembled residual.
