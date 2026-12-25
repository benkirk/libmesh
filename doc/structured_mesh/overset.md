# Overset boundaries

An overset patch is a face patch whose nodes take their values from another,
overlapping region instead of from a shared node or a boundary condition.
Patch kinds mix freely: a block may abut its neighbors on five faces and be
overset on the sixth. Face patches are defined in
[design_a.md](design_a.md#layer-2-faces-and-patches).

## Coupling by constraint

Each node on an overset patch is a **receptor**. Its **donor** is the element
of another region that contains it. The receptor's value is the donor's shape
functions evaluated at the receptor's location:

    u(receptor) = sum_j phi_j(xi) u_j        (j over the donor's nodes)

This is a mesh constraint row. `MeshBase::constraint_rows_type`
(`include/mesh/mesh_base.h:1994`) maps a node to a list of (donor element,
local node, weight). Rows are written through `set_constraint_rows()`
(`include/mesh/mesh_base.h:2007`), which marks the cached row count stale
for `complete_preparation()`. `DofMap::process_mesh_constraint_rows`
(`include/base/dof_map.h:2157`) turns them into dof constraints for every
nodal variable.

Consequences:

- the coupling is implicit and enters the Jacobian exactly, with no lagged
  interpolation step;
- a client that already honors `DofMap` constraints needs no new code;
- the finite element stencil is compact, so one layer of receptor nodes is
  enough, with no double fringe;
- interpolation uses the donor's own basis, so its order matches the
  discretization: linear for `HEX8`, quadratic for `HEX27`.

## Donor search

- Donor in a tensor-product block: one `Spacing::locate` per direction, a
  division where the spacing is uniform and a bisection where it is
  tabulated.
- Otherwise: the mesh point locator, then `FEMap::inverse_map`
  (`include/fe/fe_map.h:189`) for the reference coordinates.
- The receptor's own block tree is excluded. When several regions contain
  the receptor, the one with the smallest donor cell wins.
- `update_overset()` repeats the search, then `complete_preparation()`. Call
  it after refinement or redistribution, since rows hold pointers; it is
  also the hook for moving grids.

## Parallel

`OversetCoupling` derives from `GhostingFunctor` and implements `clone()`.
For each receptor it ghosts the donor element and couples the receptor's
dofs to the donor's in the sparsity pattern. The precedents are periodic
constraints (`src/fe/fe_base.C:1864`) and `PointNeighborCoupling`
(`include/ghosting/point_neighbor_coupling.h:44`).

## Hole cutting

- Where one region lies over another, covered elements beyond the overlap
  that donors need move to a reserved "hole" subdomain on which no variable
  is active.
- The nodes on the edge of the hole become receptors whose donors are in the
  covering region. Coupling is therefore two-way: the covering region's
  overset patch receives from the background, and the background's hole edge
  receives from the covering region.
- plot3d iblank, when present, seeds the hole.

## Validity checks

`update_overset()` fails with a message naming the node when:

- a receptor has no donor;
- a donor's nodes are all receptors, which would make constraints circular;
- the overlap is thinner than one donor cell.

## Interaction with refinement

- A receptor that is also a hanging node keeps its hanging-node constraint;
  the overset row is dropped for it, since its parents' values already
  determine it.
- A donor may be an element child at any level; the search returns active
  elements.
- Block refinement of either region changes neither the patch kinds nor the
  hole; only the rows are rebuilt.

## Limits

- Interpolation-based overset is not discretely conservative. A conservative
  interface (mortar or Nitsche) is out of scope.
- Constraint rows apply to nodal variables: Lagrange and rational Bernstein.

## Verification

- A block with five abutting faces and one overset face, over a Cartesian
  background: a linear field is reproduced exactly with `HEX8`, and a
  quadratic field exactly with `HEX27`.
- A manufactured Laplace solution converges at the design order across the
  overlap.
- Results are identical on 1, 2, 4 and 7 processors.
- An under-overlapped case and an orphan receptor each fail the validity
  check.
- Rows are rebuilt correctly after block refinement, element refinement and
  redistribution.
