# Compatibility

The main risk of this work is breaking existing libMesh capability. Client
applications can adapt; the library's examples and regression tests are the
contract. These rules apply to every PR in the stack.

## The gate

1. `make check` has no new failures: every unit test and example that passes
   on the integration branch passes on the PR, and every test the PR adds
   passes. The integration branch's own results are recorded once per commit
   as the baseline.
2. No existing test or example is edited to make it pass.
3. It passes in both mesh configurations, the replicated default and
   `--enable-parmesh`, and in the `opt`, `devel` and `dbg` methods.
4. New behavior is reachable only through the new classes or the new API. A
   program that names neither runs the same code as before.
5. A PR touches only the existing files listed for it below. Anything else is
   a design change and needs sign-off before the code is written.

## Existing files each PR may touch

New files are unrestricted. Two classes of existing file are open to every PR:

- **Generated files**, which libMesh keeps in git: `configure`, `aclocal.m4`,
  every `Makefile.in`, `include/include_HEADERS`,
  `include/libmesh/Makefile.am` and `src/libmesh_SOURCES`. A PR that adds
  files regenerates them with the `rebuild_*.sh` scripts and `./bootstrap`,
  using the autotools versions that wrote the ones in the tree.
- **Build lists**: `configure.ac`, `tests/Makefile.am` and
  `examples/Makefile.am`. These may only gain lines.

Any other existing file must be in the table.

| PR | Existing files | Change |
|---|---|---|
| A1 | `include/mesh/unstructured_mesh.h`, `src/mesh/unstructured_mesh.C` | split `find_neighbors` so the child-neighbor pass is callable alone; behavior unchanged |
| A1 | `src/mesh/mesh_generation.C` | expose the `idx()` helper for reuse; behavior unchanged |
| A2 | `src/mesh/namebased_io.C` | recognize plot3d file extensions |
| A3 | none | |
| A4 | none | |
| A5 | none | |
| B1 | `include/mesh/mesh_base.h`, `src/mesh/mesh_base.C` | add handle queries as virtuals with pointer-backed defaults |
| B2 | none | |
| B3 | `include/base/dof_map_base.h`, `include/base/dof_map.h`, `src/base/dof_map*.C`, `include/mesh/boundary_info.h`, `src/mesh/boundary_info.C`, `src/base/sparsity_pattern.C` | add handle overloads beside the pointer overloads |
| B4 | `src/mesh/mesh_iterators.C` | iterator definitions for the structured classes |
| B5 | none | |

## Extra checks for the PRs that touch core

- **A1, `find_neighbors` split.** Neighbor links on every mesh in the unit
  tests are identical before and after.
- **B1, virtuals on `MeshBase`.** No existing call site is rerouted through
  them. Example run times before and after are compared, and a change beyond
  noise blocks the PR.
- **B3, `DofMap` overloads.** Dof numbering and example output on existing
  meshes are identical before and after.

## Parked

Block-aware sparsity for blocked storage is tracked separately and is not
part of this stack.
