# SOFA.Scotch

## Description

Fill-reducing ordering for the sparse direct solvers of SOFA, based on the
nested dissection algorithm of the [Scotch](https://gitlab.inria.fr/scotch/scotch) library.
It is the Scotch counterpart of the `MetisOrderingMethod` component of the plugin Sofa.Metis.

## Components

- `ScotchOrderingMethod`: ordering method to link to a direct solver through its
  `orderingMethod` link:
  - `SparseLDLSolver` (and the other solvers using an ordering method) call it directly
  - the Eigen-based solvers (`EigenSimplicialLDLT`, `EigenSimplicialLLT`, `EigenSparseLU`,
    `EigenSparseQR`) use the "Scotch" ordering, registered when the plugin is loaded

The ordering is computed in deterministic mode: it only depends on the matrix pattern
and on the number of threads.

The ordering strategy is the default Scotch one, except for the leaves of the nested
dissection, which are ordered with the approximate minimum degree method and without
column block amalgamation (`ole=d{cmin=0,cmax=100000,frat=0.0}`). The default
amalgamation targets supernodal solvers and increases the fill-in of the scalar
factorizations used in SOFA. On 3D hexahedral meshes, this reduces the fill-in by ~12%
compared to the default strategy, on par with METIS.

Data of `ScotchOrderingMethod`:
- `nbThreads` (default 1): number of threads used by Scotch. 0 uses all the available cores.
  A single thread avoids the threading overhead, which dominates on small matrices; more
  threads can speed up the ordering of large matrices.
  The Eigen-based solvers do not use this Data: they always use a single thread.

## Dependency

Scotch is searched with `find_package(SCOTCH)`. If it is not found and
`SOFA_ALLOW_FETCH_DEPENDENCIES` is ON, it is fetched and built as a static library
along with the plugin (see `SCOTCH_GIT_TAG`, `SCOTCH_LOCAL_DIRECTORY`).

## Examples

See `examples/xml`.
