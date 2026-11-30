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

The ordering is computed in deterministic mode: it only depends on the matrix pattern.

## Dependency

Scotch is searched with `find_package(SCOTCH)`. If it is not found and
`SOFA_ALLOW_FETCH_DEPENDENCIES` is ON, it is fetched and built as a static library
along with the plugin (see `SCOTCH_GIT_TAG`, `SCOTCH_LOCAL_DIRECTORY`).

## Examples

See `examples/xml`.
