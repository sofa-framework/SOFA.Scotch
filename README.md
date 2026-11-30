# SOFA.Scotch

## Description

Fill-reducing orderings for the sparse direct solvers of SOFA, based on the
[Scotch](https://gitlab.inria.fr/scotch/scotch) library. `ScotchNestedDissectionOrderingMethod` (nested
dissection) is the Scotch counterpart of the `MetisOrderingMethod` component of the plugin
Sofa.Metis.

## Components

One component per ordering algorithm of Scotch:

| Component | Algorithm | Method name |
|---|---|---|
| `ScotchNestedDissectionOrderingMethod` | Nested dissection | `ScotchNestedDissection` |
| `ScotchMinimumDegreeOrderingMethod` | Approximate minimum degree | `ScotchMinimumDegree` |
| `ScotchMinimumFillOrderingMethod` | Approximate minimum fill | `ScotchMinimumFill` |
| `ScotchGibbsPooleStockmeyerOrderingMethod` | Gibbs-Poole-Stockmeyer bandwidth reduction | `ScotchGibbsPooleStockmeyer` |

They are linked to a direct solver through its `orderingMethod` link:
- `SparseLDLSolver` (and the other solvers using an ordering method) call them directly
- the Eigen-based solvers (`EigenSimplicialLDLT`, `EigenSimplicialLLT`, `EigenSparseLU`,
  `EigenSparseQR`) use the ordering registered under the method name, when the plugin is
  loaded

No ordering is the best on every mesh:
- the nested dissection is usually the best choice for 3D volumes;
- the minimum degree can produce less fill-in on small, elongated or branched objects;
- the Gibbs-Poole-Stockmeyer ordering produces a banded matrix: it suits long and thin
  objects, but produces much more fill-in on bulky 3D objects.

The `L_nnz` Data of `SparseLDLSolver` (number of non-zeros of the factor) allows comparing
them on a given scene.

For all the algorithms, the graph is first compressed: the dofs of a node, which have the
same neighbors, are merged. The orderings are computed in deterministic mode: they only
depend on the matrix pattern and on the number of threads.

The nested dissection uses the default Scotch strategy, except for the leaves of the
dissection, which are ordered with the approximate minimum degree method and without column
block amalgamation (`ole=d{cmin=0,cmax=100000,frat=0.0}`). The default amalgamation targets
supernodal solvers and increases the fill-in of the scalar factorizations used in SOFA. On
3D hexahedral meshes, this reduces the fill-in by ~12% compared to the default strategy, on
par with METIS. The minimum degree and minimum fill orderings are also computed without
column block amalgamation.

Data of all the components:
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
