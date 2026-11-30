/******************************************************************************
*                 SOFA, Simulation Open-Framework Architecture                *
*                    (c) 2006 INRIA, USTL, UJF, CNRS, MGH                     *
*                                                                             *
* This program is free software; you can redistribute it and/or modify it     *
* under the terms of the GNU Lesser General Public License as published by    *
* the Free Software Foundation; either version 2.1 of the License, or (at     *
* your option) any later version.                                             *
*                                                                             *
* This program is distributed in the hope that it will be useful, but WITHOUT *
* ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or       *
* FITNESS FOR A PARTICULAR PURPOSE. See the GNU Lesser General Public License *
* for more details.                                                           *
*                                                                             *
* You should have received a copy of the GNU Lesser General Public License    *
* along with this program. If not, see <http://www.gnu.org/licenses/>.        *
*******************************************************************************
* Authors: The SOFA Team and external contributors (see Authors.txt)          *
*                                                                             *
* Contact information: contact@sofa-framework.org                             *
******************************************************************************/
#pragma once

#include <SOFA.Scotch/config.h>


namespace sofascotch
{

/**
 * Computes a fill-reducing ordering of a graph using the nested dissection
 * method of the Scotch library. The strategy is the default Scotch one, with
 * the leaves ordered for a scalar (non-supernodal) factorization.
 *
 * The graph is given as an adjacency structure in compressed storage format
 * (0-based, the same as the METIS input format): the neighbors of vertex i
 * are adj[xadj[i]], ..., adj[xadj[i+1]-1]. The graph must be symmetric (if j
 * is a neighbor of i, i is a neighbor of j) and must not contain self-loops.
 *
 * The output follows the convention of METIS_NodeND: if A is the original
 * matrix and A' the permuted matrix, row (column) i of A' is the perm[i]
 * row (column) of A, and row (column) i of A is the iperm[i] row (column) of A'.
 *
 * The ordering is computed in a dedicated Scotch context, in deterministic
 * mode and with a private random generator reset at each call, so that the
 * result only depends on the input graph and on the number of threads.
 *
 * \param nbThreads Number of threads used by Scotch. 0 (or a negative value)
 * uses all the available cores. It has no effect if Scotch was compiled
 * without thread support.
 * \return true on success. On failure, perm and iperm are set to the identity.
 */
SOFA_SCOTCH_API bool computeScotchNestedDissection(
    int nbVertices, const int* xadj, const int* adj, int* perm, int* iperm,
    int nbThreads = 1);

/// Ordering algorithms of Scotch
enum class ScotchOrderingAlgorithm
{
    /// Nested dissection (see computeScotchNestedDissection)
    NestedDissection,
    /// Halo approximate minimum degree, on the whole graph
    MinimumDegree,
    /// Halo approximate minimum fill, on the whole graph
    MinimumFill,
    /// Gibbs-Poole-Stockmeyer bandwidth reduction, on the whole graph
    GibbsPooleStockmeyer
};

/**
 * Computes a fill-reducing ordering of a graph with one of the Scotch ordering
 * algorithms. The input, the output and the execution context are the same as
 * in computeScotchNestedDissection. For all the algorithms, the graph is first
 * compressed (vertices with the same neighbors, e.g. the dofs of a node, are
 * merged) if it is worth it.
 */
SOFA_SCOTCH_API bool computeScotchOrdering(
    ScotchOrderingAlgorithm algorithm,
    int nbVertices, const int* xadj, const int* adj, int* perm, int* iperm,
    int nbThreads = 1);

}
