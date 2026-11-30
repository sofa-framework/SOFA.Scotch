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
#include <SOFA.Scotch/ScotchOrderingMethod.h>
#include <SOFA.Scotch/ScotchOrdering.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/type/vector.h>

namespace sofascotch
{

void registerScotchOrderingMethod(sofa::core::ObjectFactory* factory)
{
    factory->registerObjects(sofa::core::ObjectRegistrationData("Nested dissection algorithm implemented in the Scotch library.")
    .add<ScotchOrderingMethod>());
}

ScotchOrderingMethod::ScotchOrderingMethod()
    : d_nbThreads(initData(&d_nbThreads, 1, "nbThreads",
        "Number of threads used by Scotch to compute the ordering. "
        "0 uses all the available cores. The default (1) avoids the threading "
        "overhead, which dominates on small matrices; more threads can speed up "
        "the ordering of large matrices. The permutation may depend on the number "
        "of threads."))
{
}

std::string ScotchOrderingMethod::methodName() const
{
    return "Scotch";
}

namespace
{

/**
 * Builds the adjacency graph (without self-loops) of a matrix from its
 * compressed sparse pattern. Only the upper triangular part of the pattern is
 * considered and symmetrized: this is the same graph as the one given to
 * METIS in MetisOrderingMethod.
 */
void buildSymmetricAdjacency(const int n, const int* rowBegin, const int* colsIndex,
    sofa::type::vector<int>& xadj, sofa::type::vector<int>& adj)
{
    // Number of neighbors of each vertex
    sofa::type::vector<int> degree(n, 0);
    for (int i = 0; i < n; ++i)
    {
        for (int p = rowBegin[i]; p < rowBegin[i + 1]; ++p)
        {
            const int j = colsIndex[p];
            if (j > i)
            {
                ++degree[i];
                ++degree[j];
            }
        }
    }

    xadj.resize(n + 1);
    xadj[0] = 0;
    for (int i = 0; i < n; ++i)
    {
        xadj[i + 1] = xadj[i] + degree[i];
    }

    // For each vertex, neighbors are stored as: lower part first (filled while
    // traversing the rows in increasing order), then upper part.
    adj.resize(xadj[n]);
    sofa::type::vector<int> lowerFill(xadj.begin(), xadj.end() - 1);
    for (int i = 0; i < n; ++i)
    {
        // All the lower neighbors of i come from rows < i, so they are already
        // written: the upper neighbors start right after them.
        int upperFill = lowerFill[i];
        for (int p = rowBegin[i]; p < rowBegin[i + 1]; ++p)
        {
            const int j = colsIndex[p];
            if (j > i)
            {
                adj[upperFill++] = j;
                adj[lowerFill[j]++] = i;
            }
        }
    }
}

}

void ScotchOrderingMethod::computePermutation(
    const SparseMatrixPattern& inPattern, int* outPermutation,
    int* outInversePermutation)
{
    sofa::type::vector<int> xadj, adj;
    buildSymmetricAdjacency(inPattern.matrixSize, inPattern.rowBegin, inPattern.colsIndex, xadj, adj);

    int nbThreads = d_nbThreads.getValue();
    if (nbThreads < 0)
    {
        msg_warning() << "Invalid number of threads (" << nbThreads << "): all the available cores are used.";
        nbThreads = 0;
    }

    if (!computeScotchNestedDissection(inPattern.matrixSize, xadj.data(), adj.data(),
            outPermutation, outInversePermutation, nbThreads))
    {
        msg_error() << "Failed to compute the ordering with Scotch: identity permutation is used instead.";
    }
}

}
