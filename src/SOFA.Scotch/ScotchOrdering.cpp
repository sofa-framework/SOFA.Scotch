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
#include <SOFA.Scotch/ScotchOrdering.h>
#include <sofa/type/vector.h>
#include <sofa/helper/logging/Messaging.h>

#include <algorithm>
#include <cstdint>
#include <cstdio>
extern "C" {
    #include <scotch.h>
}

namespace sofascotch
{

namespace
{

void setIdentity(const int nbVertices, int* perm, int* iperm)
{
    for (int i = 0; i < nbVertices; ++i)
    {
        perm[i] = i;
        iperm[i] = i;
    }
}

/// RAII wrappers around the Scotch structures
struct ScotchGraph
{
    SCOTCH_Graph graph;
    bool initialized = false;
    ScotchGraph() { initialized = (SCOTCH_graphInit(&graph) == 0); }
    ~ScotchGraph() { if (initialized) SCOTCH_graphExit(&graph); }
};

struct ScotchStrategy
{
    SCOTCH_Strat strategy;
    bool initialized = false;
    ScotchStrategy() { initialized = (SCOTCH_stratInit(&strategy) == 0); }
    ~ScotchStrategy() { if (initialized) SCOTCH_stratExit(&strategy); }
};

/**
 * Ordering strategy. It is the default Scotch strategy (SCOTCH_STRATQUALITY,
 * imbalance ratio 0.2), except for the ordering of the leaves of the nested
 * dissection:
 * - halo approximate minimum degree (d) instead of halo approximate minimum
 *   fill (f)
 * - no amalgamation of the column blocks (cmin=0 instead of 15). The default
 *   amalgamation targets supernodal (block) solvers, but it increases the
 *   fill-in of the scalar factorizations used in SOFA.
 * On 3D hexahedral meshes, it reduces the fill-in by ~12% compared to the
 * default strategy, which makes it on par with METIS_NodeND.
 */
constexpr const char* orderingStrategy =
    "c{rat=0.7,"
    "cpr=n{sep=/(vert>240)?m{rat=0.7,vert=100,low=h{pass=10},asc=b{width=3,bnd=f{bal=0.2},org=(|h{pass=10})f{bal=0.2}}}"
    "|m{rat=0.7,vert=100,low=h{pass=10},asc=b{width=3,bnd=f{bal=0.2},org=(|h{pass=10})f{bal=0.2}}};,"
    "ole=d{cmin=0,cmax=100000,frat=0.0},ose=g},"
    "unc=n{sep=/(vert>240)?m{rat=0.7,vert=100,low=h{pass=10},asc=b{width=3,bnd=f{bal=0.2},org=(|h{pass=10})f{bal=0.2}}}"
    "|m{rat=0.7,vert=100,low=h{pass=10},asc=b{width=3,bnd=f{bal=0.2},org=(|h{pass=10})f{bal=0.2}}};,"
    "ole=d{cmin=0,cmax=100000,frat=0.0},ose=g}}";

struct ScotchContext
{
    SCOTCH_Context context;
    bool initialized = false;
    ScotchContext() { initialized = (SCOTCH_contextInit(&context) == 0); }
    ~ScotchContext() { if (initialized) SCOTCH_contextExit(&context); }
};

}

bool computeScotchNestedDissection(
    const int nbVertices, const int* xadj, const int* adj, int* perm, int* iperm,
    const int nbThreads)
{
    if (nbVertices <= 0)
    {
        return true;
    }

    // SCOTCH_Num may differ from int depending on how Scotch was compiled
    sofa::type::vector<SCOTCH_Num> verttab(nbVertices + 1);
    std::copy(xadj, xadj + nbVertices + 1, verttab.begin());
    sofa::type::vector<SCOTCH_Num> edgetab(xadj[nbVertices]);
    std::copy(adj, adj + xadj[nbVertices], edgetab.begin());
    sofa::type::vector<SCOTCH_Num> permtab(nbVertices);
    sofa::type::vector<SCOTCH_Num> peritab(nbVertices);

    ScotchGraph graph;
    ScotchStrategy strategy;
    if (!graph.initialized || !strategy.initialized)
    {
        msg_error("Scotch") << "Cannot initialize Scotch structures";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }

    if (SCOTCH_stratGraphOrder(&strategy.strategy, orderingStrategy) != 0)
    {
        msg_error("Scotch") << "Invalid Scotch ordering strategy";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }

    if (SCOTCH_graphBuild(&graph.graph,
            0,                                     // baseval: 0-based indexing
            static_cast<SCOTCH_Num>(nbVertices),   // vertnbr
            verttab.data(),                        // verttab
            nullptr,                               // vendtab: compact array, verttab + 1 is used
            nullptr,                               // velotab: no vertex loads
            nullptr,                               // vlbltab: no vertex labels
            static_cast<SCOTCH_Num>(edgetab.size()), // edgenbr (number of arcs)
            edgetab.data(),                        // edgetab
            nullptr) != 0)                         // edlotab: no edge loads
    {
        msg_error("Scotch") << "Cannot build the Scotch graph";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }

#ifndef NDEBUG
    if (SCOTCH_graphCheck(&graph.graph) != 0)
    {
        msg_error("Scotch") << "Inconsistent graph given to Scotch";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }
#endif

    // A dedicated execution context makes the result reproducible:
    // - deterministic mode, even when Scotch is compiled with threads
    // - private random generator, reset to its initial state, so that the
    //   result does not depend on previous calls (and the global Scotch
    //   random state is not modified)
    // Declared after the graph so that it is destroyed before it.
    ScotchContext context;
    ScotchGraph contextGraph;

    // Without an explicit call, the thread system of the context is started
    // with as many threads as available cores, which is what Scotch does with
    // nbThreads <= 0.
    if (context.initialized && nbThreads > 0
        && SCOTCH_contextThreadSpawn(&context.context, nbThreads, nullptr) != 0)
    {
        msg_warning("Scotch") << "Cannot start " << nbThreads
            << " thread(s) in Scotch: the default number of threads is used instead";
    }

    if (!context.initialized || !contextGraph.initialized
        || SCOTCH_contextOptionSetNum(&context.context, SCOTCH_OPTIONNUMDETERMINISTIC, 1) != 0
        || SCOTCH_contextRandomClone(&context.context) != 0
        || SCOTCH_contextBindGraph(&context.context, &graph.graph, &contextGraph.graph) != 0)
    {
        msg_error("Scotch") << "Cannot initialize the Scotch execution context";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }
    SCOTCH_contextRandomReset(&context.context);

    if (SCOTCH_graphOrder(&contextGraph.graph, &strategy.strategy,
            permtab.data(), peritab.data(),
            nullptr, nullptr, nullptr) != 0)
    {
        msg_error("Scotch") << "Scotch failed to compute the ordering";
        setIdentity(nbVertices, perm, iperm);
        return false;
    }

    // Scotch: permtab[i] is the new index of the vertex i (=iperm in METIS)
    //         peritab[k] is the original index of the vertex at position k (=perm in METIS)
    for (int i = 0; i < nbVertices; ++i)
    {
        perm[i] = static_cast<int>(peritab[i]);
        iperm[i] = static_cast<int>(permtab[i]);
    }

    return true;
}

}
