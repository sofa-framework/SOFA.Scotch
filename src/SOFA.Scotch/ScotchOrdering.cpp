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
#include <locale>
#include <sstream>
#include <string>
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
 * Parameters of the nested dissection ordering strategy.
 *
 * Scotch only accepts strategies as strings (see "Graph ordering strategies"
 * in the Scotch user's guide); its C API offers no named parameters, only a
 * few coarse flags (SCOTCH_stratGraphOrderBuild). The string is therefore
 * built from these named parameters by buildOrderingStrategy().
 *
 * The values are those of the default Scotch strategy
 * (SCOTCH_stratGraphOrderBuild with SCOTCH_STRATQUALITY and an imbalance ratio
 * of 0.2), except for the ordering of the leaves (see below).
 */
struct OrderingStrategyParameters
{
    /// The graph is compressed (vertices with the same neighbors, e.g. the 3
    /// dofs of a node, are merged) if the number of vertices is reduced below
    /// this ratio.
    double compressionRatio = 0.7;

    /// Subgraphs with at most this number of vertices are not dissected
    /// anymore: they are the leaves of the nested dissection.
    int maxLeafSize = 240;

    /// The separators are computed several times, and the best one is kept.
    int nbSeparatorAttempts = 2;

    /// Maximum imbalance between the two parts separated by a separator.
    double balanceRatio = 0.2;

    /// Multilevel separator: the graph is coarsened down to this number of vertices...
    int coarsestGraphSize = 100;
    /// ... unless a coarsening step does not reduce the number of vertices below this ratio.
    double coarseningRatio = 0.7;

    /// Number of runs of the greedy graph-growing method computing the
    /// separator of the coarsest graph.
    int nbGreedyPasses = 10;

    /// During uncoarsening, the separator is refined in a band graph made of
    /// the vertices at most this distance away from the separator.
    int refinementBandWidth = 3;

    /// Ordering of the leaves: halo approximate minimum degree. The Scotch
    /// default is halo approximate minimum fill, which gives more fill-in on
    /// the SOFA meshes that were tested.
    char leafOrderingMethod = 'd';

    /// Minimum size of the column blocks built when ordering the leaves. The
    /// Scotch default (15) amalgamates small column blocks, which suits
    /// supernodal (block) solvers but increases the fill-in of the scalar
    /// factorizations used in SOFA: no amalgamation here.
    int leafMinColumnBlockSize = 0;
};

std::string toString(const double value)
{
    std::ostringstream stream;
    stream.imbue(std::locale::classic());
    stream << value;
    return stream.str();
}

/**
 * Builds the Scotch strategy string corresponding to the parameters.
 *
 * With the default parameters, compared to the default Scotch strategy, it
 * reduces the fill-in by ~12% on 3D hexahedral meshes, which makes it on par
 * with METIS_NodeND.
 */
std::string buildOrderingStrategy(const OrderingStrategyParameters& p)
{
    const std::string bal = toString(p.balanceRatio);

    // Vertex Fiduccia-Mattheyses refinement of a separator
    const std::string fmRefinement = "f{bal=" + bal + "}";

    // Greedy graph-growing separator
    const std::string greedy = "h{pass=" + std::to_string(p.nbGreedyPasses) + "}";

    // Refinement in a band graph around the separator. If it fails, the
    // separator is refined on the whole graph, optionally after a greedy pass.
    const std::string bandRefinement = "b{width=" + std::to_string(p.refinementBandWidth)
        + ",bnd=" + fmRefinement + ",org=(|" + greedy + ")" + fmRefinement + "}";

    // Multilevel separator: coarsening, greedy separator of the coarsest
    // graph, then refinement during uncoarsening
    const std::string multilevel = "m{rat=" + toString(p.coarseningRatio)
        + ",vert=" + std::to_string(p.coarsestGraphSize)
        + ",low=" + greedy + ",asc=" + bandRefinement + "}";

    // Several attempts: the best separator is kept
    std::string separator = multilevel;
    for (int i = 1; i < p.nbSeparatorAttempts; ++i)
    {
        separator += "|" + multilevel;
    }

    // Leaf ordering, without extra fill-in when building the column blocks
    const std::string leafOrdering = std::string(1, p.leafOrderingMethod)
        + "{cmin=" + std::to_string(p.leafMinColumnBlockSize) + ",cmax=100000,frat=0.0}";

    // Nested dissection: separate while the subgraph is larger than the
    // maximum leaf size. Separators are ordered with Gibbs-Poole-Stockmeyer (g).
    const std::string nestedDissection = "n{sep=/(vert>" + std::to_string(p.maxLeafSize) + ")?"
        + separator + ";,ole=" + leafOrdering + ",ose=g}";

    // Nested dissection, on the compressed graph if compression is worth it
    return "c{rat=" + toString(p.compressionRatio)
        + ",cpr=" + nestedDissection + ",unc=" + nestedDissection + "}";
}

struct ScotchContext
{
    SCOTCH_Context context;
    bool initialized = false;
    ScotchContext() { initialized = (SCOTCH_contextInit(&context) == 0); }
    ~ScotchContext() { if (initialized) SCOTCH_contextExit(&context); }
};

/// Computes an ordering of the graph with the given Scotch strategy
bool computeScotchOrdering(const std::string& orderingStrategy,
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

    if (SCOTCH_stratGraphOrder(&strategy.strategy, orderingStrategy.c_str()) != 0)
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

/// Strategy ordering the whole (compressed) graph with a single method
std::string wholeGraphStrategy(const std::string& method)
{
    return "c{rat=" + toString(OrderingStrategyParameters{}.compressionRatio)
        + ",cpr=" + method + ",unc=" + method + "}";
}

/// Strategy for the leaf ordering methods applied on the whole graph, without
/// column block amalgamation (see OrderingStrategyParameters::leafMinColumnBlockSize)
std::string wholeGraphLeafMethodStrategy(const char method)
{
    return wholeGraphStrategy(std::string(1, method) + "{cmin="
        + std::to_string(OrderingStrategyParameters{}.leafMinColumnBlockSize) + ",cmax=100000,frat=0.0}");
}

const std::string& orderingStrategy(const ScotchOrderingAlgorithm algorithm)
{
    static const std::string nestedDissection = buildOrderingStrategy({});
    static const std::string minimumDegree = wholeGraphLeafMethodStrategy('d');
    static const std::string minimumFill = wholeGraphLeafMethodStrategy('f');
    static const std::string gibbsPooleStockmeyer = wholeGraphStrategy("g");

    switch (algorithm)
    {
        case ScotchOrderingAlgorithm::MinimumDegree: return minimumDegree;
        case ScotchOrderingAlgorithm::MinimumFill: return minimumFill;
        case ScotchOrderingAlgorithm::GibbsPooleStockmeyer: return gibbsPooleStockmeyer;
        case ScotchOrderingAlgorithm::NestedDissection:
        default: return nestedDissection;
    }
}

}

bool computeScotchOrdering(const ScotchOrderingAlgorithm algorithm,
    const int nbVertices, const int* xadj, const int* adj, int* perm, int* iperm,
    const int nbThreads)
{
    return computeScotchOrdering(orderingStrategy(algorithm), nbVertices, xadj, adj, perm, iperm, nbThreads);
}

bool computeScotchNestedDissection(
    const int nbVertices, const int* xadj, const int* adj, int* perm, int* iperm,
    const int nbThreads)
{
    return computeScotchOrdering(ScotchOrderingAlgorithm::NestedDissection, nbVertices, xadj, adj, perm, iperm, nbThreads);
}

}
