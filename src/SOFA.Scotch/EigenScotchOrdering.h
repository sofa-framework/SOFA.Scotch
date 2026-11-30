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

#include <SOFA.Scotch/ScotchOrdering.h>
#include <Eigen/SparseCore>
#include <type_traits>

namespace sofascotch
{

/**
 * Fill-reducing ordering from the Scotch library, usable as an ordering
 * method in the Eigen sparse solvers. With the nested dissection, it is the
 * Scotch counterpart of Eigen::MetisOrdering, and it follows the same
 * conventions for all the algorithms.
 */
template <typename StorageIndex, ScotchOrderingAlgorithm Algorithm = ScotchOrderingAlgorithm::NestedDissection>
class EigenScotchOrdering
{
public:
    static_assert(std::is_same_v<StorageIndex, int>, "EigenScotchOrdering only supports int indices");

    using PermutationType = Eigen::PermutationMatrix<Eigen::Dynamic, Eigen::Dynamic, StorageIndex>;
    using IndexVector = Eigen::Matrix<StorageIndex, Eigen::Dynamic, 1>;

    template <typename MatrixType>
    void operator()(const MatrixType& A, PermutationType& matperm)
    {
        const auto m = static_cast<StorageIndex>(A.cols());
        buildSymmetrizedGraph(A);

        IndexVector perm(m), iperm(m);
        computeScotchOrdering(Algorithm, m, m_indexPtr.data(), m_innerIndices.data(), perm.data(), iperm.data());

        // Same convention as Eigen::MetisOrdering
        matperm.resize(m);
        for (StorageIndex j = 0; j < m; ++j)
        {
            matperm.indices()(iperm(j)) = j;
        }
    }

protected:

    /// Adjacency graph of the pattern of A + A^T, without the diagonal
    template <typename MatrixType>
    void buildSymmetrizedGraph(const MatrixType& A)
    {
        const auto m = static_cast<StorageIndex>(A.cols());
        eigen_assert(A.rows() == A.cols() && "ONLY FOR SQUARED MATRICES");
        // MatrixType may be an Eigen::Map: the transpose is stored in a concrete matrix
        using TransposeType = Eigen::SparseMatrix<typename MatrixType::Scalar,
            (MatrixType::IsRowMajor ? Eigen::RowMajor : Eigen::ColMajor), StorageIndex>;
        const TransposeType At = A.transpose();

        IndexVector visited(m);
        m_indexPtr.resize(m + 1);

        // two passes: the first one counts the neighbors, the second one stores them
        for (int pass = 0; pass < 2; ++pass)
        {
            visited.setConstant(-1);
            StorageIndex nnz = 0;
            for (StorageIndex j = 0; j < m; ++j)
            {
                m_indexPtr(j) = nnz;
                visited(j) = j; // exclude the diagonal
                const auto addNeighbor = [&](StorageIndex idx)
                {
                    if (visited(idx) != j)
                    {
                        visited(idx) = j;
                        if (pass == 1)
                        {
                            m_innerIndices(nnz) = idx;
                        }
                        ++nnz;
                    }
                };
                for (typename MatrixType::InnerIterator it(A, j); it; ++it)
                {
                    addNeighbor(static_cast<StorageIndex>(it.index()));
                }
                for (typename TransposeType::InnerIterator it(At, j); it; ++it)
                {
                    addNeighbor(static_cast<StorageIndex>(it.index()));
                }
            }
            m_indexPtr(m) = nnz;
            if (pass == 0)
            {
                m_innerIndices.resize(nnz);
            }
        }
    }

    IndexVector m_indexPtr;
    IndexVector m_innerIndices;
};

}
