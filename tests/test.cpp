#include <SOFA.Scotch/EigenScotchOrdering.h>
#include <SOFA.Scotch/ScotchGibbsPooleStockmeyerOrderingMethod.h>
#include <SOFA.Scotch/ScotchMinimumDegreeOrderingMethod.h>
#include <SOFA.Scotch/ScotchMinimumFillOrderingMethod.h>
#include <SOFA.Scotch/ScotchNestedDissectionOrderingMethod.h>
#include <SOFA.Scotch/init.h>

#include <sofa/component/linearsolver/direct/EigenSimplicialLDLT.h>
#include <sofa/component/linearsolver/direct/SparseLDLSolver.h>
#include <sofa/component/linearsolver/ordering/NaturalOrderingMethod.h>
#include <sofa/linearalgebra/CompressedRowSparseMatrix.h>
#include <sofa/linearalgebra/FullVector.h>
#include <sofa/testing/BaseTest.h>
#include <sofa/testing/NumericTest.h>

#include <algorithm>
#include <numeric>

namespace
{

using MatrixType = sofa::linearalgebra::CompressedRowSparseMatrix<SReal>;
using VectorType = sofa::linearalgebra::FullVector<SReal>;
using LDLSolver = sofa::component::linearsolver::direct::SparseLDLSolver<MatrixType, VectorType>;

/// Matrix extracted from a pendulum problem (same as in the Sofa.Metis tests)
MatrixType pendulumMatrix()
{
    MatrixType matrix;
    matrix.resize(15, 15);

    matrix.add(0, 0, 1);
    matrix.add(1, 1, 1);
    matrix.add(2, 2, 1);
    matrix.add(3, 3, 0.0002500000050388081);
    matrix.add(3, 4, 4.199174733595127e-10);
    matrix.add(3, 6, -7.832191102079255e-21);
    matrix.add(3, 7, -1.399845452902599e-14);
    matrix.add(4, 3, 4.199174733595127e-10);
    matrix.add(4, 4, 0.0002500599908095969);
    matrix.add(4, 6, -1.399845452902599e-14);
    matrix.add(4, 7, -2.499862007711381e-08);
    matrix.add(5, 5, 0.0002500599958484051);
    matrix.add(5, 8, -2.499862007712165e-08);
    matrix.add(6, 3, -7.832191102079255e-21);
    matrix.add(6, 4, -1.399845452902599e-14);
    matrix.add(6, 6, 0.00025);
    matrix.add(6, 7, 1.399845452902599e-14);
    matrix.add(7, 3, -1.399845452902599e-14);
    matrix.add(7, 4, -2.499862007711381e-08);
    matrix.add(7, 6, 1.399845452902599e-14);
    matrix.add(7, 7, 0.0002500399977921234);
    matrix.add(7, 10, -1.499917204627533e-08);
    matrix.add(8, 5, -2.499862007712165e-08);
    matrix.add(8, 8, 0.0002500399977921234);
    matrix.add(8, 11, -1.499917204627533e-08);
    matrix.add(9, 9, 0.00025);
    matrix.add(10, 7, -1.499917204627533e-08);
    matrix.add(10, 10, 0.0002500199988960617);
    matrix.add(10, 13, -4.999724015425112e-09);
    matrix.add(11, 8, -1.499917204627533e-08);
    matrix.add(11, 11, 0.0002500199988960617);
    matrix.add(11, 14, -4.999724015425112e-09);
    matrix.add(12, 12, 0.000125);
    matrix.add(13, 10, -4.999724015425112e-09);
    matrix.add(13, 13, 0.0001250049997240154);
    matrix.add(14, 11, -4.999724015425112e-09);
    matrix.add(14, 14, 0.0001250049997240154);

    matrix.compress();
    return matrix;
}

/// 5-point Laplacian on a gridSize x gridSize grid: symmetric positive definite
MatrixType gridLaplacian(const int gridSize)
{
    const int n = gridSize * gridSize;
    MatrixType matrix;
    matrix.resize(n, n);
    for (int i = 0; i < gridSize; ++i)
    {
        for (int j = 0; j < gridSize; ++j)
        {
            const int row = i * gridSize + j;
            matrix.add(row, row, 4.);
            if (i > 0) matrix.add(row, row - gridSize, -1.);
            if (i < gridSize - 1) matrix.add(row, row + gridSize, -1.);
            if (j > 0) matrix.add(row, row - 1, -1.);
            if (j < gridSize - 1) matrix.add(row, row + 1, -1.);
        }
    }
    matrix.compress();
    return matrix;
}

void expectValidPermutation(const sofa::type::vector<int>& perm, const sofa::type::vector<int>& invPerm)
{
    const auto n = static_cast<int>(perm.size());
    ASSERT_EQ(invPerm.size(), perm.size());

    sofa::type::vector<int> sorted = perm;
    std::sort(sorted.begin(), sorted.end());
    sofa::type::vector<int> identity(n);
    std::iota(identity.begin(), identity.end(), 0);
    EXPECT_EQ(sorted, identity);

    for (int i = 0; i < n; ++i)
    {
        EXPECT_EQ(invPerm[perm[i]], i);
    }
}

sofa::type::vector<int> computePermutation(MatrixType& matrix, sofa::type::vector<int>& invPerm, const int nbThreads = 1)
{
    const auto n = static_cast<int>(matrix.rowSize());
    sofa::core::behavior::BaseOrderingMethod::SparseMatrixPattern pattern;
    pattern.matrixSize = n;
    pattern.numberOfNonZeros = static_cast<int>(matrix.colsIndex.size());
    pattern.rowBegin = matrix.rowBegin.data();
    pattern.colsIndex = matrix.colsIndex.data();

    const auto ordering = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    ordering->d_nbThreads.setValue(nbThreads);
    sofa::type::vector<int> perm(n);
    invPerm.resize(n);
    ordering->computePermutation(pattern, perm.data(), invPerm.data());
    return perm;
}

/// Adjacency graph of a symmetric matrix pattern, without the diagonal
void buildGraph(const MatrixType& matrix, sofa::type::vector<int>& xadj, sofa::type::vector<int>& adj)
{
    const auto n = static_cast<int>(matrix.rowSize());
    xadj.assign(1, 0);
    adj.clear();
    for (int i = 0; i < n; ++i)
    {
        for (auto p = matrix.rowBegin[i]; p < matrix.rowBegin[i + 1]; ++p)
        {
            if (static_cast<int>(matrix.colsIndex[p]) != i)
            {
                adj.push_back(static_cast<int>(matrix.colsIndex[p]));
            }
        }
        xadj.push_back(static_cast<int>(adj.size()));
    }
}

/// Number of non-zeros in the factor L of the LDL decomposition of the matrix
int factorNonZeros(MatrixType& matrix, sofa::core::behavior::BaseOrderingMethod* ordering)
{
    const LDLSolver::SPtr solver = sofa::core::objectmodel::New<LDLSolver>();
    solver->l_orderingMethod.set(ordering);
    solver->init();
    solver->invert(matrix);

    auto* invertData = dynamic_cast<LDLSolver::InvertData*>(solver->getMatrixInvertData(&matrix));
    return invertData ? invertData->L_nnz : -1;
}

}

TEST(ScotchNestedDissectionOrderingMethod, methodName)
{
    const auto ordering = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    EXPECT_EQ(ordering->methodName(), "ScotchNestedDissection");
}

TEST(ScotchNestedDissectionOrderingMethod, validPermutation)
{
    for (MatrixType matrix : { pendulumMatrix(), gridLaplacian(10) })
    {
        sofa::type::vector<int> invPerm;
        const auto perm = computePermutation(matrix, invPerm);
        expectValidPermutation(perm, invPerm);
    }
}

/// The ordering must only depend on the input
TEST(ScotchNestedDissectionOrderingMethod, deterministic)
{
    MatrixType matrix = gridLaplacian(20);

    sofa::type::vector<int> invPerm1, invPerm2;
    const auto perm1 = computePermutation(matrix, invPerm1);
    const auto perm2 = computePermutation(matrix, invPerm2);

    EXPECT_EQ(perm1, perm2);
    EXPECT_EQ(invPerm1, invPerm2);
}

/// The number of threads can be chosen: the result is still a valid and reproducible permutation
TEST(ScotchNestedDissectionOrderingMethod, nbThreads)
{
    const auto ordering = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    EXPECT_EQ(ordering->d_nbThreads.getValue(), 1);

    MatrixType matrix = gridLaplacian(20);
    for (const int nbThreads : { 0, 1, 2 })
    {
        sofa::type::vector<int> invPerm1, invPerm2;
        const auto perm1 = computePermutation(matrix, invPerm1, nbThreads);
        const auto perm2 = computePermutation(matrix, invPerm2, nbThreads);

        expectValidPermutation(perm1, invPerm1);
        EXPECT_EQ(perm1, perm2) << "with " << nbThreads << " thread(s)";
        EXPECT_EQ(invPerm1, invPerm2) << "with " << nbThreads << " thread(s)";
    }
}

/// A negative number of threads falls back to the default behavior
TEST(ScotchNestedDissectionOrderingMethod, negativeNbThreads)
{
    sofa::helper::logging::MessageDispatcher::addHandler(sofa::testing::MainGtestMessageHandler::getInstance());

    MatrixType matrix = gridLaplacian(5);
    sofa::type::vector<int> invPerm;
    sofa::type::vector<int> perm;
    {
        EXPECT_MSG_EMIT(Warning);
        perm = computePermutation(matrix, invPerm, -1);
    }
    expectValidPermutation(perm, invPerm);
}

/// The nested dissection must reduce the fill-in compared to the natural ordering
TEST(ScotchNestedDissectionOrderingMethod, reducesFillIn)
{
    MatrixType matrix = gridLaplacian(30);

    const auto scotch = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    const auto natural = sofa::core::objectmodel::New<sofa::component::linearsolver::ordering::NaturalOrderingMethod>();

    const int scotchNnz = factorNonZeros(matrix, scotch.get());
    const int naturalNnz = factorNonZeros(matrix, natural.get());

    EXPECT_GT(scotchNnz, 0);
    EXPECT_LT(scotchNnz, naturalNnz);
}

/// Same factorization test as in Sofa.Metis, but using the Scotch ordering
TEST(ScotchNestedDissectionOrderingMethod, SparseLDLSolverFactorization)
{
    MatrixType matrix = pendulumMatrix();

    const LDLSolver::SPtr solver = sofa::core::objectmodel::New<LDLSolver>();
    const auto ordering = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    solver->l_orderingMethod.set(ordering.get());

    solver->init();
    solver->invert(matrix);

    auto* invertData = dynamic_cast<LDLSolver::InvertData*>(solver->getMatrixInvertData(&matrix));
    ASSERT_NE(invertData, nullptr);
    EXPECT_EQ(invertData->n, 15);
    expectValidPermutation(invertData->perm, invertData->invperm);

    VectorType rightHandSide(15);
    const SReal rhs[15] { 1.0, -1.0, 2.0, 3.2, 1.4, 0.12, -3.11, 0.0, 1.25, 0.002, 1.0, 2.4, -0.5, 0.5, -1.2 };
    for (int i = 0; i < 15; ++i)
    {
        rightHandSide[i] = rhs[i];
    }
    VectorType x(15);

    solver->solve(matrix, x, rightHandSide);

    // the solution does not depend on the ordering
    static const sofa::type::vector<SReal> expected_solution_values {
        1, -1, 2, 12799.990338154422716, 5598.6351128962178336, 480.38467046272677408, -12439.999999686555384, 0.79967843870635979542, 4999.824036739974872, 8, 3999.7600804176322526, 9599.3400940194769646, -4000, 3999.9999904041314949, -9599.2320995003410644
    };

    for (int i = 0; i < x.size(); ++i)
    {
        EXPECT_NEAR(x[i], expected_solution_values[i], 1e-6 * std::max<SReal>(1, std::abs(expected_solution_values[i])));
    }
}

/// The Scotch ordering is registered in the Eigen solvers when the plugin is initialized
TEST(ScotchNestedDissectionOrderingMethod, EigenSimplicialLDLT)
{
    sofascotch::initializePlugin();

    using EigenSolver = sofa::component::linearsolver::direct::EigenSimplicialLDLT<SReal>;
    const EigenSolver::SPtr solver = sofa::core::objectmodel::New<EigenSolver>();
    const auto ordering = sofa::core::objectmodel::New<sofascotch::ScotchNestedDissectionOrderingMethod>();
    solver->l_orderingMethod.set(ordering.get());
    solver->init();

    MatrixType matrix = gridLaplacian(10);
    const auto n = static_cast<int>(matrix.rowSize());

    // right-hand side built from a known solution
    VectorType expected(n), b(n), x(n);
    for (int i = 0; i < n; ++i)
    {
        expected[i] = static_cast<SReal>(i % 7) - 3.;
    }
    matrix.mul(b, expected);

    solver->invert(matrix);
    EXPECT_NE(solver->d_componentState.getValue(), sofa::core::objectmodel::ComponentState::Invalid);
    solver->solve(matrix, x, b);

    for (int i = 0; i < n; ++i)
    {
        EXPECT_NEAR(x[i], expected[i], 1e-10);
    }
}

/// The Eigen ordering builds the same graph as the component, hence the same permutation
TEST(EigenScotchOrdering, sameAsScotchNestedDissectionOrderingMethod)
{
    MatrixType matrix = gridLaplacian(12);
    const auto n = static_cast<int>(matrix.rowSize());

    sofa::type::vector<int> invPerm;
    const auto perm = computePermutation(matrix, invPerm);

    sofa::type::vector<SReal> values(matrix.colsIndex.size(), 1.);
    const Eigen::Map<const Eigen::SparseMatrix<SReal, Eigen::ColMajor>> map(
        n, n, static_cast<int>(matrix.colsIndex.size()),
        matrix.rowBegin.data(), matrix.colsIndex.data(), values.data());

    sofascotch::EigenScotchOrdering<int> eigenOrdering;
    sofascotch::EigenScotchOrdering<int>::PermutationType permutation;
    eigenOrdering(map, permutation);

    ASSERT_EQ(permutation.indices().size(), n);
    for (int i = 0; i < n; ++i)
    {
        EXPECT_EQ(permutation.indices()(i), perm[i]);
    }
}

/******************************************************************************
 * Tests common to all the Scotch ordering components
 ******************************************************************************/

namespace
{

template<class TComponent, sofascotch::ScotchOrderingAlgorithm TAlgorithm>
struct ScotchComponent
{
    using Component = TComponent;
    static constexpr sofascotch::ScotchOrderingAlgorithm Algorithm = TAlgorithm;
};

template<class T>
class ScotchOrderingComponent : public ::testing::Test
{
public:
    using Component = typename T::Component;
    static constexpr sofascotch::ScotchOrderingAlgorithm Algorithm = T::Algorithm;

    static sofa::type::vector<int> computePermutation(MatrixType& matrix, sofa::type::vector<int>& invPerm)
    {
        const auto n = static_cast<int>(matrix.rowSize());
        sofa::core::behavior::BaseOrderingMethod::SparseMatrixPattern pattern;
        pattern.matrixSize = n;
        pattern.numberOfNonZeros = static_cast<int>(matrix.colsIndex.size());
        pattern.rowBegin = matrix.rowBegin.data();
        pattern.colsIndex = matrix.colsIndex.data();

        const auto ordering = sofa::core::objectmodel::New<Component>();
        sofa::type::vector<int> perm(n);
        invPerm.resize(n);
        ordering->computePermutation(pattern, perm.data(), invPerm.data());
        return perm;
    }
};

using ScotchComponents = ::testing::Types<
    ScotchComponent<sofascotch::ScotchNestedDissectionOrderingMethod, sofascotch::ScotchOrderingAlgorithm::NestedDissection>,
    ScotchComponent<sofascotch::ScotchMinimumDegreeOrderingMethod, sofascotch::ScotchOrderingAlgorithm::MinimumDegree>,
    ScotchComponent<sofascotch::ScotchMinimumFillOrderingMethod, sofascotch::ScotchOrderingAlgorithm::MinimumFill>,
    ScotchComponent<sofascotch::ScotchGibbsPooleStockmeyerOrderingMethod, sofascotch::ScotchOrderingAlgorithm::GibbsPooleStockmeyer>
>;

MatrixType tridiagonalMatrix(const int n)
{
    MatrixType matrix;
    matrix.resize(n, n);
    for (int i = 0; i < n; ++i)
    {
        matrix.add(i, i, 2.);
        if (i > 0) matrix.add(i, i - 1, -1.);
        if (i < n - 1) matrix.add(i, i + 1, -1.);
    }
    matrix.compress();
    return matrix;
}

}

TYPED_TEST_SUITE(ScotchOrderingComponent, ScotchComponents);

/// The method name is the key used in the Eigen solver factories
TYPED_TEST(ScotchOrderingComponent, methodName)
{
    const auto ordering = sofa::core::objectmodel::New<typename TestFixture::Component>();
    EXPECT_EQ(ordering->methodName(), std::string(TestFixture::Component::MethodName));
    EXPECT_EQ(ordering->getOrderingAlgorithm(), TestFixture::Algorithm);
    EXPECT_EQ(ordering->d_nbThreads.getValue(), 1);
}

TYPED_TEST(ScotchOrderingComponent, validAndDeterministicPermutation)
{
    for (MatrixType matrix : { pendulumMatrix(), gridLaplacian(15) })
    {
        sofa::type::vector<int> invPerm1, invPerm2;
        const auto perm1 = TestFixture::computePermutation(matrix, invPerm1);
        const auto perm2 = TestFixture::computePermutation(matrix, invPerm2);
        expectValidPermutation(perm1, invPerm1);
        EXPECT_EQ(perm1, perm2);
        EXPECT_EQ(invPerm1, invPerm2);
    }
}

/// The component computes the permutation of its algorithm
TYPED_TEST(ScotchOrderingComponent, sameAsAlgorithm)
{
    MatrixType matrix = gridLaplacian(15);
    const auto n = static_cast<int>(matrix.rowSize());
    sofa::type::vector<int> xadj, adj;
    buildGraph(matrix, xadj, adj);

    sofa::type::vector<int> expectedPerm(n), expectedIperm(n);
    ASSERT_TRUE(sofascotch::computeScotchOrdering(TestFixture::Algorithm, n, xadj.data(), adj.data(),
        expectedPerm.data(), expectedIperm.data()));

    sofa::type::vector<int> invPerm;
    const auto perm = TestFixture::computePermutation(matrix, invPerm);
    EXPECT_EQ(perm, expectedPerm);
    EXPECT_EQ(invPerm, expectedIperm);
}

/// The factor of a tridiagonal matrix has no fill-in with any of these orderings
TYPED_TEST(ScotchOrderingComponent, noFillInOnTridiagonalMatrix)
{
    const int n = 60;
    MatrixType matrix = tridiagonalMatrix(n);
    const auto ordering = sofa::core::objectmodel::New<typename TestFixture::Component>();
    EXPECT_EQ(factorNonZeros(matrix, ordering.get()), n - 1);
}

/// SparseLDLSolver gives the same solution with every ordering
TYPED_TEST(ScotchOrderingComponent, SparseLDLSolverSolution)
{
    MatrixType matrix = gridLaplacian(12);
    const auto n = static_cast<int>(matrix.rowSize());

    const LDLSolver::SPtr solver = sofa::core::objectmodel::New<LDLSolver>();
    const auto ordering = sofa::core::objectmodel::New<typename TestFixture::Component>();
    solver->l_orderingMethod.set(ordering.get());
    solver->init();

    VectorType expected(n), b(n), x(n);
    for (int i = 0; i < n; ++i)
    {
        expected[i] = static_cast<SReal>(i % 5) - 2.;
    }
    matrix.mul(b, expected);

    solver->invert(matrix);
    solver->solve(matrix, x, b);
    for (int i = 0; i < n; ++i)
    {
        EXPECT_NEAR(x[i], expected[i], 1e-10);
    }
}

/// Each ordering is registered in the Eigen solvers under the name of its
/// method, and the Eigen solver uses the same algorithm as the component
TYPED_TEST(ScotchOrderingComponent, EigenSimplicialLDLT)
{
    sofascotch::initializePlugin();

    using EigenSolver = sofa::component::linearsolver::direct::EigenSimplicialLDLT<SReal>;
    const EigenSolver::SPtr solver = sofa::core::objectmodel::New<EigenSolver>();
    const auto ordering = sofa::core::objectmodel::New<typename TestFixture::Component>();
    solver->l_orderingMethod.set(ordering.get());
    solver->init();

    MatrixType matrix = gridLaplacian(10);
    const auto n = static_cast<int>(matrix.rowSize());
    VectorType expected(n), b(n), x(n);
    for (int i = 0; i < n; ++i)
    {
        expected[i] = static_cast<SReal>(i % 7) - 3.;
    }
    matrix.mul(b, expected);

    solver->invert(matrix);
    EXPECT_NE(solver->d_componentState.getValue(), sofa::core::objectmodel::ComponentState::Invalid);
    solver->solve(matrix, x, b);
    for (int i = 0; i < n; ++i)
    {
        EXPECT_NEAR(x[i], expected[i], 1e-10);
    }

    // the Eigen ordering gives the same permutation as the component
    sofa::type::vector<int> invPerm;
    const auto perm = TestFixture::computePermutation(matrix, invPerm);
    sofa::type::vector<SReal> values(matrix.colsIndex.size(), 1.);
    const Eigen::Map<const Eigen::SparseMatrix<SReal, Eigen::ColMajor>> map(
        n, n, static_cast<int>(matrix.colsIndex.size()),
        matrix.rowBegin.data(), matrix.colsIndex.data(), values.data());
    sofascotch::EigenScotchOrdering<int, TestFixture::Algorithm> eigenOrdering;
    typename sofascotch::EigenScotchOrdering<int, TestFixture::Algorithm>::PermutationType permutation;
    eigenOrdering(map, permutation);
    ASSERT_EQ(permutation.indices().size(), n);
    for (int i = 0; i < n; ++i)
    {
        EXPECT_EQ(permutation.indices()(i), perm[i]);
    }
}
