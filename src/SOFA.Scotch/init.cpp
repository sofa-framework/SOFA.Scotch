#include <SOFA.Scotch/init.h>
#include <SOFA.Scotch/EigenScotchOrdering.h>
#include <SOFA.Scotch/ScotchGibbsPooleStockmeyerOrderingMethod.h>
#include <SOFA.Scotch/ScotchMinimumDegreeOrderingMethod.h>
#include <SOFA.Scotch/ScotchMinimumFillOrderingMethod.h>
#include <SOFA.Scotch/ScotchNestedDissectionOrderingMethod.h>
#include <sofa/component/linearsolver/direct/EigenSolverFactory.h>
#include <sofa/core/ObjectFactory.h>
#include <sofa/helper/system/PluginManager.h>

namespace sofascotch
{

extern void registerScotchNestedDissectionOrderingMethod(sofa::core::ObjectFactory* factory);
extern void registerScotchMinimumDegreeOrderingMethod(sofa::core::ObjectFactory* factory);
extern void registerScotchMinimumFillOrderingMethod(sofa::core::ObjectFactory* factory);
extern void registerScotchGibbsPooleStockmeyerOrderingMethod(sofa::core::ObjectFactory* factory);

namespace
{

template<class EigenSolverFactory, class Scalar, class Component, ScotchOrderingAlgorithm Algorithm>
void registerOrderingMethod()
{
    // the key is the name of the method of the component, so that an Eigen
    // solver linked to the component uses the same algorithm
    EigenSolverFactory::template registerSolver<EigenScotchOrdering<int, Algorithm>, Scalar>(
        std::string(Component::MethodName));
}

template<class EigenSolverFactory, class Scalar>
void registerOrderingMethods()
{
    registerOrderingMethod<EigenSolverFactory, Scalar, ScotchNestedDissectionOrderingMethod,
        ScotchOrderingAlgorithm::NestedDissection>();
    registerOrderingMethod<EigenSolverFactory, Scalar, ScotchMinimumDegreeOrderingMethod,
        ScotchOrderingAlgorithm::MinimumDegree>();
    registerOrderingMethod<EigenSolverFactory, Scalar, ScotchMinimumFillOrderingMethod,
        ScotchOrderingAlgorithm::MinimumFill>();
    registerOrderingMethod<EigenSolverFactory, Scalar, ScotchGibbsPooleStockmeyerOrderingMethod,
        ScotchOrderingAlgorithm::GibbsPooleStockmeyer>();
}

template<class Scalar>
void registerOrderingMethods()
{
    using namespace sofa::component::linearsolver::direct;
    registerOrderingMethods<MainSimplicialLDLTFactory, Scalar>();
    registerOrderingMethods<MainSimplicialLLTFactory, Scalar>();
    registerOrderingMethods<MainLUFactory, Scalar>();
    registerOrderingMethods<MainQRFactory, Scalar>();
}

}

void initializePlugin()
{
    // make sure that this plugin is registered into the PluginManager
    sofa::helper::system::PluginManager::getInstance().registerPlugin(MODULE_NAME);

    static bool first = true;
    if (first) {
        first = false;

        // Make the Scotch ordering available to the Eigen-based direct solvers
        registerOrderingMethods<float>();
        registerOrderingMethods<double>();
    }
}

}

extern "C"
{
    SOFA_SCOTCH_API void initExternalModule()
    {
        sofascotch::initializePlugin();
    }

    SOFA_SCOTCH_API const char* getModuleName()
    {
        return sofascotch::MODULE_NAME;
    }

    SOFA_SCOTCH_API const char* getModuleVersion()
    {
        return sofascotch::MODULE_VERSION;
    }

    SOFA_SCOTCH_API const char* getModuleLicense()
    {
        return "LGPL";
    }

    SOFA_SCOTCH_API const char* getModuleDescription()
    {
        return "Fill-reducing ordering methods based on the Scotch library";
    }

    SOFA_SCOTCH_API void registerObjects(sofa::core::ObjectFactory* factory)
    {
        sofascotch::registerScotchNestedDissectionOrderingMethod(factory);
        sofascotch::registerScotchMinimumDegreeOrderingMethod(factory);
        sofascotch::registerScotchMinimumFillOrderingMethod(factory);
        sofascotch::registerScotchGibbsPooleStockmeyerOrderingMethod(factory);
    }
}
