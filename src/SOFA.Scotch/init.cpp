#include <SOFA.Scotch/init.h>
#include <sofa/core/ObjectFactory.h>

namespace sofascotch
{

void initializePlugin() 
{
    static bool first = true;
    if (first) {
        first = false;
        // Register components here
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
        return "SOFA plugin for SOFA.Scotch";
    }
}
