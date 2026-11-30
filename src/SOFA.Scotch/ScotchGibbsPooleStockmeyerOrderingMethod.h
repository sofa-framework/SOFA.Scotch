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

#include <SOFA.Scotch/BaseScotchOrderingMethod.h>
#include <string_view>

namespace sofascotch
{

/**
 * Bandwidth-reducing ordering based on the Gibbs-Poole-Stockmeyer algorithm
 * implemented in the Scotch library, applied on the whole graph. The permuted
 * matrix is banded: it suits long and thin objects, but it produces much more
 * fill-in than the nested dissection on bulky 3D objects.
 */
class SOFA_SCOTCH_API ScotchGibbsPooleStockmeyerOrderingMethod : public BaseScotchOrderingMethod
{
public:
    SOFA_CLASS(ScotchGibbsPooleStockmeyerOrderingMethod, BaseScotchOrderingMethod);

    /// Name of the method, also used as a key in the factories of the Eigen solvers
    static constexpr std::string_view MethodName = "ScotchGibbsPooleStockmeyer";

    std::string methodName() const override;
    ScotchOrderingAlgorithm getOrderingAlgorithm() const override;
};

}
