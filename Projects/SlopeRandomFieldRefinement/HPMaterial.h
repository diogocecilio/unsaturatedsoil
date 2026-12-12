/**
 * @file HPMaterial.h
 * @brief Material for the hp refinement.
 *
 * The integration rule of each element comes from its order of u, order 2 (p_u - 1) (3 points in P2, 6 in P3, 12 in
 * P4), like the SlopeMat of Common. With the fixed order (SetIntegrationOrder), a P3 element would be integrated with
 * the rule of a P2.
 * Generic: TBase is any material of UnsatModel (u-p or unsaturated, with any plastic law), and HPMaterial<TBase> takes
 * its place as the TMat of UnsatModel and of UnsatAnalysis. Everything else (BCs, memory, PlasticModel(),
 * SetGravityFactor...) is that of TBase.
 */
#pragma once

#include "pzvec.h"

#include <algorithm>

class TPZMaterial;

/**
 * @brief Material whose integration rule follows the order of u of each element
 * @tparam TBase Base material (any material of UnsatModel)
 */
template <class TBase>
class HPMaterial : public TBase {
public:
    using TBase::TBase; // the same constructors as the base material

    /**
     * @brief Integration rule order of an element: max(2, 2 (p_u - 1)). The number of integration points (and of memory
     * items) of each element comes from here when the multiphysics mesh is assembled
     * @param elPMaxOrder elPMaxOrder[0]: the largest order of u in the element (space 0)
     * @return Order of the integration rule
     */
    int IntegrationRuleOrder(const TPZVec<int> &elPMaxOrder) const override
    {
        return std::max(2, 2 * (elPMaxOrder[0] - 1));
    }

    /**
     * @brief Copy that is still an HPMaterial (otherwise a copy made by NeoPZ would lose the rule)
     * @return New copy of the material
     */
    TPZMaterial *NewMaterial() const override { return new HPMaterial(*this); }
};
