/**
 * @file UnsatModel.h
 * @brief Model of a NeoPZ poro-elastoplastic problem: geometric mesh, domain material, boundary conditions and
 * multiphysics computational mesh.
 *
 * Generic in the material TMat, which already carries the plastic law TPlastic (Mohr-Coulomb, Modified Cam Clay, ...):
 *   saturated u-p              TPZMatPoroElastoPlasticUP<TPlastic>   spaces u, p_w
 *   unsaturated u-p_w-p_a      TPZMatUnsaturatedUPwPa<TPlastic>      spaces u, p_w, p_a
 * What belongs to a problem (mesh ids, soil data, boundary pressures) stays outside the class, in main.
 * The accepted materials are at the end of UnsatModel.cpp (one line per material).
 */
#pragma once // the Common has a SlopeModel.h with the guard SLOPEMODEL_H; here there is no named guard

#include "TPZMultiphysicsCompMesh.h"
#include "TPZMatTypes.h" // ForcingFunctionBCType
#include "pzgmesh.h"
#include "pzgeoel.h"
#include "pzinterpolationspace.h"
#include "pzmultiphysicselement.h"
#include "pzquad.h" // TPZIntPoints
#include "pzerror.h"

#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

/**
 * @brief A space of the formulation: the displacement (nstate = 2) or a pressure (nstate = 1), with its polynomial
 * order.
 */
struct UnsatField {
    int nstate = 1;
    int order = 1;
};

/**
 * @brief Model of a poro-elastoplastic problem: geometric mesh, domain material, boundary conditions and
 * multiphysics computational mesh.
 * @tparam TMat Domain material (it already carries the plastic law).
 */
template <class TMat>
class UnsatModel {
public:
    /**
     * @brief Dirichlet condition, imposed by the analysis (eliminated equations): the space (0 = u, 1 = p_w,
     * 2 = p_a), the prescribed components and the value f(x) of each one (without f: zero).
     */
    struct DirichletBC {
        int id, type, field;
        std::vector<int> comps;
        ForcingFunctionBCType<STATE> f;
    };
    /** @brief Natural condition (traction, flow): only the material contributes. */
    struct NaturalBC {
        int id, type;
        TPZManVector<STATE, 3> val2;
        ForcingFunctionBCType<STATE> f;
    };

    /** @brief Default constructor. */
    UnsatModel() = default;
    /** @brief Destructor: deletes the meshes (the class owns them). */
    ~UnsatModel();
    /** @brief Copy is deleted: the class owns the meshes, and a copy would delete the same meshes twice. */
    UnsatModel(const UnsatModel &) = delete;
    /** @brief Copy assignment is deleted (see the copy constructor). */
    UnsatModel &operator=(const UnsatModel &) = delete;

    /** @name Geometric mesh
     * @{ */
    /**
     * @brief Reads the .msh of gmsh; names[dim][physical group name] = material id (dim 2: domain, dim 1: boundaries).
     * @param file Name of the .msh file
     * @param names Table of material ids by dimension and physical group name
     */
    void ReadGeoMesh(const std::string &file, TPZManVector<std::map<std::string, int>, 4> names);
    /**
     * @brief Uses a ready mesh (e.g. that of a refinement level); the class becomes its owner.
     * @param gmesh Geometric mesh
     */
    void SetGeoMesh(TPZGeoMesh *gmesh) { fGMesh = gmesh; }
    /**
     * @brief Twin with id newid over each element of boundary id, so that the boundary can have two BCs (e.g. u_x = 0
     * and p). Before CreateCompMesh.
     * @param id Material id of the boundary
     * @param newid Material id of the twin elements
     */
    void DuplicateBoundary(int id, int newid);
    /** @} */

    /** @name Material and boundary conditions (the problem decides which)
     * @{ */
    /**
     * @brief Domain material, created by the problem with new (plastic law and parameters); the computational mesh
     * becomes its owner.
     * @param mat Domain material
     */
    void SetMaterial(TMat *mat) { fMat = mat; }
    /**
     * @brief Adds a Dirichlet condition. E.g. fixed base: AddDirichletBC(bcBase, TMat::EDirichletU, 0, {0, 1}).
     * @param id Material id of the boundary
     * @param type Boundary condition type of the material
     * @param field Space of the condition (0 = u, 1 = p_w, 2 = p_a)
     * @param comps Prescribed components
     * @param f Value f(x) of each component (default: zero)
     */
    void AddDirichletBC(int id, int type, int field, const std::vector<int> &comps,
                        const ForcingFunctionBCType<STATE> &f = {})
    {
        fDirichlet.push_back({id, type, field, comps, f});
    }
    /**
     * @brief Adds a natural condition. E.g. traction: AddNaturalBC(bcTopo, TMat::ENeumannU, {0., -10.}).
     * @param id Material id of the boundary
     * @param type Boundary condition type of the material
     * @param val2 Values of the condition
     * @param f Value as a function of x (default: none)
     */
    void AddNaturalBC(int id, int type, const TPZVec<STATE> &val2, const ForcingFunctionBCType<STATE> &f = {})
    {
        fNatural.push_back({id, type, TPZManVector<STATE, 3>(val2), f});
    }
    /** @} */

    /** @name Computational mesh
     * @{ */
    /**
     * @brief Creates the multiphysics computational mesh.
     * @param fields One item per space, in the order of the material: u-p {{2, 2}, {1, 1}}, u-p_w-p_a
     * {{2, 2}, {1, 1}, {1, 1}}.
     * @param ordens Order of u of each element, by geometric index (p refinement); empty: fields[0].order everywhere
     */
    void CreateCompMesh(const std::vector<UnsatField> &fields, const std::vector<int> &ordens = {});
    /** @} */

    /** @name Refinement
     * @{ */
    /**
     * @brief New conforming geometric mesh (the analysis does not accept hanging nodes), with the marked elements
     * divided and the boundary elements (including the twins) following the edges.
     * @param marked Geometric indices of the elements to divide
     * @param pai Output: pai[i] = element of this mesh that contains element i of the new one (to carry the p order,
     * or whatever else is needed, to the next level)
     * @return The new geometric mesh
     */
    TPZGeoMesh *RefinedGeoMesh(const std::set<int64_t> &marked, std::vector<int64_t> &pai) const;
    /** @} */

    /** @name Integration points (after CreateCompMesh)
     * @{ */
    /**
     * @brief Calls f(x, mem) at each integration point of the domain: x = coordinates of the point, mem = its memory
     * item in the material (TPZElastoPlasticMem in u-p, TPZUnsaturatedMem in the unsaturated case). It serves to give
     * each point its own properties (random fields): mem.m_elastoplastic_state.fmatprop = {c, phi, psi} (phi in rad)
     * and, in the unsaturated case, mem.fKMult (k of the point = k of the material x fKMult). The rule is that of the
     * multiphysics element in the assembly, and the memory follows the order of its points.
     * @tparam F Callable type
     * @param f Function called as f(x, mem)
     */
    template <class F>
    void ForEachIntegrationPoint(F f)
    {
        for (TPZCompEl *cel : fCMesh->ElementVec()) {
            if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != fMat->Id()) continue;
            TPZGeoEl *gel = cel->Reference();
            auto *mf = dynamic_cast<TPZMultiphysicsElement *>(cel);
            if (!mf) DebugStop();
            TPZManVector<int, 3> ordens(mf->NMeshes(), 0); // the highest order of each space in the element
            for (int i = 0; i < mf->NMeshes(); i++)
                if (auto *sp = dynamic_cast<TPZInterpolationSpace *>(mf->Element(i))) ordens[i] = sp->MaxOrder();
            const int o = fMat->IntegrationRuleOrder(ordens);
            std::unique_ptr<TPZIntPoints> regra(gel->CreateSideIntegrationRule(gel->NSides() - 1, o));
            TPZManVector<int, 3> ordem(gel->Dimension(), o);
            regra->SetOrder(ordem);
            TPZManVector<int64_t> mem;
            cel->GetMemoryIndices(mem);
            if (mem.size() != regra->NPoints()) DebugStop(); // the memory does not match the rule
            for (int ip = 0; ip < regra->NPoints(); ip++) {
                TPZManVector<REAL, 3> qsi(gel->Dimension()), x(3);
                REAL w;
                regra->Point(ip, qsi, w);
                gel->X(qsi, x);
                f(x, fMat->MemItem(mem[ip]));
            }
        }
    }
    /** @} */

    /** @name Access
     * @{ */
    /** @brief Geometric mesh. */
    TPZGeoMesh *GeoMesh() { return fGMesh; }
    /** @brief Multiphysics computational mesh. */
    TPZMultiphysicsCompMesh *CompMesh() { return fCMesh; }
    /** @brief Domain material. */
    TMat *Material() { return fMat; }
    /** @brief Dirichlet conditions added so far. */
    const std::vector<DirichletBC> &DirichletBCs() const { return fDirichlet; }
    /** @brief Natural conditions added so far. */
    const std::vector<NaturalBC> &NaturalBCs() const { return fNatural; }
    /** @} */

private:
    /**
     * @brief Mesh of a single H1 space, with a null material (TPZNullMaterial) in the domain and on the boundaries,
     * for the multiphysics mesh.
     * @param field Space (number of components and order)
     * @param ordens Order of each element by geometric index (p refinement); empty: field.order everywhere
     * @return The atomic computational mesh
     */
    TPZCompMesh *CreateAtomicCompMesh(const UnsatField &field, const std::vector<int> &ordens);
    /** @brief Boundary ids with some BC (from fDirichlet and fNatural), without repetition. */
    std::set<int> BCIds() const;

    /** @brief Geometric mesh. */
    TPZGeoMesh *fGMesh = nullptr;
    /** @brief Multiphysics computational mesh. */
    TPZMultiphysicsCompMesh *fCMesh = nullptr;
    /** @brief Domain material; after CreateCompMesh it lives inside fCMesh (which deletes it). */
    TMat *fMat = nullptr;
    /** @brief Dirichlet conditions. */
    std::vector<DirichletBC> fDirichlet;
    /** @brief Natural conditions. */
    std::vector<NaturalBC> fNatural;
};
