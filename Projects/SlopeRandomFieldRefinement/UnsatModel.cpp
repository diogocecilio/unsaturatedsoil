/**
 * @file UnsatModel.cpp
 * @brief Implementation of UnsatModel: geometric mesh, multiphysics computational mesh and conforming h refinement,
 * with the explicit instantiations for the accepted materials.
 */

#include "UnsatModel.h"

#include "TPZGmshReader.h"
#include "TPZNullMaterial.h"
#include "pzgeoelbc.h"
#include "pzintel.h" // TPZInterpolatedElement (PRefine)
#include "pzerror.h"

#include <algorithm>
#include <array>
#include <functional>
#include <map>

// materials of the instantiations at the end of the file
#include "Plasticity/TPZElasticResponse.h"
#include "Plasticity/TPZMatPoroElastoPlasticUP.h"
#include "Plasticity/TPZMatUnsaturatedUPwPa.h"
#include "Plasticity/TPZPlasticStepModifiedCamClay.h"
#include "Plasticity/TPZPlasticStepVoigt.h"
#include "Plasticity/TPZYCMohrCoulombPV2.h"
#include "HPMaterial.h"

// The multiphysics mesh owns the material and the BCs (deleted together), but not the atomic ones; the geometric
// mesh goes last, because the computational elements point to the geometric ones
template <class TMat>
UnsatModel<TMat>::~UnsatModel()
{
    if (fCMesh) {
        TPZManVector<TPZCompMesh *, 3> atomicas = fCMesh->MeshVector(); // copy: after the delete the vector is gone
        delete fCMesh;
        for (TPZCompMesh *m : atomicas) delete m;
    } else {
        delete fMat; // given, but the computational mesh was not created: it still belongs to the class
    }
    delete fGMesh;
}

template <class TMat>
void UnsatModel<TMat>::ReadGeoMesh(const std::string &file, TPZManVector<std::map<std::string, int>, 4> names)
{
    // TODO (step A): its ReadSlopeMesh of main.cpp, with the names table coming from outside
    // (TPZGmshReader::SetDimNamePhysical and GeometricGmshMesh; stop if some element is left with an id without a name)
    DebugStop(); // not implemented yet
}

template <class TMat>
void UnsatModel<TMat>::DuplicateBoundary(int id, int newid)
{
    // TODO (step A): TPZGeoElBC(gel, gel->NSides() - 1, newid) on each element with the id. The twins enter at the end
    // of the element list: go only through those that already existed
    DebugStop(); // not implemented yet
}

template <class TMat>
std::set<int> UnsatModel<TMat>::BCIds() const
{
    std::set<int> ids;
    for (const DirichletBC &bc : fDirichlet) ids.insert(bc.id);
    for (const NaturalBC &bc : fNatural) ids.insert(bc.id);
    return ids;
}

// Mesh of a single space (u, p_w or p_a): the null material only says how many components (nstate) and where there
// are elements. All the physics stays in fMat, in the multiphysics mesh
template <class TMat>
TPZCompMesh *UnsatModel<TMat>::CreateAtomicCompMesh(const UnsatField &field, const std::vector<int> &ordens)
{
    const int dim = fGMesh->Dimension();
    auto *cmesh = new TPZCompMesh(fGMesh);
    cmesh->SetDimModel(dim);
    cmesh->SetDefaultOrder(field.order);
    cmesh->SetAllCreateFunctionsContinuous(); // H1
    auto *mat = new TPZNullMaterial<STATE>(fMat->Id(), dim, field.nstate);
    cmesh->InsertMaterialObject(mat);
    TPZFMatrix<STATE> val1(field.nstate, field.nstate, 0.);
    TPZManVector<STATE, 3> val2(field.nstate, 0.);
    for (int id : BCIds()) cmesh->InsertMaterialObject(mat->CreateBC(mat, id, 0, val1, val2)); // only for the id to exist
    cmesh->AutoBuild(); // one computational element for each geometric element with a known id
    if (!ordens.empty()) { // p refinement: own order in the domain elements
        for (TPZCompEl *cel : cmesh->ElementVec()) {
            if (!cel || cel->Reference()->MaterialId() != fMat->Id()) continue;
            const int o = ordens[cel->Reference()->Index()];
            if (o != field.order) dynamic_cast<TPZInterpolatedElement *>(cel)->PRefine(o); // adjusts neighbour sides
        }
        cmesh->ExpandSolution();
    }
    return cmesh;
}

// Multiphysics mesh from what the problem gave: fMat (domain), fDirichlet and fNatural (boundaries).
// One BC of the material per id. The analysis imposes Dirichlet (eliminated equations), so the Dirichlet BC in the
// material only marks the boundary; the natural one (traction, flow) is integrated by the material, and it has
// priority on the id
template <class TMat>
void UnsatModel<TMat>::CreateCompMesh(const std::vector<UnsatField> &fields, const std::vector<int> &ordens)
{
    if (!fGMesh || !fMat || fCMesh) DebugStop(); // no geo mesh or material, or comp mesh already exists

    // 1. one atomic mesh per space; p refinement (ordens) only in the displacement (space 0)
    const int nfields = fields.size();
    TPZManVector<TPZCompMesh *, 3> meshvec(nfields);
    for (int i = 0; i < nfields; i++) meshvec[i] = CreateAtomicCompMesh(fields[i], i == 0 ? ordens : std::vector<int>());

    // 2. multiphysics mesh with the domain material and the BCs
    fCMesh = new TPZMultiphysicsCompMesh(fGMesh);
    fCMesh->SetDimModel(fGMesh->Dimension());
    fCMesh->InsertMaterialObject(fMat);
    const int nstate = fMat->NStateVariables(); // displacement components: val1 and val2 have this size
    std::set<int> criados;
    for (const NaturalBC &bc : fNatural) {
        if (criados.count(bc.id)) DebugStop(); // two natural BCs on the same id: join them into one
        TPZFMatrix<STATE> val1(nstate, nstate, 0.);
        TPZManVector<STATE, 3> val2(nstate, 0.);
        for (int i = 0; i < nstate && i < bc.val2.size(); i++) val2[i] = bc.val2[i];
        auto *bnd = fMat->CreateBC(fMat, bc.id, bc.type, val1, val2);
        if (bc.f) bnd->SetForcingFunctionBC(bc.f);
        fCMesh->InsertMaterialObject(bnd);
        criados.insert(bc.id);
    }
    for (const DirichletBC &bc : fDirichlet) {
        if (criados.count(bc.id)) continue; // the id already has a BC in the material (the first entry or a natural one)
        // boundary mark with value zero; the real value (bc.f) is read by the analysis from fDirichlet. In u-p,
        // EDirichletUDirectional fixes only the components with val1(c, c) = 1 (penalty, if the analysis does not eliminate)
        TPZFMatrix<STATE> val1(nstate, nstate, 0.);
        if (bc.field == 0)
            for (int c : bc.comps) val1(c, c) = 1.;
        TPZManVector<STATE, 3> val2(nstate, 0.);
        fCMesh->InsertMaterialObject(fMat->CreateBC(fMat, bc.id, bc.type, val1, val2));
        criados.insert(bc.id);
    }

    // 3. active spaces and multiphysics elements; only the domain has memory (integration points)
    TPZManVector<int, 3> active(nfields, 1);
    fCMesh->BuildMultiphysicsSpaceWithMemory(active, meshvec, {fMat->Id()}, criados);
}

// Conforming h refinement by bisection of the longest edge (Rivara), like RefineMarked of the Common:
//  - each marked triangle is divided twice: the size drops by half;
//  - a triangle is only divided by its longest edge. If the neighbour across that edge has another longest edge, the
//    neighbour is divided first (recursively), until the edge is the longest on both sides; then both are divided
//    together, by the same midpoint, and no hanging node is left;
//  - the boundary (1D) elements of a divided edge become two, with the same id and the same orientation.
// The new mesh is flat (no hierarchy): first the triangles (those that did not change, in the old order, and then the
// children, in the order they were born), then the boundary elements, in the order of the edges. The old nodes keep
// their index; the new ones (midpoints) come at the end. pai[i] = element of the current mesh that contains element i
// of the new one
template <class TMat>
TPZGeoMesh *UnsatModel<TMat>::RefinedGeoMesh(const std::set<int64_t> &marked, std::vector<int64_t> &pai) const
{
    using Edge = std::pair<int64_t, int64_t>; // nodes in increasing order: the same key for both sides of the edge
    auto chave = [](int64_t a, int64_t b) { return Edge(std::min(a, b), std::max(a, b)); };

    // 1. flat mesh: the nodes, the leaves of dimension 2 (triangles) and those of dimension 1 (boundary)
    std::vector<TPZManVector<REAL, 3>> nos(fGMesh->NNodes(), TPZManVector<REAL, 3>(3, 0.));
    for (int64_t i = 0; i < fGMesh->NNodes(); i++) fGMesh->NodeVec()[i].GetCoordinates(nos[i]);
    std::vector<std::array<int64_t, 3>> tri;
    std::vector<int> triId, nbis; // material id and bisections still to do
    std::vector<int64_t> triPai; // element of the current mesh the triangle came from
    std::vector<bool> vivo;
    struct Contorno {
        int id;
        int64_t pai, n0, n1; // n0 -> n1: the orientation of the original element
    };
    std::map<Edge, std::vector<Contorno>> contorno; // edge -> boundary elements on it (there may be more than one)
    for (TPZGeoEl *gel : fGMesh->ElementVec()) {
        if (!gel || gel->HasSubElement()) continue;
        if (gel->Dimension() == 2) {
            if (gel->Type() != ETriangle) DebugStop(); // the bisection is only for triangles
            tri.push_back({gel->NodeIndex(0), gel->NodeIndex(1), gel->NodeIndex(2)});
            triId.push_back(gel->MaterialId());
            triPai.push_back(gel->Index());
            nbis.push_back(marked.count(gel->Index()) ? 2 : 0);
            vivo.push_back(true);
        } else if (gel->Dimension() == 1) {
            const int64_t a = gel->NodeIndex(0), b = gel->NodeIndex(1);
            contorno[chave(a, b)].push_back({gel->MaterialId(), gel->Index(), a, b});
        }
    }

    // 2. bisections
    std::map<Edge, std::vector<int64_t>> edgeTri; // edge -> live triangles that have it (1 on the boundary, 2 inside)
    auto aresta = [&](int64_t t, int i) { return chave(tri[t][i], tri[t][(i + 1) % 3]); };
    for (int64_t t = 0; t < (int64_t)tri.size(); t++)
        for (int i = 0; i < 3; i++) edgeTri[aresta(t, i)].push_back(t);
    auto novoTri = [&](const std::array<int64_t, 3> &v, int id, int64_t p, int n) {
        tri.push_back(v);
        triId.push_back(id);
        triPai.push_back(p);
        nbis.push_back(n);
        vivo.push_back(true);
        for (int i = 0; i < 3; i++) edgeTri[aresta(tri.size() - 1, i)].push_back(tri.size() - 1);
    };
    // longest edge of t; on a tie, the one with the largest key (so the two triangles of an edge choose the same)
    auto maisLonga = [&](int64_t t) {
        int best = 0;
        REAL l2best = -1.;
        for (int i = 0; i < 3; i++) {
            const Edge e = aresta(t, i);
            REAL l2 = 0.;
            for (int c = 0; c < 3; c++) l2 += (nos[e.second][c] - nos[e.first][c]) * (nos[e.second][c] - nos[e.first][c]);
            if (l2 > l2best || (l2 == l2best && e > aresta(t, best))) best = i, l2best = l2;
        }
        return best;
    };
    auto vizinho = [&](int64_t t, const Edge &e) -> int64_t { // the other triangle of the edge (-1 on the boundary)
        for (int64_t s : edgeTri[e])
            if (s != t) return s;
        return -1;
    };
    // divides s by edge e at node mid: (a, mid, c) and (mid, b, c) keep the orientation; children inherit id, parent
    auto divide = [&](int64_t s, const Edge &e, int64_t mid) {
        const std::array<int64_t, 3> v = tri[s];
        int i = 0;
        while (aresta(s, i) != e) i++;
        for (int j = 0; j < 3; j++) {
            auto &lista = edgeTri[aresta(s, j)];
            lista.erase(std::find(lista.begin(), lista.end(), s));
        }
        vivo[s] = false;
        const int n = std::max(nbis[s] - 1, 0);
        novoTri({v[i], mid, v[(i + 2) % 3]}, triId[s], triPai[s], n);
        novoTri({mid, v[(i + 1) % 3], v[(i + 2) % 3]}, triId[s], triPai[s], n);
    };
    std::function<void(int64_t)> bisecta = [&](int64_t t) {
        Edge e;
        int64_t n;
        for (;;) { // the neighbour across the longest edge must have that same edge as its longest
            e = aresta(t, maisLonga(t));
            n = vizinho(t, e);
            if (n < 0 || aresta(n, maisLonga(n)) == e) break;
            bisecta(n);
            if (!vivo[t]) return; // t was already divided on the way (children inherited the pending bisections)
        }
        const int64_t mid = nos.size();
        TPZManVector<REAL, 3> xm(3);
        for (int c = 0; c < 3; c++) xm[c] = 0.5 * (nos[e.first][c] + nos[e.second][c]);
        nos.push_back(xm);
        divide(t, e, mid);
        if (n >= 0) divide(n, e, mid);
        auto it = contorno.find(e);
        if (it != contorno.end()) { // boundary edge: each of its elements becomes two
            const std::vector<Contorno> lista = it->second;
            contorno.erase(it);
            for (const Contorno &c : lista) {
                contorno[chave(c.n0, mid)].push_back({c.id, c.pai, c.n0, mid});
                contorno[chave(mid, c.n1)].push_back({c.id, c.pai, mid, c.n1});
            }
        }
    };
    for (bool denovo = true; denovo;) { // until no live triangle has a pending bisection
        denovo = false;
        for (int64_t t = 0; t < (int64_t)tri.size(); t++)
            if (vivo[t] && nbis[t] > 0) bisecta(t), denovo = true;
    }

    // 3. new mesh: live triangles and then the boundaries; the parent of each element
    auto *g = new TPZGeoMesh;
    g->SetDimension(fGMesh->Dimension());
    g->NodeVec().Resize(nos.size());
    for (size_t i = 0; i < nos.size(); i++) g->NodeVec()[i].Initialize(nos[i], *g);
    pai.clear();
    int64_t index;
    for (size_t t = 0; t < tri.size(); t++) {
        if (!vivo[t]) continue;
        TPZManVector<int64_t, 3> v({tri[t][0], tri[t][1], tri[t][2]});
        g->CreateGeoElement(ETriangle, v, triId[t], index);
        pai.push_back(triPai[t]);
    }
    for (const auto &[e, lista] : contorno)
        for (const Contorno &c : lista) {
            TPZManVector<int64_t, 2> v({c.n0, c.n1});
            g->CreateGeoElement(EOned, v, c.id, index);
            pai.push_back(c.pai);
        }
    g->BuildConnectivity();
    return g;
}

// ---- accepted materials: one line per material. NeoPZ only compiles these materials (end of
// TPZMatPoroElastoPlasticUP.cpp and TPZMatUnsaturatedUPwPa.cpp). All the lines compile the same code: if a function
// uses something that only one material has, it does not compile here, and that piece has to come from the problem
// (from main)
#include "Plasticity/TPZPlasticStepPV.h"
#include "Plasticity/TPZYCMohrCoulombPV.h"
using TMC = TPZPlasticStepVoigt<TPZYCMohrCoulombPV2, TPZElasticResponse>;
template class UnsatModel<TPZMatPoroElastoPlasticUP<TMC, TPZElastoPlasticMem>>;                           // u-p, Mohr-Coulomb
template class UnsatModel<TPZMatPoroElastoPlasticUP<TPZPlasticStepModifiedCamClay, TPZElastoPlasticMem>>; // u-p, Cam Clay
template class UnsatModel<TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>>; // u-p_w-p_a, Mohr-Coulomb
// the same with the hp integration rule (HPMaterial.h)
template class UnsatModel<HPMaterial<TPZMatPoroElastoPlasticUP<TMC, TPZElastoPlasticMem>>>;
template class UnsatModel<HPMaterial<TPZMatPoroElastoPlasticUP<TPZPlasticStepModifiedCamClay, TPZElastoPlasticMem>>>;
template class UnsatModel<HPMaterial<TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>>>;
// u-p_w-p_a with the PV Mohr-Coulomb, which accepts dilatancy psi != phi (PV2 is associated only): Projects/Cho2016
template class UnsatModel<HPMaterial<TPZMatUnsaturatedUPwPa<TPZPlasticStepPV<TPZYCMohrCoulombPV, TPZElasticResponse>, TPZUnsaturatedMem>>>;
