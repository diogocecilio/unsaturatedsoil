/**
 * @file UnsatQ8.h
 * @brief Eight-node quadrilaterals for the u - p_w - p_a model: u with the 8 functions of the serendipity element (Q8),
 * p_w and p_a bilinear on the 4 vertices (Q4).
 *
 * Mesh, spaces and analysis of the verification problems of the article (projects TerzaguiMandel,
 * UnsaturatedConsolidation and LiakopoulosColumn). The material is TPZMatUnsaturatedUPwPa as it is: its lumped storage
 * only acts on triangles, so here the storage is consistent (integrated at the Gauss points).
 */
#ifndef UNSATQ8_H
#define UNSATQ8_H

#include "UnsatAnalysis.h"

#include "TPZBndCondT.h"
#include "pzintel.h"
#include "tpzquadraticline.h"
#include "tpzquadraticquad.h"

#include <algorithm>
#include <functional>
#include <map>
#include <memory>

/**
 * @brief One 8-node quadrilateral per cell of the grid xs x ys (material 1); 3-node lines on the boundary (ids of EBnd)
 * @param xs Abscissas of the grid
 * @param ys Ordinates of the grid
 * @return The new geometric mesh
 */
inline TPZGeoMesh *Q8Mesh(const std::vector<REAL> &xs, const std::vector<REAL> &ys) {
    auto *gmesh = new TPZGeoMesh();
    gmesh->SetDimension(2);
    const int nx = int(xs.size()) - 1, ny = int(ys.size()) - 1;
    // coordinates of the grid with the mid-side points: even index = vertex, odd index = middle
    auto coord = [](const std::vector<REAL> &v, int i) { return i % 2 ? 0.5 * (v[i / 2] + v[i / 2 + 1]) : v[i / 2]; };
    std::map<std::pair<int, int>, int64_t> node;
    for (int i = 0; i <= 2 * nx; ++i)
        for (int j = 0; j <= 2 * ny; ++j) {
            if (i % 2 && j % 2) continue; // no node at the centre of the element
            const int64_t k = gmesh->NodeVec().AllocateNewElement();
            TPZManVector<REAL, 3> x = {coord(xs, i), coord(ys, j), 0.};
            gmesh->NodeVec()[k] = TPZGeoNode(k, x, *gmesh);
            node[{i, j}] = k;
        }
    for (int i = 0; i < 2 * nx; i += 2)
        for (int j = 0; j < 2 * ny; j += 2) {
            // the 4 vertices (counterclockwise), then the middles of the sides 0-1, 1-2, 2-3 and 3-0
            TPZManVector<int64_t, 8> n = {node[{i, j}],     node[{i + 2, j}],     node[{i + 2, j + 2}], node[{i, j + 2}],
                                          node[{i + 1, j}], node[{i + 2, j + 1}], node[{i + 1, j + 2}], node[{i, j + 1}]};
            new TPZGeoElRefPattern<pzgeom::TPZQuadraticQuad>(n, 1, *gmesh);
        }
    auto line = [&](std::pair<int, int> a, std::pair<int, int> b, int id) {
        TPZManVector<int64_t, 3> n = {node[a], node[b], node[{(a.first + b.first) / 2, (a.second + b.second) / 2}]};
        new TPZGeoElRefPattern<pzgeom::TPZQuadraticLine>(n, id, *gmesh);
    };
    for (int i = 0; i < 2 * nx; i += 2) line({i, 0}, {i + 2, 0}, EBase), line({i + 2, 2 * ny}, {i, 2 * ny}, ETop);
    for (int j = 0; j < 2 * ny; j += 2) line({2 * nx, j}, {2 * nx, j + 2}, ERight), line({0, j + 2}, {0, j}, ELeft);
    gmesh->BuildConnectivity();
    return gmesh;
}

/**
 * @brief Displacement space. The hierarchical base of order 2 of NeoPZ has 9 functions in a quadrilateral: 4 of the
 * vertices, 4 of the sides and 1 of the interior (side 8). With order 1 the interior has no function and the 8 of the
 * 8-node element are left: the one of a side, (1 - xi^2)(1 - eta)/2, is the function of its mid-side node
 * @param gmesh Geometric mesh of Q8 elements
 * @return The new computational mesh of the displacement
 */
inline TPZCompMesh *Q8Displacement(TPZGeoMesh *gmesh) {
    TPZCompMesh *cmesh = AtomicMesh(gmesh, 2, 2);
    for (int64_t i = 0; i < cmesh->NElements(); ++i) {
        auto *cel = dynamic_cast<TPZInterpolatedElement *>(cmesh->Element(i));
        if (!cel || cel->Dimension() != 2) continue;
        cel->SetSideOrder(cel->Reference()->NSides() - 1, 1);
        if (cel->NShapeF() != 8) DebugStop();
    }
    cmesh->ExpandSolution();
    return cmesh;
}

/** @brief The multiphysics mesh u (Q8) - p_w (Q4) - p_a (Q4) of one material and its analysis */
struct UnsatProblemQ8 {
    /** @brief Geometric mesh */
    TPZGeoMesh *gmesh;
    /** @brief Multiphysics mesh */
    TPZMultiphysicsCompMesh *mphys;
    /** @brief Analysis */
    std::unique_ptr<UnsatAnalysis> an;

    /**
     * @brief Constructor: builds the meshes, the material and the analysis
     * @param xs Abscissas of the grid
     * @param ys Ordinates of the grid
     * @param p Parameters of the soil
     * @param fixU {u_x fixed, u_y fixed} of each boundary
     * @param traction Vertical traction on the top (kPa)
     */
    UnsatProblemQ8(const std::vector<REAL> &xs, const std::vector<REAL> &ys, const UnsatParams &p,
                   const std::map<int, std::array<bool, 2>> &fixU, REAL traction = 0.) {
        gmesh = Q8Mesh(xs, ys);
        TPZManVector<TPZCompMesh *, 3> meshes = {Q8Displacement(gmesh), AtomicMesh(gmesh, 1, 1), AtomicMesh(gmesh, 1, 1)};
        mphys = new TPZMultiphysicsCompMesh(gmesh);
        mphys->SetDimModel(2);
        TUnsat *mat = UnsatMaterial(1, p);
        mat->SetIntegrationOrder(5); // 3 x 3 Gauss points
        mphys->InsertMaterialObject(mat);
        const std::set<int> domain = {1}, boundary = {EBase, ERight, ETop, ELeft};
        TPZFMatrix<STATE> val1(2, 2, 0.);
        for (int id : boundary) {
            TPZManVector<STATE, 2> val2 = {0., id == ETop ? traction : 0.};
            mphys->InsertMaterialObject(
                mat->CreateBC(mat, id, id == ETop ? TUnsat::ENeumannU : TUnsat::EDirichletU, val1, val2));
        }
        TPZManVector<int, 3> active(3, 1);
        mphys->BuildMultiphysicsSpaceWithMemory(active, meshes, domain, boundary);
        an = std::make_unique<UnsatAnalysis>(mphys, fixU);
    }
    UnsatProblemQ8(const UnsatProblemQ8 &) = delete;
    /** @brief Destructor: deletes the analysis, the multiphysics mesh, the atomic meshes and the geometric mesh */
    ~UnsatProblemQ8() {
        an.reset();
        TPZVec<TPZCompMesh *> meshes = mphys->MeshVector();
        delete mphys;
        for (auto *m : meshes) delete m;
        delete gmesh;
    }

    /**
     * @brief Coordinate of a node
     * @param node Node index
     * @param d Coordinate direction
     * @return Coordinate d of the node
     */
    REAL X(int64_t node, int d) const { return gmesh->NodeVec()[node].Coord(d); }
    /** @brief Number of 2D elements of the mesh */
    int NElements() const {
        int n = 0;
        for (int64_t i = 0; i < gmesh->NElements(); ++i) n += gmesh->Element(i)->Dimension() == 2;
        return n;
    }
    /**
     * @brief Changes the vertical traction on the top (kPa)
     * @param ty Vertical traction (kPa)
     */
    void SetTopTraction(REAL ty) {
        dynamic_cast<TPZBndCondT<STATE> *>(mphys->FindMaterial(ETop))->SetVal2(TPZManVector<STATE, 2>({0., ty}));
    }
    /**
     * @brief Values of the converged solution along the coordinate d (one row of elements)
     * @param eqs an->WaterEq() or AirEq()
     * @param d Coordinate direction
     * @return Map from the coordinate to the value
     */
    std::map<REAL, REAL> Profile(const std::map<int64_t, int64_t> &eqs, int d) const {
        std::map<REAL, REAL> p;
        for (auto &e : eqs) p[X(e.first, d)] = an->X()(e.second, 0);
        return p;
    }
    /**
     * @brief Displacement component comp along the coordinate d (side x = 0 for d = 1, side y = 0 for d = 0), at the
     * vertices and at the mid-side nodes: there the side function is 1 and the two vertex functions are 1/2
     * @param d Coordinate direction
     * @param comp Displacement component
     * @return Map from the coordinate to the displacement
     */
    std::map<REAL, REAL> DisplacementProfile(int d, int comp) const {
        std::map<REAL, REAL> p;
        TPZCompMesh *umesh = mphys->MeshVector()[0];
        const int side = d == 1 ? 7 : 4; // sides of the element from vertex 3 to 0 and from 0 to 1 (see Q8Mesh)
        for (int64_t i = 0; i < umesh->NElements(); ++i) {
            TPZCompEl *cel = umesh->Element(i);
            if (!cel || cel->Dimension() != 2) continue;
            TPZGeoEl *gel = cel->Reference();
            // the connects of the displacement come first in the multiphysics mesh, with the same indices
            auto value = [&](int s) {
                const int64_t seq = mphys->ConnectVec()[cel->ConnectIndex(s)].SequenceNumber();
                return an->X()(mphys->Block().Position(seq) + comp, 0);
            };
            const int a = side == 7 ? 3 : 0, b = side == 7 ? 0 : 1;
            p[X(gel->NodeIndex(a), d)] = value(a);
            p[X(gel->NodeIndex(b), d)] = value(b);
            p[X(gel->NodeIndex(side), d)] = 0.5 * (value(a) + value(b)) + value(side);
        }
        return p;
    }
};

/** @brief Largest |computed - exact| of a profile: at the vertices and along the line (linear between the vertices) */
struct ProfileError {
    /** @brief Error at the vertices and along the line */
    REAL nodes = 0., line = 0.;
};
/**
 * @brief Compares a profile with the exact solution
 * @param profile Computed profile (coordinate to value)
 * @param exact Exact solution as a function of the coordinate
 * @return Largest errors at the vertices and along the line
 */
inline ProfileError CompareProfile(const std::map<REAL, REAL> &profile, const std::function<REAL(REAL)> &exact) {
    ProfileError e;
    for (auto a = profile.begin(), b = std::next(a); b != profile.end(); ++a, ++b)
        for (int k = 0; k <= 50; ++k) {
            const REAL s = k / 50., x = a->first + s * (b->first - a->first);
            const REAL d = std::fabs((1. - s) * a->second + s * b->second - exact(x));
            e.line = std::max(e.line, d);
            if (k == 0 || k == 50) e.nodes = std::max(e.nodes, d);
        }
    return e;
}

#endif
