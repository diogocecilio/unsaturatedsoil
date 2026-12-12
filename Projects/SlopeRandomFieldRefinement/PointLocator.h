/**
 * @file PointLocator.h
 * @brief Interpolation of a nodal field of a mesh at arbitrary points.
 *
 * It finds the element that contains the point (P1 triangle or Q1 quadrilateral) and combines the values at the
 * vertices with the shape functions (barycentric coordinates in the triangle; bilinear in the quadrilateral, with
 * the inverse of the geometric map by Newton). It serves to carry p_w from the mesh of the transient to the nodes of
 * another mesh (the one of the safety factor). It uses the leaves of dimension 2 of the mesh and a grid of buckets
 * (each bucket keeps the elements that touch it), so as not to test all the elements at each point.
 */
#pragma once

#include "pzerror.h"
#include "pzgeoel.h"
#include "pzgmesh.h"

#include <algorithm>
#include <cmath>
#include <vector>

/** @brief Locates points in the 2D leaves of a mesh and interpolates nodal fields at them */
class PointLocator {
public:
    /**
     * @brief Constructor: collects the 2D leaves of the mesh and distributes them in the grid of buckets
     * @param g Geometric mesh (triangles and quadrilaterals)
     * @param nx Number of buckets in x
     * @param ny Number of buckets in y
     */
    explicit PointLocator(TPZGeoMesh *g, int nx = 64, int ny = 64) : fnx(nx), fny(ny)
    {
        REAL x0 = 1.e300, x1 = -1.e300, y0 = 1.e300, y1 = -1.e300;
        for (TPZGeoEl *gel : g->ElementVec()) {
            if (!gel || gel->HasSubElement() || gel->Dimension() != 2) continue;
            El e;
            e.gel = gel;
            e.nv = gel->NCornerNodes();
            if (e.nv != 3 && e.nv != 4) DebugStop();
            for (int i = 0; i < e.nv; i++) {
                e.n[i] = gel->NodeIndex(i);
                e.x[i] = gel->NodePtr(i)->Coord(0), e.y[i] = gel->NodePtr(i)->Coord(1);
                x0 = std::min(x0, e.x[i]), x1 = std::max(x1, e.x[i]), y0 = std::min(y0, e.y[i]), y1 = std::max(y1, e.y[i]);
            }
            fEl.push_back(e);
        }
        fx0 = x0, fy0 = y0, fdx = (x1 - x0) / nx, fdy = (y1 - y0) / ny;
        fBaldes.assign(nx * ny, {});
        for (size_t k = 0; k < fEl.size(); k++) { // the element goes to the buckets of its bounding box
            const El &e = fEl[k];
            const int i0 = Coluna(*std::min_element(e.x, e.x + e.nv)), i1 = Coluna(*std::max_element(e.x, e.x + e.nv));
            const int j0 = Linha(*std::min_element(e.y, e.y + e.nv)), j1 = Linha(*std::max_element(e.y, e.y + e.nv));
            for (int i = i0; i <= i1; i++)
                for (int j = j0; j <= j1; j++) fBaldes[j * fnx + i].push_back(k);
        }
    }

    /**
     * @brief Value of v (one per mesh node) at the point (x, y). A point slightly outside all the elements (rounding
     * on the boundary) uses the element of the bucket in which it is least outside
     * @param x Abscissa of the point
     * @param y Ordinate of the point
     * @param v Nodal values, one per node of the mesh
     * @return Interpolated value (0 if the point is outside the box of the mesh)
     */
    REAL Interpolate(REAL x, REAL y, const std::vector<REAL> &v) const
    {
        REAL N[4];
        const int k = Locate(x, y, N);
        if (k < 0) return 0.; // point outside the box of the mesh
        const El &e = fEl[k];
        REAL val = 0.;
        for (int i = 0; i < e.nv; i++) val += N[i] * v[e.n[i]];
        return val;
    }

    /**
     * @brief Element that contains the point (x, y) (or the one least outside it, as in Interpolate) and the
     * coordinates qsi of the point in the NeoPZ reference element: triangle (N1, N2), quadrilateral (xi, eta)
     * @param x Abscissa of the point
     * @param y Ordinate of the point
     * @param qsi Coordinates of the point in the reference element
     * @return The element; nullptr if the point is outside the box of the mesh
     */
    TPZGeoEl *Find(REAL x, REAL y, TPZVec<REAL> &qsi) const
    {
        REAL N[4];
        const int k = Locate(x, y, N);
        if (k < 0) return nullptr;
        const El &e = fEl[k];
        qsi.Resize(2);
        if (e.nv == 3) qsi[0] = N[1], qsi[1] = N[2];
        else qsi[0] = N[1] + N[2] - N[0] - N[3], qsi[1] = N[2] + N[3] - N[0] - N[1]; // from the bilinear functions
        return e.gel;
    }

private:
    /** @brief A leaf element of the mesh: its vertices (3 or 4), node indices and coordinates */
    struct El {
        TPZGeoEl *gel = nullptr;
        int nv = 0; ///< 3 or 4 vertices
        int64_t n[4];
        REAL x[4], y[4];
    };
    /**
     * @brief Element of the bucket of the point that contains it (or, if none, the one least outside) and the shape
     * functions N of the vertices at the point
     * @param x Abscissa of the point
     * @param y Ordinate of the point
     * @param N Shape functions of the vertices at the point (output)
     * @return Index of the element; -1: point outside the box of the mesh
     */
    int Locate(REAL x, REAL y, REAL N[4]) const
    {
        const std::vector<int> &balde = fBaldes[Linha(y) * fnx + Coluna(x)];
        int melhor = -1;
        REAL fora = -1.e300;
        std::fill(N, N + 4, REAL(0));
        for (int k : balde) {
            REAL Nk[4];
            const REAL m = Forma(fEl[k], x, y, Nk); // >= 0: inside
            if (m > fora) {
                fora = m, melhor = k;
                std::copy(Nk, Nk + 4, N);
            }
            if (m >= 0.) break;
        }
        return melhor;
    }
    /**
     * @brief Shape functions of the vertices at the point and how far inside the element it is: the smallest
     * barycentric coordinate (triangle) or 1 - max(|xi|, |eta|) (quadrilateral); >= 0 inside
     * @param e Element
     * @param x Abscissa of the point
     * @param y Ordinate of the point
     * @param N Shape functions of the vertices at the point (output)
     * @return Measure of how far inside the element the point is
     */
    static REAL Forma(const El &e, REAL x, REAL y, REAL N[4])
    {
        if (e.nv == 3) {
            const REAL det = (e.y[1] - e.y[2]) * (e.x[0] - e.x[2]) + (e.x[2] - e.x[1]) * (e.y[0] - e.y[2]);
            N[0] = ((e.y[1] - e.y[2]) * (x - e.x[2]) + (e.x[2] - e.x[1]) * (y - e.y[2])) / det;
            N[1] = ((e.y[2] - e.y[0]) * (x - e.x[2]) + (e.x[0] - e.x[2]) * (y - e.y[2])) / det;
            N[2] = 1. - N[0] - N[1];
            N[3] = 0.;
            return std::min({N[0], N[1], N[2]});
        }
        // quadrilateral: vertices at (-1,-1), (1,-1), (1,1), (-1,1); Newton for (xi, eta) with x(xi, eta) = (x, y)
        const REAL sx[4] = {-1., 1., 1., -1.}, se[4] = {-1., -1., 1., 1.};
        REAL xi = 0., et = 0.;
        for (int it = 0; it < 30; it++) {
            REAL fx = -x, fy = -y, j00 = 0., j01 = 0., j10 = 0., j11 = 0.;
            for (int i = 0; i < 4; i++) {
                const REAL Ni = 0.25 * (1. + sx[i] * xi) * (1. + se[i] * et);
                const REAL dxi = 0.25 * sx[i] * (1. + se[i] * et), det = 0.25 * se[i] * (1. + sx[i] * xi);
                fx += Ni * e.x[i], fy += Ni * e.y[i];
                j00 += dxi * e.x[i], j01 += det * e.x[i], j10 += dxi * e.y[i], j11 += det * e.y[i];
            }
            const REAL D = j00 * j11 - j01 * j10;
            const REAL dxi = (j11 * fx - j01 * fy) / D, det = (-j10 * fx + j00 * fy) / D;
            xi = std::clamp(xi - dxi, REAL(-5.), REAL(5.)), et = std::clamp(et - det, REAL(-5.), REAL(5.));
            if (std::abs(dxi) + std::abs(det) < 1.e-13) break;
        }
        for (int i = 0; i < 4; i++) N[i] = 0.25 * (1. + sx[i] * xi) * (1. + se[i] * et);
        return 1. - std::max(std::abs(xi), std::abs(et));
    }
    /** @brief Bucket column of the abscissa x */
    int Coluna(REAL x) const { return std::clamp(int((x - fx0) / fdx), 0, fnx - 1); }
    /** @brief Bucket row of the ordinate y */
    int Linha(REAL y) const { return std::clamp(int((y - fy0) / fdy), 0, fny - 1); }

    /** @brief The 2D leaf elements of the mesh */
    std::vector<El> fEl;
    /** @brief Origin and size of the buckets of the grid */
    REAL fx0 = 0., fy0 = 0., fdx = 1., fdy = 1.;
    /** @brief Number of buckets in x and y */
    int fnx, fny;
    /** @brief Buckets: indices of the elements that touch each one */
    std::vector<std::vector<int>> fBaldes;
};
