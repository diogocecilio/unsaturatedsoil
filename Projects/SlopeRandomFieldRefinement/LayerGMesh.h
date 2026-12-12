/**
 * @file LayerGMesh.h
 * @brief Mesh in layers that follow the terrain.
 *
 * Vertical columns at the abscissas xs; each column goes from the base (y = 0) to the surface y_s(x) (the polyline of
 * the terrain) and is divided in the same fractions of the height, eta (0 at the base, 1 at the surface): the lines of
 * the layers follow the top, the face and the toe. Each cell is a quadrilateral or two triangles (by the shorter
 * diagonal; in a tie, alternating as in a chessboard). Boundaries: linear elements counterclockwise, as in TriGMesh
 * (base from left to right, right side upwards, surface from right to left, left side downwards), with one id per
 * stretch of the surface. Flat mesh, without hierarchy; with triangles, it serves as the base of RefinedGeoMesh.
 */
#pragma once

#include "pzgmesh.h"

#include <array>
#include <vector>

/** @brief Data of the layered mesh */
struct LayerGMeshData {
    /** @brief Vertices of the terrain (x, y), from left to right */
    std::vector<std::array<REAL, 2>> superficie;
    /** @brief Id of each stretch of the surface (one fewer than the vertices) */
    std::vector<int> idSuperficie;
    int idMaterial = 0, idBase = 0, idEsquerda = 0, idDireita = 0;
    /** @brief Abscissas of the columns, increasing, from the first to the last abscissa of the surface and passing
     * through all its vertices */
    std::vector<REAL> xs;
    /** @brief Fractions of the height of the lines of the layers, increasing: 0 (base), ..., 1 (surface) */
    std::vector<REAL> eta;
    /** @brief true: quadrilateral cells; false: two triangles per cell */
    bool quadrilateros = false;
};

/**
 * @brief Builds the mesh in layers that follow the terrain
 * @param d Data of the mesh
 * @return The new geometric mesh
 */
TPZGeoMesh *LayerGMesh(const LayerGMeshData &d);

/**
 * @brief Steps that add up to L, starting at h (the thin side) and growing by the ratio r up to hmax. The last step
 * rarely closes the sum: all of them are stretched or shrunk in the same proportion (with or without the last one,
 * whichever changes them less)
 * @param L Total length
 * @param h First step
 * @param r Growth ratio
 * @param hmax Largest step
 * @return The steps
 */
std::vector<REAL> GeometricSteps(REAL L, REAL h, REAL r, REAL hmax);
