/**
 * @file MualemTabelado.h
 * @brief Mualem k_r (van Genuchten, m = 1 - 1/n) tabulated against S_w for the ETabulated of TPZUnsaturatedHydraulics,
 * with a cap at S_e = 1 - eps (options vg_tab= and vg_tab_psi= of SlopeRainMonteCarlo).
 *
 * Why: with n < 2, dk_r/dpsi ~ psi^(n - 2) blows up near saturation, and EMualem (which limits S_e to 1 - 1e-10) gives
 * k_r(1) = 0.984 with a huge slope next to psi = 0. The table follows Mualem up to psi_c (S_e = 1 - eps) and closes up
 * to (S_w = 1, k_r = 1) in one of these ways (t = S_w - S_c, L_c = ln k_r(psi_c)):
 * - reta:    ln k_r linear in S_w from (S_c, L_c) to (1, 0);
 * - c1:      ln k_r = L_c + g_c t + A t^2 in 50 points, with g_c = d ln k_r / dS_w of Mualem at S_c (continuous
 *            derivative at S_c) and A = (-L_c - g_c eps') / eps'^2, eps' = 1 - S_c (it reaches (1, 0));
 * - ippisch: k_r / k_c (Ippisch et al. 2006, with the air entry at psi_c): L_c is subtracted from all the points
 *            and the closure is (1, 0), that is, k_r = 1 from S_c up to saturation.
 *
 * Above the last S_w the ETabulated gives 1 with zero derivative, and Gamma = 0 at p_c <= 0: dlw = lw0 k g Gamma is
 * continuous at saturation. The nodes are N + 1 logarithmic values of x = a psi from 1e6 to x_c, with
 * y = x^n, S_e = (1 + y)^(-m), S_w = S_wr + (1 - S_wr) S_e,
 * ln k_r = -(m/2) log1p(y) + 2 log(-expm1(-m log1p(1/y))) (no cancellation near saturation): the table depends only on
 * n, S_wr and eps; a only changes psi_c. Do not use the closure of kfredlund (montecarlo.cpp, TabelaFredlund): it
 * leaves k_r < 1 at saturation.
 */
#pragma once

#include "Plasticity/TPZUnsaturatedHydraulics.h"

#include <algorithm>
#include <cmath>
#include <vector>

/** @brief Closure of the table between psi_c and saturation: straight line, C1 quadratic or Ippisch */
enum class EFechoVG { Reta, C1, Ippisch };

/**
 * @brief Name of a closure
 * @param f Closure
 * @return "reta", "c1" or "ippisch"
 */
inline const char *NomeFechoVG(EFechoVG f) { return f == EFechoVG::Reta ? "reta" : f == EFechoVG::C1 ? "c1" : "ippisch"; }

/** @brief Table of ln k_r against S_w, with its parameters and the interpolation error */
struct TabelaVG {
    /** @brief S_w (strictly increasing) and ln k_r: the fTabS and fTabLnK of ETabulated */
    std::vector<REAL> S, lnK;
    /**
     * @brief eps = 1 - S_e(psi_c); psi_c (kPa); kC: Mualem k_r at psi_c (in ippisch, the divisor); erroMax: largest
     * |k_tab / k - 1| in [psi_c, 1e3 kPa] (2000 logarithmic suctions), against Mualem (reta and c1) or Mualem / k_c
     * (ippisch)
     */
    REAL eps = 0., psiC = 0., kC = 0., erroMax = 0.;
};

namespace mualemtab {
/** @brief Mualem S_e, ln k_r and d ln k_r / dS_e at y = (a psi)^n (m = 1 - 1/n) */
inline REAL Se(REAL y, REAL m) { return std::exp(-m * std::log1p(y)); }
/** @brief Mualem ln k_r at y = (a psi)^n */
inline REAL LnK(REAL y, REAL m) { return -0.5 * m * std::log1p(y) + 2. * std::log(-std::expm1(-m * std::log1p(1. / y))); }
/** @brief Mualem d ln k_r / dS_e at y = (a psi)^n */
inline REAL DLnKdSe(REAL y, REAL m)
{
    // ln k_r = ln(S_e) / 2 + 2 ln f, f = 1 - (1 - q)^m, q = S_e^(1/m) = 1 / (1 + y): df/dS_e = (1 - q)^(m - 1) q / S_e
    const REAL q = 1. / (1. + y), f = -std::expm1(-m * std::log1p(1. / y));
    const REAL umqm1 = std::exp(-(m - 1.) * std::log1p(1. / y)); // (1 - q)^(m - 1), 1 - q = y / (1 + y)
    return (0.5 + 2. * umqm1 * q / f) / Se(y, m);
}
/**
 * @brief k_r of the table at S_w: the same interpolation as ETabulated (ln k linear between the points, constant
 * outside them)
 * @param t Table
 * @param S Water saturation S_w
 * @return k_r interpolated
 */
inline REAL Interpola(const TabelaVG &t, REAL S)
{
    const size_t n = t.S.size();
    if (n < 2 || S <= t.S[0] || S >= t.S[n - 1]) return std::exp(n == 0 ? 0. : S <= t.S[0] ? t.lnK[0] : t.lnK[n - 1]);
    const size_t i = std::upper_bound(t.S.begin(), t.S.end(), S) - t.S.begin() - 1;
    const REAL g = (t.lnK[i + 1] - t.lnK[i]) / (t.S[i + 1] - t.S[i]);
    return std::exp(t.lnK[i] + g * (S - t.S[i]));
}
} // namespace mualemtab

/**
 * @brief 1 - S_e(psi_c) of van Genuchten: the eps of vg_tab_psi=
 * @param a van Genuchten a (1/kPa)
 * @param n van Genuchten n
 * @param psiC psi_c (kPa)
 * @return eps = 1 - S_e(psi_c)
 */
inline REAL EpsDePsi(REAL a, REAL n, REAL psiC)
{
    const REAL m = 1. - 1. / n;
    return -std::expm1(-m * std::log1p(std::pow(a * psiC, n)));
}

/**
 * @brief The table of ln k_r against S_w
 * @param n van Genuchten n (n > 1)
 * @param swr Residual saturation S_wr (0 <= S_wr < 1)
 * @param a van Genuchten a (1/kPa)
 * @param eps eps = 1 - S_e(psi_c) (0 < eps < 1)
 * @param f Closure up to saturation
 * @param N Number of intervals of x from 1e6 to x_c
 * @return The table
 */
inline TabelaVG MualemTabelado(REAL n, REAL swr, REAL a, REAL eps, EFechoVG f, int N = 400)
{
    using namespace mualemtab;
    const REAL m = 1. - 1. / n;
    TabelaVG t;
    t.eps = eps;
    const REAL xc = std::pow(std::expm1(-std::log1p(-eps) / m), 1. / n); // ((1 - eps)^(-1/m) - 1)^(1/n)
    t.psiC = xc / a;
    const REAL l0 = std::log(1.e6), l1 = std::log(xc);
    for (int i = 0; i <= N; i++) { // from dry to wet: S_w increasing (only the strictly increasing ones stay)
        const REAL x = i == N ? xc : std::exp(l0 + (l1 - l0) * i / N), y = std::pow(x, n);
        const REAL S = swr + (1. - swr) * Se(y, m);
        if (!t.S.empty() && !(S > t.S.back())) continue;
        t.S.push_back(S), t.lnK.push_back(LnK(y, m));
    }
    const REAL Sc = t.S.back(), Lc = t.lnK.back();
    t.kC = std::exp(Lc);
    if (f == EFechoVG::C1) {
        const REAL gc = DLnKdSe(std::pow(xc, n), m) / (1. - swr); // d ln k_r / dS_w at S_c
        const REAL ep = 1. - Sc, A = (-Lc - gc * ep) / (ep * ep);
        for (int k = 1; k <= 50; k++) {
            const REAL s = ep * k / 50.;
            t.S.push_back(k == 50 ? 1. : Sc + s), t.lnK.push_back(k == 50 ? 0. : Lc + gc * s + A * s * s);
        }
    } else {
        if (f == EFechoVG::Ippisch)
            for (REAL &l : t.lnK) l -= Lc;
        t.S.push_back(1.), t.lnK.push_back(0.);
    }
    // interpolation error in [psi_c, 1e3 kPa]
    const REAL p0 = std::log(t.psiC), p1 = std::log(std::max(REAL(1.e3), t.psiC));
    for (int i = 0; i < 2000; i++) {
        const REAL y = std::pow(a * std::exp(p0 + (p1 - p0) * i / 1999.), n);
        const REAL k = std::exp(LnK(y, m) - (f == EFechoVG::Ippisch ? Lc : 0.));
        t.erroMax = std::max(t.erroMax, std::abs(Interpola(t, swr + (1. - swr) * Se(y, m)) / k - 1.));
    }
    return t;
}

/**
 * @brief Makes the material use the table: fKrw = ETabulated, fTabS and fTabLnK (the retention stays van Genuchten)
 * @param h Hydraulics of the material
 * @param t Table
 */
inline void UsaTabela(TPZUnsaturatedHydraulics &h, const TabelaVG &t)
{
    h.fKrw = TPZUnsaturatedHydraulics::ETabulated;
    h.fTabS = t.S, h.fTabLnK = t.lnK;
}
