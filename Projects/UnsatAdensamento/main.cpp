/**
 * @file main.cpp
 * @brief Test 5 of the plan: 1D unsaturated consolidation with active air (u, p_w and p_a coupled) against the exact
 * solution of the linearized problem.
 *
 * Weightless oedometric column of height H, in the uniform state p_w = -s0, p_a = 0 (the geostatic state with the
 * pressures frozen and then u = 0 with the effective stress kept, as in RainTransient). At t = 0 the compressive load
 * dsigma enters at the top; the top is drained for water (p_w = -s0) and for air (p_a = 0); the base and the sides
 * have no flow; u_x = 0 on the sides and u = 0 at the base. Linearized around the initial state, with
 * U = (dp_w, dp_a), the system of Sec. 8 of docs/nao_saturado/formulacao (alpha = 1, eta = 0, weightless: the term
 * c_a q_a . grad p_a is of second order) becomes
 *     A dU/dt = D d2U/dy2,   eps_yy = (alpha dp_B - dsigma) / M,   dp_B = chi_w dp_w + chi_a dp_a,
 *     A = | alpha^2 S chi_w / M + n Gamma + n S / K_w     alpha^2 S chi_a / M - n Gamma          |
 *         | alpha^2 S_a chi_w / M - n Gamma               alpha^2 S_a chi_a / M + n Gamma + n S_a / p_abs |,
 *     D = diag(k_s k_rw / gamma_w, k_s (mu_w / mu_a) k_ra / gamma_w),   M = lambda + 2G,
 * the two coupled diffusion equations of Fredlund and Hasan (1979), with the coefficients of the model. The undrained
 * response is A U0 = alpha (S, S_a) dsigma / M and the solution is the series
 * U = sum_m cos(l_m y) exp(-l_m^2 t A^-1 D) c_m U0, l_m = (2m - 1) pi / (2H), c_m = 4 (-1)^(m+1) / ((2m - 1) pi): the
 * two fluids have the same boundaries, so each mode is a 2 x 2 system of ordinary differential equations (the same
 * idea as the solution of Shan, Ling and Ding 2012). In the saturated limit the series is the Terzaghi one (test 5a).
 *
 * 5b: the parameters of rain model (i) (soil f50 of Rahardjo2007, chi = 1, E = 20 MPa); 5c: chi = S_w (the default of
 * the material) and soft skeleton (E = 1 MPa), strong coupling (both with N = 80 layers, the steps of Passos()/4 and
 * dsigma = 0.25 kPa); 5d [.lento]: convergence in h and in dt and the effect of the load amplitude (linearization).
 * The profiles and the histories go to resultados/ (figure: plot_adensamento.py).
 */
#define CATCH_CONFIG_MAIN
#include <catch2/catch.hpp>

#include "UnsatProblem.h"
#include "UnsatReference.h"

#include "TPZBndCondT.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

// ---------------------------------------------------------------- a solucao de referencia
/** @brief The linearized problem (per unit of dsigma) and its series solution. */
struct Linear1D {
    REAL H = 1.;
    REAL S = 1., Gamma = 0., krw = 1., kra = 0., chiw = 1., chia = 0., M = 1., alpha = 1.;
    REAL A[2][2] = {{0., 0.}, {0., 0.}}, D[2] = {0., 0.}, b[2] = {0., 0.};
    REAL P[2][2] = {{0., 0.}, {0., 0.}}; ///< A^-1 D (m2/s)
    REAL mu[2] = {0., 0.};               ///< eigenvalues of P: the two consolidation coefficients (m2/s)
    REAL U0[2] = {0., 0.};               ///< undrained response per unit of dsigma
    bool saturated = false;              ///< S = 1: water only (Terzaghi)

    /**
     * @brief Characteristic time of the slowest mode (H^2 / mu_min), in s.
     * @return The time
     */
    REAL Tslow() const { return H * H / (saturated ? mu[0] : std::min(mu[0], mu[1])); }
    /**
     * @brief Characteristic time of the fastest mode (H^2 / mu_max), in s.
     * @return The time
     */
    REAL Tfast() const { return H * H / (saturated ? mu[0] : std::max(mu[0], mu[1])); }

    /**
     * @brief exp(-tau P) applied to v (Sylvester; real and distinct eigenvalues).
     * @param tau Time-like argument
     * @param v Vector to which the exponential is applied
     * @param out Result
     */
    void ExpTimes(REAL tau, const REAL v[2], REAL out[2]) const {
        if (saturated) {
            out[0] = std::exp(-tau * mu[0]) * v[0], out[1] = 0.;
            return;
        }
        const REAL e1 = std::exp(-tau * mu[0]), e2 = std::exp(-tau * mu[1]), d = mu[0] - mu[1];
        // E = [e1 (P - mu2 I) - e2 (P - mu1 I)] / (mu1 - mu2)
        for (int i = 0; i < 2; ++i) {
            out[i] = 0.;
            for (int j = 0; j < 2; ++j) {
                const REAL Iij = i == j ? 1. : 0.;
                const REAL Eij = (e1 * (P[i][j] - mu[1] * Iij) - e2 * (P[i][j] - mu[0] * Iij)) / d;
                out[i] += Eij * v[j];
            }
        }
    }

    /**
     * @brief U(y, t) per unit of dsigma (y measured from the base).
     * @param y Height from the base
     * @param t Time
     * @param U Result (dp_w, dp_a)
     * @param intU If not null, integral of U over [0, H]
     */
    void Evaluate(REAL y, REAL t, REAL U[2], REAL intU[2] = nullptr) const {
        U[0] = U[1] = 0.;
        if (intU) intU[0] = intU[1] = 0.;
        if (t <= 0.) {
            for (int i = 0; i < 2; ++i) U[i] = y < H ? U0[i] : 0.;
            if (intU)
                for (int i = 0; i < 2; ++i) intU[i] = H * U0[i];
            return;
        }
        const REAL mumin = saturated ? mu[0] : std::min(mu[0], mu[1]);
        for (int m = 1; m <= 100000; ++m) {
            const REAL l = (2. * m - 1.) * M_PI / (2. * H), tau = l * l * t;
            const REAL c = 4. * (m % 2 ? 1. : -1.) / ((2. * m - 1.) * M_PI);
            const REAL v[2] = {c * U0[0], c * U0[1]};
            REAL V[2];
            ExpTimes(tau, v, V);
            const REAL cs = std::cos(l * y), s = (m % 2 ? 1. : -1.) / l; // integral of cos(l y) over [0, H]
            for (int i = 0; i < 2; ++i) {
                U[i] += cs * V[i];
                if (intU) intU[i] += s * V[i];
            }
            if (tau * mumin > 40. && m > 5) break;
        }
    }

    /**
     * @brief Displacement of the top since the initial state, per unit of dsigma (m/kPa; negative: settlement).
     * @param t Time
     * @return The displacement
     */
    REAL TopDisplacement(REAL t) const {
        REAL U[2], I[2];
        Evaluate(0., t, U, I);
        return (alpha * (chiw * I[0] + chia * I[1]) - H) / M;
    }
};

/**
 * @brief The coefficients at the initial state p_w = -s0, p_a = 0 (the hydraulic laws of the material, checked in
 * UnsatMaterialPoint).
 * @param p Soil parameters
 * @param s0 Initial suction
 * @param H Height of the column
 * @return The linearized problem
 */
Linear1D Linearize(const UnsatParams &p, REAL s0, REAL H) {
    Linear1D L;
    L.H = H;
    const REAL pw0 = -s0, pa0 = 0., pc = pa0 - pw0;
    const TPZUnsaturatedHydraulics::TState st = p.hydro.Evaluate(pw0, pa0);
    const REAL S = st.S, Sa = 1. - S, G = st.Gamma, n = p.n, a = p.alpha;
    L.S = S, L.Gamma = G, L.krw = st.krw, L.kra = st.kra, L.alpha = a;
    if (p.bishop == TUnsat::EChiSaturation) L.chiw = S - G * pc, L.chia = Sa + G * pc;
    else if (p.bishop == TUnsat::EChiConstant) L.chiw = pw0 > pa0 ? 1. : p.chi, L.chia = 1. - L.chiw;
    else FAIL("chi = S_e nao esta na referencia");
    L.M = p.E * (1. - p.nu) / ((1. + p.nu) * (1. - 2. * p.nu));
    const REAL pabs = pa0 + p.patm;
    L.A[0][0] = a * a * S * L.chiw / L.M + n * G + n * S / p.Kw;
    L.A[0][1] = a * a * S * L.chia / L.M - n * G;
    L.A[1][0] = a * a * Sa * L.chiw / L.M - n * G;
    L.A[1][1] = a * a * Sa * L.chia / L.M + n * G + n * Sa / pabs;
    L.b[0] = a * S / L.M, L.b[1] = a * Sa / L.M;
    L.D[0] = p.ks * st.krw / p.gw, L.D[1] = p.ks * p.muRatio * st.kra / p.gw;
    L.saturated = Sa < 1.e-12;
    if (L.saturated) {
        L.U0[0] = L.b[0] / L.A[0][0];
        L.mu[0] = L.D[0] / L.A[0][0];
        L.P[0][0] = L.mu[0];
        return L;
    }
    const REAL det = L.A[0][0] * L.A[1][1] - L.A[0][1] * L.A[1][0];
    const REAL inv[2][2] = {{L.A[1][1] / det, -L.A[0][1] / det}, {-L.A[1][0] / det, L.A[0][0] / det}};
    for (int i = 0; i < 2; ++i) {
        L.U0[i] = inv[i][0] * L.b[0] + inv[i][1] * L.b[1];
        for (int j = 0; j < 2; ++j) L.P[i][j] = inv[i][j] * L.D[j];
    }
    const REAL tr = L.P[0][0] + L.P[1][1], dP = L.P[0][0] * L.P[1][1] - L.P[0][1] * L.P[1][0];
    const REAL disc = tr * tr - 4. * dP;
    REQUIRE(disc > 0.); // real and distinct eigenvalues
    L.mu[0] = 0.5 * (tr + std::sqrt(disc)), L.mu[1] = 0.5 * (tr - std::sqrt(disc));
    REQUIRE(L.mu[1] > 0.);
    return L;
}

/**
 * @brief Prints the coefficients of the linearized problem.
 * @param L Linearized problem
 * @param nome Label of the case
 */
void Print(const Linear1D &L, const char *nome) {
    std::printf("%s: S = %.4f, Gamma = %.4e 1/kPa, k_rw = %.4f, k_ra = %.4e, chi_w = %.4f, chi_a = %.4f, M = %.4g kPa\n",
                nome, L.S, L.Gamma, L.krw, L.kra, L.chiw, L.chia, L.M);
    std::printf("  nao drenado: dp_w/dsigma = %.5f, dp_a/dsigma = %.5f; c_1 = %.4e, c_2 = %.4e m2/s (H^2/c: %.1f e "
                "%.1f s)\n",
                L.U0[0], L.U0[1], L.mu[0], L.mu[1], L.Tfast(), L.Tslow());
}

// ---------------------------------------------------------------- os parametros
/**
 * @brief Soil f50 of Rahardjo2007 (model i): Fredlund-Xing with a = 50 kPa, n = m = 1; k_w = k_s Theta^4;
 * Brooks-Corey k_ra with lambda = 3 and floor 1e-4; chi = 1; elastic skeleton (huge c'); weightless.
 * @return The soil parameters
 */
UnsatParams SoloChuva() {
    UnsatParams p;
    p.E = 2.e4, p.nu = 0.3, p.c = 1.e8, p.phi = 26. * M_PI / 180.;
    p.gamma = 0., p.g = {0., 0., 0.};
    p.n = 0.45, p.Kw = 2.2e6, p.ks = 1.e-5, p.muRatio = 1.e-3 / 1.8e-5;
    p.bishop = TUnsat::EChiConstant, p.chi = 1.;
    p.hydro = TPZUnsaturatedHydraulics();
    p.hydro.fRetention = TPZUnsaturatedHydraulics::EFredlundXing;
    p.hydro.fA = 50., p.hydro.fN = 1., p.hydro.fM = 1.;
    p.hydro.fKrw = TPZUnsaturatedHydraulics::EPowerLaw, p.hydro.fPower = 4.;
    p.hydro.fKra = TPZUnsaturatedHydraulics::EBrooksCorey, p.hydro.fLambdaBC = 3., p.hydro.fKraMin = 1.e-4;
    return p;
}
/**
 * @brief The same soil with chi = S_w and a soft skeleton: suction and air enter the equilibrium and the load goes
 * more to the fluids.
 * @return The soil parameters
 */
UnsatParams SoloForte() {
    UnsatParams p = SoloChuva();
    p.E = 1.e3;
    p.bishop = TUnsat::EChiSaturation;
    return p;
}

// ---------------------------------------------------------------- a coluna de elementos finitos
/**
 * @brief Implicit Euler steps: geometric from h0 Tfast up to hmax Tslow (ratio r), cut at the output instants;
 * k > 0 divides h0 and hmax by 2^k and uses r^(1/2^k) (half the step over the whole history).
 */
struct Passos {
    REAL h0 = 1.e-4, r = 1.1, hmax = 0.01;
    /**
     * @brief Refined step sequence.
     * @param k Refinement level
     * @return The refined steps
     */
    Passos Refinado(int k) const {
        Passos q = *this;
        q.h0 /= std::pow(2., k), q.hmax /= std::pow(2., k), q.r = std::pow(r, 1. / std::pow(2., k));
        return q;
    }
};

/** @brief Errors and cost of one run of the column. */
struct Erros {
    REAL w = 0., a = 0., s = 0.; ///< max |FE - ref| / undrained response (p_w, p_a) and / consolidation part (top)
    int64_t passos = 0, newton = 0, neq = 0;
    double seg = 0.;
};

/**
 * @brief Runs the column with N layers and compares it with the reference at the instants T (fractions of Tslow).
 *
 * Files with the prefix pre (empty: nothing is written): <pre>_perfis.csv (y, p_w and p_a per unit of dsigma) and
 * <pre>_topo.csv (the displacement).
 * @param p Soil parameters
 * @param L Linearized reference problem
 * @param s0 Initial suction
 * @param dsig Load dsigma
 * @param N Number of layers
 * @param ps Time steps
 * @param T Output instants (fractions of Tslow)
 * @param pre Prefix of the output files
 * @param tol Newton tolerances (that of the residual of u relative to dsigma W and that of the largest |dp|, kPa)
 * @return Errors and cost of the run
 */
Erros Coluna(const UnsatParams &p, const Linear1D &L, REAL s0, REAL dsig, int N, const Passos &ps,
             const std::vector<REAL> &T, const std::string &pre = "", REAL tol = 1.e-9) {
    const auto t0 = std::chrono::steady_clock::now();
    const REAL H = L.H, W = 0.1 * H;
    UnsatProblem pr(RectangleMesh(W, H, 1, N), {{1, p}},
                    {{EBase, {true, true}}, {ELeft, {true, false}}, {ERight, {true, false}}}, {{ETop, 0., 0.}});
    UnsatAnalysis &an = pr.A();
    an.SetForceReference(dsig * W);
    an.SetTolerances(tol, tol, 40, 25); // |r_u| / (dsigma W) and max |dp| (kPa): the response is small (dp ~ 0.05 dsigma)
    Erros er;
    er.neq = an.NEq();

    // initial state: p_w = -s0, p_a = 0, in memory; the geostatic state (pressures frozen, no load) and u = 0
    TPZFMatrix<STATE> x(an.NEq(), 1, 0.);
    for (auto &w : an.WaterEq()) x(w.second, 0) = -s0;
    an.X() = x;
    an.Restore();
    an.Accept();
    const TPZUnsatAnalysis::StepResult g = an.Solve(0., an.FrozenFixed(an.X()), {}, true);
    REQUIRE(g.conv);
    an.Accept();
    an.ResetDisplacements();

    // the load and the boundaries of the transient
    auto *bc = dynamic_cast<TPZBndCondT<STATE> *>(pr.mphys->FindMaterial(ETop));
    REQUIRE(bc);
    bc->SetVal2(TPZManVector<STATE, 2>({0., -dsig}));
    std::map<int64_t, REAL> fixed = an.DisplacementConstraints();
    int64_t topo = -1;
    for (auto &nd : an.BoundaryNodes(ETop)) {
        fixed[an.WaterEq().at(nd.first)] = -s0;
        fixed[an.AirEq().at(nd.first)] = 0.;
        if (topo < 0 || pr.X(nd.first) < pr.X(topo)) topo = nd.first;
    }
    std::ofstream fp, ft;
    if (!pre.empty()) {
        fp.open(pre + "_perfis.csv"), ft.open(pre + "_topo.csv");
        fp << "T,t_s,y,pw_ef,pw_ref,pa_ef,pa_ref\n";
        ft << "t_s,T,u_ef,u_ref\n";
        ft << "0,0,0," << 0. << "\n";
    }
    const REAL Ts = L.Tslow(), Tf = L.Tfast();
    const REAL uCons = std::fabs(L.TopDisplacement(0.) - L.TopDisplacement(1.e30)) * dsig; // consolidation part
    REAL t = 0.;
    int k = 0;
    for (REAL Tk : T) {
        const REAL alvo = Tk * Ts;
        while (t < alvo * (1. - 1.e-12)) {
            REAL dt = k == 0 ? ps.h0 * Tf : std::min(ps.h0 * Tf * std::pow(ps.r, k), ps.hmax * Ts);
            dt = std::min(dt, alvo - t);
            if (alvo - t - dt < 1.e-3 * dt) dt = alvo - t;
            const TPZUnsatAnalysis::StepResult st = an.Solve(dt, fixed, {}, false);
            REQUIRE(st.conv);
            an.Accept();
            t += dt, k++;
            er.passos++, er.newton += st.iter;
            const REAL uef = an.NodalDisplacement(an.X(), topo, 1), uref = L.TopDisplacement(t) * dsig;
            er.s = std::max(er.s, std::fabs(uef - uref) / uCons);
            if (ft.is_open()) ft << t << "," << t / Ts << "," << uef / dsig << "," << uref / dsig << "\n";
        }
        for (auto &w : an.WaterEq()) {
            const REAL y = pr.Y(w.first);
            REAL U[2];
            L.Evaluate(y, t, U);
            const REAL dpw = an.X()(w.second, 0) + s0, dpa = an.Nodal(an.X(), w.first, 2);
            er.w = std::max(er.w, std::fabs(dpw / dsig - U[0]) / std::fabs(L.U0[0]));
            if (!L.saturated) er.a = std::max(er.a, std::fabs(dpa / dsig - U[1]) / std::fabs(L.U0[1]));
            if (fp.is_open() && std::fabs(pr.X(w.first)) < 1.e-12)
                fp << Tk << "," << t << "," << y << "," << dpw / dsig << "," << U[0] << "," << dpa / dsig << ","
                   << U[1] << "\n";
        }
    }
    er.seg = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return er;
}

const std::vector<REAL> gT = {0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.};
const std::vector<REAL> gTconv = {0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5}; // the convergence study
const std::string gDir = std::string(UNSAT_SOURCE_DIR) + "/resultados/";

} // namespace

TEST_CASE("Teste 5a: a serie no limite saturado e a de Terzaghi", "[adensamento]") {
    UnsatParams p = SoloChuva();
    p.hydro.fA = 1.e12; // S_w = 1 for any small suction
    const Linear1D L = Linearize(p, 1.e-6, 1.);
    REQUIRE(L.saturated);
    REAL worst = 0.;
    for (REAL T : {0.01, 0.05, 0.1, 0.2, 0.5, 1.}) // T = c t / H^2
        for (REAL y : {0., 0.25, 0.5, 0.75, 0.9, 1.}) {
            REAL U[2];
            L.Evaluate(y, T * L.Tslow(), U);
            worst = std::max(worst, std::fabs(U[0] / L.U0[0] - unsatref::Terzaghi((L.H - y) / L.H, T)));
        }
    std::cout << "serie saturada contra Terzaghi: max |diferenca| = " << worst << "\n";
    CHECK(worst < 1.e-10);
}

TEST_CASE("Teste 5b: ar ativo com os parametros do modelo (i) da chuva (chi = 1)", "[adensamento]") {
    const UnsatParams p = SoloChuva();
    const REAL s0 = 50., dsig = 0.25;
    const Linear1D L = Linearize(p, s0, 1.);
    Print(L, "5b (f50, chi = 1, E = 20 MPa)");
    const Erros e = Coluna(p, L, s0, dsig, 80, Passos().Refinado(2), gT, gDir + "5b");
    std::printf("  N = 80, dt/4: erro max p_w %.4f, p_a %.4f, recalque %.4f; %lld passos, %.1f s\n", e.w, e.a, e.s,
                (long long)e.passos, e.seg);
    CHECK(e.w < 0.01);
    CHECK(e.a < 0.01);
    CHECK(e.s < 0.01);
}

TEST_CASE("Teste 5c: ar ativo com chi = S_w e esqueleto mole (acoplamento forte)", "[adensamento]") {
    const UnsatParams p = SoloForte();
    const REAL s0 = 50., dsig = 0.25;
    const Linear1D L = Linearize(p, s0, 1.);
    Print(L, "5c (f50, chi = S_w, E = 1 MPa)");
    const Erros e = Coluna(p, L, s0, dsig, 80, Passos().Refinado(2), gT, gDir + "5c");
    std::printf("  N = 80, dt/4: erro max p_w %.4f, p_a %.4f, recalque %.4f; %lld passos, %.1f s\n", e.w, e.a, e.s,
                (long long)e.passos, e.seg);
    CHECK(e.w < 0.01);
    CHECK(e.a < 0.01);
    CHECK(e.s < 0.01);
}

TEST_CASE("Teste 5d: convergencia em h e em dt e a amplitude da carga", "[adensamento][.lento]") {
    std::ofstream f(gDir + "convergencia.csv");
    f << "caso,estudo,N,nivel_dt,dsig,neq,passos,erro_pw,erro_pa,erro_u,seg\n";
    for (int caso = 0; caso < 2; ++caso) {
        const UnsatParams p = caso == 0 ? SoloChuva() : SoloForte();
        const char *nome = caso == 0 ? "5b" : "5c";
        const REAL s0 = 50.;
        const Linear1D L = Linearize(p, s0, 1.);
        Print(L, nome);
        auto linha = [&](const char *estudo, int N, int kdt, REAL dsig) {
            const Erros e = Coluna(p, L, s0, dsig, N, Passos().Refinado(kdt), gTconv);
            std::printf("  %s %-9s N = %3d, dt/2^%d, dsigma = %5.2f: p_w %.3e, p_a %.3e, u %.3e (%lld passos, %.1f s)\n",
                        nome, estudo, N, kdt, dsig, e.w, e.a, e.s, (long long)e.passos, e.seg);
            f << nome << "," << estudo << "," << N << "," << kdt << "," << dsig << "," << e.neq << "," << e.passos << ","
              << e.w << "," << e.a << "," << e.s << "," << e.seg << "\n";
            f.flush();
            return e;
        };
        // h: fine step (dt/32); dt: fine mesh (N = 160); amplitude: N = 80, dt/4. dsigma = 0.25 kPa: the
        // linearization error stays below the discretization error (the amplitude study shows how much it grows)
        for (int N : {5, 10, 20, 40}) linha("h", N, 5, 0.25);
        for (int k : {0, 1, 2, 3}) linha("dt", 160, k, 0.25);
        for (REAL dsig : {0.25, 1., 4., 16.}) linha("amplitude", 80, 2, dsig);
    }
}
