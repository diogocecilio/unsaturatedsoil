/**
 * @file main.cpp
 * @brief UnsaturatedConsolidation: one-dimensional consolidation of an unsaturated column with active air (u, p_w and
 * p_a coupled), with 8-node quadrilaterals and the smallest number of elements.
 *
 * Weightless column of height H in the uniform state p_w = -s0, p_a = 0. At t = 0 the load dsigma enters at the top.
 * The top is drained for water and for air; the base and the sides have no flow. For a small load, the equations
 * linearized around the initial state have an analytical solution (struct Analitica). Two cases: 1) chi = 1 and
 * E = 20 MPa; 2) chi = S_w and E = 1 MPa, in which the load goes more to the fluids.
 *
 *   ./UnsaturatedConsolidation          solves the two cases with the chosen mesh, writes the CSV files to resultados/
 *   ./UnsaturatedConsolidation estudo   error versus the number of elements and the grading (resultados/estudo.csv)
 *   ./UnsaturatedConsolidation carga    error versus the load value (resultados/carga.csv)
 *
 * The mesh, the 8 displacement functions and the analysis are in UnsatCommon/UnsatQ8.h.
 */
#include "UnsatQ8.h"

#include <fstream>
#include <iomanip>
#include <iostream>

// ------------------------------------------------------------------------------------------------ dados
/** @brief Height and width of the column (m) */
const REAL H = 1., W = 0.1;
/** @brief Initial suction (kPa) */
const REAL S0 = 50.;
/** @brief dsigma (kPa): small, so that the linearization holds */
const REAL Carga = 0.25;
/** @brief Time step, in T = c2 t / H^2 */
const REAL dT = 1.e-3;
/** @brief Instants T at which the errors are measured */
const std::vector<REAL> Instantes = {0.02, 0.05, 0.1, 0.5};

/**
 * @brief Soil f50 of Rahardjo2007, elastic and weightless (kN, m, s, kPa).
 * @param caso Case, 1 or 2
 * @return The soil parameters
 */
UnsatParams Solo(int caso) {
    UnsatParams p;
    p.E = caso == 1 ? 2.e4 : 1.e3, p.nu = 0.3;
    p.c = 1.e8;                          // huge cohesion: the Mohr-Coulomb model stays elastic
    p.gamma = 0., p.g = {0., 0., 0.};
    p.n = 0.45, p.Kw = 2.2e6, p.ks = 1.e-5, p.muRatio = 1.e-3 / 1.8e-5;
    p.bishop = caso == 1 ? TUnsat::EChiConstant : TUnsat::EChiSaturation, p.chi = 1.;
    p.hydro = TPZUnsaturatedHydraulics();
    p.hydro.fRetention = TPZUnsaturatedHydraulics::EFredlundXing; // S_w = 1/ln(e + p_c/a)
    p.hydro.fA = 50., p.hydro.fN = 1., p.hydro.fM = 1.;
    p.hydro.fKrw = TPZUnsaturatedHydraulics::EPowerLaw, p.hydro.fPower = 4.;        // k_rw = S_w^4
    p.hydro.fKra = TPZUnsaturatedHydraulics::EBrooksCorey, p.hydro.fLambdaBC = 3.;  // Brooks-Corey k_ra
    p.hydro.fKraMin = 1.e-4;
    return p;
}

// ------------------------------------------------------------------------------------------------ solucao analitica
/**
 * @brief Analytical solution of the linearized water and air equations.
 *
 * The linearized water and air equations are A dU/dt = D d2U/dy2, U = (dp_w, dp_a), with the coefficients of the
 * initial state. The two fluids have the same boundaries, so each mode cos(l y), l = (2m - 1) pi / 2H, is a 2 x 2
 * system of ordinary equations: U_m(t) = exp(-l^2 t P) U_m(0), P = A^-1 D, with the exponential given by Sylvester's
 * formula. Values per unit of dsigma.
 */
struct Analitica {
    REAL S, krw, kra, chiw, chia; // initial state
    REAL M;                       // confined modulus
    REAL P[2][2], c[2];           // P and its eigenvalues, the consolidation coefficients (c1 > c2)
    REAL U0[2];                   // undrained response

    /**
     * @brief Computes the coefficients of the initial state.
     * @param p Soil parameters
     */
    explicit Analitica(const UnsatParams &p) {
        const auto h = p.hydro.Evaluate(-S0, 0.);
        const REAL Sa = 1. - h.S, G = h.Gamma, n = p.n;
        S = h.S, krw = h.krw, kra = h.kra;
        chiw = p.bishop == TUnsat::EChiConstant ? p.chi : S - G * S0, chia = 1. - chiw;
        M = p.E * (1. - p.nu) / ((1. + p.nu) * (1. - 2. * p.nu));
        const REAL A[2][2] = {{S * chiw / M + n * S / p.Kw + n * G, S * chia / M - n * G},
                              {Sa * chiw / M - n * G, Sa * chia / M + n * Sa / p.patm + n * G}};
        const REAL D[2] = {p.ks * krw / p.gw, p.ks * p.muRatio * kra / p.gw}, b[2] = {S / M, Sa / M};
        const REAL det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
        const REAL inv[2][2] = {{A[1][1] / det, -A[0][1] / det}, {-A[1][0] / det, A[0][0] / det}};
        for (int i = 0; i < 2; ++i) {
            U0[i] = inv[i][0] * b[0] + inv[i][1] * b[1];
            for (int j = 0; j < 2; ++j) P[i][j] = inv[i][j] * D[j];
        }
        const REAL tr = P[0][0] + P[1][1], d = std::sqrt(tr * tr - 4. * (P[0][0] * P[1][1] - P[0][1] * P[1][0]));
        c[0] = 0.5 * (tr + d), c[1] = 0.5 * (tr - d);
    }
    /**
     * @brief Sum of the series with the functions f(l) = cos(l y) (pressure at height y) or sin(l y)/l (its integral,
     * from the base to y).
     * @param t Time
     * @param f Function of l
     * @return The sum for dp_w and dp_a
     */
    std::array<REAL, 2> Serie(REAL t, const std::function<REAL(REAL)> &f) const {
        std::array<REAL, 2> U = {0., 0.};
        for (int m = 1; m <= 5000; ++m) {
            const REAL l = (2. * m - 1.) * M_PI / (2. * H), am = 4. * (m % 2 ? 1. : -1.) / ((2. * m - 1.) * M_PI);
            const REAL e1 = std::exp(-l * l * c[0] * t), e2 = std::exp(-l * l * c[1] * t), q = am * f(l);
            for (int i = 0; i < 2; ++i)
                for (int j = 0; j < 2; ++j) {
                    const REAL I = i == j;
                    U[i] += q * (e1 * (P[i][j] - c[1] * I) - e2 * (P[i][j] - c[0] * I)) / (c[0] - c[1]) * U0[j];
                }
            if (l * l * c[1] * t > 40.) break;
        }
        return U;
    }
    /**
     * @brief Pressure changes at height y.
     * @param y Height
     * @param t Time
     * @return The values of dp_w and dp_a
     */
    std::array<REAL, 2> Pressoes(REAL y, REAL t) const {
        return Serie(t, [y](REAL l) { return std::cos(l * y); });
    }
    /**
     * @brief Vertical displacement: integral of (chi_w dp_w + chi_a dp_a - dsigma)/M from the base to y.
     * @param y Height
     * @param t Time
     * @return The displacement
     */
    REAL Deslocamento(REAL y, REAL t) const {
        const auto I = Serie(t, [y](REAL l) { return std::sin(l * y) / l; });
        return (chiw * I[0] + chia * I[1] - y) / M;
    }
    /**
     * @brief Vertical displacement before consolidation (undrained response).
     * @param y Height
     * @return The displacement
     */
    REAL Inicial(REAL y) const { return (chiw * U0[0] + chia * U0[1] - 1.) * y / M; }
    /**
     * @brief Vertical displacement after consolidation.
     * @param y Height
     * @return The displacement
     */
    REAL Final(REAL y) const { return -y / M; }
};

// ------------------------------------------------------------------------------------------------ a coluna
/** @brief Result of one run: sizes and errors at each instant. */
struct Resultado {
    int elementos = 0;
    int64_t equacoes = 0;
    std::vector<ProfileError> agua, ar; // largest |dp - exact|/(undrained response) at each instant
    std::vector<REAL> recalque;         // largest |u_y - exact|/(top settlement due to consolidation) at each instant
    /**
     * @brief Largest of all the errors.
     * @return The largest error
     */
    REAL Pior() const {
        REAL e = 0.;
        for (auto &v : {agua, ar})
            for (auto &x : v) e = std::max(e, x.nodes);
        for (REAL x : recalque) e = std::max(e, x);
        return e;
    }
};

/**
 * @brief Stops the program with a message when the condition is false.
 * @param ok Condition (convergence)
 * @param onde Text identifying where the check was made
 */
void Confere(bool ok, const char *onde) {
    if (ok) return;
    std::cout << "nao convergiu: " << onde << std::endl;
    std::exit(1);
}

/**
 * @brief Solves the column for one case and compares it with the analytical solution.
 * @param caso Case, 1 or 2
 * @param ys Element boundaries along y
 * @param dsigma Load applied at the top (kPa)
 * @param csv Output stream for the pressure profiles (may be null)
 * @param csvU Output stream for the displacement profiles (may be null)
 * @return Sizes and errors of the run
 */
Resultado Coluna(int caso, const std::vector<REAL> &ys, REAL dsigma = Carga, std::ostream *csv = nullptr,
                 std::ostream *csvU = nullptr) {
    const UnsatParams p = Solo(caso);
    const Analitica ref(p);
    UnsatProblemQ8 pr({0., W}, ys, p, {{EBase, {true, true}}, {ELeft, {true, false}}, {ERight, {true, false}}});
    auto &an = *pr.an;
    an.SetForceReference(dsigma * W);
    an.SetTolerances(1.e-9, 1.e-9, 40, 25); // the response is small, of the order of 0.01 kPa

    // initial state: p_w = -s0 and p_a = 0 in memory; equilibrium with the pressures frozen and then u = 0
    TPZFMatrix<STATE> x(an.NEq(), 1, 0.);
    for (auto &e : an.WaterEq()) x(e.second, 0) = -S0;
    an.X() = x;
    an.Restore();
    an.Accept();
    Confere(an.Solve(0., an.FrozenFixed(an.X()), {}, true).conv, "estado inicial");
    an.Accept();
    an.ResetDisplacements();

    // load on the top, which keeps the initial pressures (drained for water and for air)
    pr.SetTopTraction(-dsigma);
    std::map<int64_t, REAL> prescritas = an.DisplacementConstraints();
    for (auto &n : an.BoundaryNodes(ETop)) {
        prescritas[an.WaterEq().at(n.first)] = -S0;
        prescritas[an.AirEq().at(n.first)] = 0.;
    }
    auto passo = [&](REAL dt) {
        Confere(an.Solve(dt, prescritas, {}, false).conv, "passo de tempo");
        an.Accept();
    };
    const REAL Tref = H * H / ref.c[1], adens = ref.Inicial(H) - ref.Final(H);
    Resultado r;
    r.elementos = pr.NElements(), r.equacoes = an.NEq() - int64_t(prescritas.size());
    if (csv) *csv << "T,y_m,pw,pw_ref,pa,pa_ref\n"; // pressure changes over the undrained response
    if (csvU) *csvU << "T,y_m,U,U_ref\n"; // displacement since the undrained response, over the final value at the top
    passo(1.e-6); // load applied: undrained response
    int n = 0;
    for (REAL T : Instantes) {
        while (n < std::lround(T / dT)) passo(dT * Tref), ++n;
        auto agua = pr.Profile(an.WaterEq(), 1), ar = pr.Profile(an.AirEq(), 1);
        for (auto &v : agua) v.second = (v.second + S0) / (dsigma * ref.U0[0]);
        for (auto &v : ar) v.second /= dsigma * ref.U0[1];
        auto exata = [&](REAL y, int i) { return ref.Pressoes(y, T * Tref)[i] / ref.U0[i]; };
        r.agua.push_back(CompareProfile(agua, [&](REAL y) { return exata(y, 0); }));
        r.ar.push_back(CompareProfile(ar, [&](REAL y) { return exata(y, 1); }));
        REAL eu = 0.;
        for (auto &v : pr.DisplacementProfile(1, 1)) {
            const REAL y = v.first, u = v.second / dsigma, exato = ref.Deslocamento(y, T * Tref);
            eu = std::max(eu, std::fabs(u - exato) / adens);
            if (csvU)
                *csvU << T << "," << y << "," << (ref.Inicial(y) - u) / adens << "," << (ref.Inicial(y) - exato) / adens << "\n";
        }
        r.recalque.push_back(eu);
        if (csv)
            for (auto &v : agua)
                *csv << T << "," << v.first << "," << v.second << "," << exata(v.first, 0) << "," << ar.at(v.first)
                     << "," << exata(v.first, 1) << "\n";
    }
    return r;
}

// ------------------------------------------------------------------------------------------------ programa
/**
 * @brief N elements in a row, graded towards the drained top.
 * @param N Number of elements
 * @param razao Ratio last / first element length
 * @return The element boundaries
 */
std::vector<REAL> Fileira(int N, REAL razao) { return Graded(0., H, N, razao); }
/** @brief Number of elements of the chosen mesh */
const int NElem = 6;
/** @brief Grading ratio (last / first element length) of the chosen mesh */
const REAL Razao = 0.6;

/** @brief Study of the error against the number of elements and the grading (resultados/estudo.csv). */
void Estudo() {
    std::ofstream csv(std::string(PASTA) + "/resultados/estudo.csv");
    csv << "caso,elementos,razao,incognitas,T,agua,ar,recalque\n";
    for (int caso : {1, 2}) {
        std::cout << "caso " << caso << ": maior erro (agua, ar e recalque) com a melhor graduacao de cada N\n"
                  << "  N  razao  incognitas  erro\n";
        for (int N = 1; N <= 10; ++N) {
            Resultado melhor;
            REAL razaoMelhor = 1.;
            for (REAL razao : {1., 0.8, 0.6, 0.5, 0.4, 0.3, 0.2}) {
                const Resultado r = Coluna(caso, Fileira(N, razao));
                for (size_t i = 0; i < Instantes.size(); ++i)
                    csv << caso << "," << N << "," << razao << "," << r.equacoes << "," << Instantes[i] << ","
                        << r.agua[i].nodes << "," << r.ar[i].nodes << "," << r.recalque[i] << "\n";
                if (melhor.agua.empty() || r.Pior() < melhor.Pior()) melhor = r, razaoMelhor = razao;
                if (N == 1) break;
            }
            std::cout << std::setw(3) << N << "  " << std::setw(5) << razaoMelhor << "  " << std::setw(10)
                      << melhor.equacoes << "  " << std::fixed << std::setprecision(4) << melhor.Pior()
                      << std::defaultfloat << std::setprecision(6) << std::endl;
        }
    }
}

/** @brief Study of the error against the value of the load (resultados/carga.csv). */
void EstudoCarga() {
    std::ofstream csv(std::string(PASTA) + "/resultados/carga.csv");
    csv << "caso,dsigma_kPa,agua,ar,recalque\n";
    for (int caso : {1, 2})
        for (REAL dsigma : {0.25, 1., 4., 16.}) {
            const Resultado r = Coluna(caso, Fileira(NElem, Razao), dsigma);
            REAL w = 0., a = 0., u = 0.;
            for (size_t i = 0; i < Instantes.size(); ++i)
                w = std::max(w, r.agua[i].nodes), a = std::max(a, r.ar[i].nodes), u = std::max(u, r.recalque[i]);
            csv << caso << "," << dsigma << "," << w << "," << a << "," << u << "\n";
            std::cout << "caso " << caso << ", dsigma = " << std::setw(4) << dsigma << " kPa: agua " << w << ", ar " << a
                      << ", recalque " << u << std::endl;
        }
}

/**
 * @brief Runs the grading study ("estudo"), the load study ("carga") or both cases with the chosen mesh.
 * @param argc Number of arguments
 * @param argv Arguments
 * @return Exit code
 */
int main(int argc, char *argv[]) {
    const std::string opcao = argc > 1 ? argv[1] : "";
    if (opcao == "estudo") return Estudo(), 0;
    if (opcao == "carga") return EstudoCarga(), 0;
    for (int caso : {1, 2}) {
        const std::string pre = std::string(PASTA) + "/resultados/caso" + std::to_string(caso);
        std::ofstream perfis(pre + "_perfis.csv"), desloc(pre + "_desloc.csv");
        const Analitica ref(Solo(caso));
        const Resultado r = Coluna(caso, Fileira(NElem, Razao), Carga, &perfis, &desloc);
        std::cout << "caso " << caso << ": " << r.elementos << " elementos de 8 nos, " << r.equacoes << " incognitas\n"
                  << "  S_w = " << ref.S << ", k_rw = " << ref.krw << ", k_ra = " << ref.kra << ", chi_w = " << ref.chiw
                  << "; nao drenado: dp_w = " << ref.U0[0] << " dsigma, dp_a = " << ref.U0[1] << " dsigma\n"
                  << "  c1 = " << ref.c[0] << ", c2 = " << ref.c[1] << " m2/s; passo de " << dT * H * H / ref.c[1] << " s\n";
        for (size_t i = 0; i < Instantes.size(); ++i)
            std::cout << "  T = " << std::setw(4) << Instantes[i] << "   maior erro nos vertices: agua " << std::fixed
                      << std::setprecision(4) << r.agua[i].nodes << ", ar " << r.ar[i].nodes << "; deslocamento "
                      << r.recalque[i] << std::defaultfloat << std::setprecision(6) << "\n";
    }
    return 0;
}
