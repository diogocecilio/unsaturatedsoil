/**
 * @file main.cpp
 * @brief TerzaguiMandel: the saturated consolidation problems of Terzaghi and Mandel with 8-node quadrilaterals and
 * the smallest number of elements.
 *
 * The displacement uses the 8 functions of the Q8; p_w and p_a are bilinear on the 4 vertices.
 *
 *   ./TerzaguiMandel          solves both problems with the chosen meshes and writes the CSV files to resultados/
 *   ./TerzaguiMandel estudo   error versus the number of elements and the mesh grading (resultados/estudo.csv)
 *
 * The mesh, the 8 displacement functions and the analysis are in UnsatCommon/UnsatQ8.h.
 */
#include "UnsatQ8.h"
#include "UnsatReference.h"

#include <fstream>
#include <iomanip>
#include <iostream>

// ------------------------------------------------------------------------------------------------ parametros
/**
 * @brief Soil parameters, the same as in tests 4a and 4b of UnsatCoupled (kN, m, s, kPa): saturated, elastic and
 * weightless soil.
 * @return The soil parameters
 */
UnsatParams Solo() {
    UnsatParams p;
    p.E = 1.e4, p.nu = 0.3;
    p.c = 1.e8;                          // huge cohesion: the Mohr-Coulomb model stays elastic
    p.gamma = 0., p.g = {0., 0., 0.};
    p.n = 0.3, p.Kw = 2.2e6, p.ks = 1.e-6;
    p.hydro.fAVG = 1.e-8;                // S_w = 1
    return p;
}
/** @brief q of Terzaghi and |sigma_0| of Mandel (kPa) */
const REAL Carga = 10.;

/** @brief Coefficients of the analytical solutions. */
struct Coeficientes {
    REAL c, p0Terzaghi, p0Mandel, B, nuu, L, G;
    /**
     * @brief Computes the coefficients from the soil parameters.
     * @param p Soil parameters
     */
    explicit Coeficientes(const UnsatParams &p) {
        const REAL M = p.Kw / p.n;                                             // Biot modulus
        L = p.E * (1. - p.nu) / ((1. + p.nu) * (1. - 2. * p.nu));              // confined modulus
        G = p.E / (2. * (1. + p.nu));                                          // shear modulus
        const REAL K = p.E / (3. * (1. - 2. * p.nu));                          // bulk modulus
        c = p.ks / p.gw * M * L / (L + p.alpha * p.alpha * M);
        p0Terzaghi = p.alpha * M / (L + p.alpha * p.alpha * M) * Carga;
        B = p.alpha * M / (K + p.alpha * p.alpha * M);
        const REAL s = p.alpha * B * (1. - 2. * p.nu);
        nuu = (3. * p.nu + s) / (3. - s);
        p0Mandel = Carga * B * (1. + nuu) / 3.;
    }
};

/**
 * @brief Prescribed equations: supports, passive air (p_a = 0) and p_w = 0 on the drained boundary.
 * @param an Analysis
 * @param drenado Identifier of the drained boundary
 * @return Map from equation number to prescribed value
 */
std::map<int64_t, REAL> Prescritas(const UnsatAnalysis &an, int drenado) {
    std::map<int64_t, REAL> f = an.DisplacementConstraints();
    for (auto &e : an.AirEq()) f[e.second] = 0.;
    for (auto &n : an.BoundaryNodes(drenado)) f[an.WaterEq().at(n.first)] = 0.;
    return f;
}

// ------------------------------------------------------------------------------------------------ erros
/** @brief Result of one problem: sizes, errors at each T and the displacement error. */
struct Resultado {
    int elementos = 0;
    int64_t equacoes = 0;
    std::vector<REAL> T;
    std::vector<ProfileError> erro; // largest |p_w - exact|/p0 at each T
    REAL piorCentro = 0.;   // Mandel: largest error at x = 0, over all steps with T >= 0.01
    REAL pico = 0., Tpico = 0.;
    REAL deslocamento = 0.; // largest displacement error: Terzaghi over q H/(lambda + 2G), Mandel over sigma_0 a/2G
    /**
     * @brief Largest error at the instants T >= 0.05 (at T = 0.01 in Mandel there are only 5 time steps and no mesh
     * goes below 0.023).
     * @return The largest errors at the vertices and on the line
     */
    ProfileError Pior() const {
        ProfileError p;
        for (size_t i = 0; i < T.size(); ++i)
            if (T[i] > 0.049) p.nodes = std::max(p.nodes, erro[i].nodes), p.line = std::max(p.line, erro[i].line);
        return p;
    }
};

/**
 * @brief Divides both errors by p0.
 * @param e Errors
 * @param p0 Reference pressure
 * @return The relative errors
 */
ProfileError Relativo(ProfileError e, REAL p0) { return {e.nodes / p0, e.line / p0}; }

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

// ------------------------------------------------------------------------------------------------ Terzaghi
/**
 * @brief Terzaghi problem: column of height H = 1 m with the load q on the drained top; base and sides without flow,
 * sides with u_x = 0.
 * @param ys Element boundaries along y
 * @param csv Output stream for the pressure profiles (may be null)
 * @param csvU Output stream for the displacement profiles (may be null)
 * @return Sizes and errors of the run
 */
Resultado Terzaghi(const std::vector<REAL> &ys, std::ostream *csv = nullptr, std::ostream *csvU = nullptr) {
    const UnsatParams p = Solo();
    const Coeficientes k(p);
    const REAL H = 1., W = 0.1, dT = 1.e-3;
    UnsatProblemQ8 pr({0., W}, ys, p, {{EBase, {true, true}}, {ELeft, {true, false}}, {ERight, {true, false}}}, -Carga);
    auto &an = *pr.an;
    an.SetForceReference(Carga * W);
    const auto prescritas = Prescritas(an, ETop);
    auto passo = [&](REAL dt) {
        Confere(an.Solve(dt, prescritas, {}, false).conv, "Terzaghi");
        an.Accept();
    };
    Resultado r;
    r.elementos = pr.NElements(), r.equacoes = an.NEq() - int64_t(prescritas.size());
    if (csv) *csv << "T,y_m,p_p0,ref\n";
    if (csvU) *csvU << "T,y_m,u,ref\n"; // u_y (lambda + 2G)/(q H), at the vertices and the mid-side nodes
    passo(1.e-6); // load applied: undrained response
    int n = 0;
    for (REAL T : {0.05, 0.1, 0.2, 0.5}) {
        for (; n < std::lround(T / dT); ++n) passo(dT * H * H / k.c);
        auto exata = [&](REAL y) { return k.p0Terzaghi * unsatref::Terzaghi((H - y) / H, T); };
        const auto perfil = pr.Profile(an.WaterEq(), 1);
        r.T.push_back(T), r.erro.push_back(Relativo(CompareProfile(perfil, exata), k.p0Terzaghi));
        if (csv)
            for (auto &v : perfil)
                *csv << T << "," << v.first << "," << v.second / k.p0Terzaghi << "," << exata(v.first) / k.p0Terzaghi << "\n";
        // displacement: integral of the strain (alpha p_w - q)/(lambda + 2G), from the base to the point
        for (auto &v : pr.DisplacementProfile(1, 1)) {
            const REAL z = (H - v.first) / H, u = v.second * k.L / (Carga * H);
            const REAL ref = p.alpha * k.p0Terzaghi / Carga * unsatref::TerzaghiIntegral(z, T) - (1. - z);
            r.deslocamento = std::max(r.deslocamento, std::fabs(u - ref));
            if (csvU) *csvU << T << "," << v.first << "," << u << "," << ref << "\n";
        }
    }
    return r;
}

// ------------------------------------------------------------------------------------------------ Mandel
/**
 * @brief Mandel problem: a quarter of the block (a = b = 1 m) under a rigid smooth plate with the force sigma_0 a;
 * the side x = a is drained and free.
 * @param xs Element boundaries along x
 * @param csv Output stream for the pressure profiles (may be null)
 * @param csvCentro Output stream for the pressure at x = 0 (may be null)
 * @param csvU Output stream for the displacements (may be null)
 * @return Sizes and errors of the run
 */
Resultado Mandel(const std::vector<REAL> &xs, std::ostream *csv = nullptr, std::ostream *csvCentro = nullptr,
                 std::ostream *csvU = nullptr) {
    const UnsatParams p = Solo();
    const Coeficientes k(p);
    const REAL a = 1., b = 1., dT = 2.e-3, forca = -Carga * a;
    UnsatProblemQ8 pr(xs, {0., b}, p, {{ELeft, {true, false}}, {EBase, {false, true}}, {ETop, {false, true}}});
    auto &an = *pr.an;
    an.SetForceReference(-forca);
    auto prescritas = Prescritas(an, ERight);
    // plate: u_y = v at the top vertices and zero on the edge functions (hierarchical basis), u_y constant on the top
    std::set<int64_t> placa;
    for (auto &n : an.BoundaryNodes(ETop)) placa.insert(an.DispEq().at(n.first) + 1);
    // vertical force on the plate: sum of the residuals of the top vertex functions, which add up to 1
    auto resolve = [&](REAL dt, REAL v) {
        for (auto i : placa) prescritas[i] = v;
        Confere(an.Solve(dt, prescritas, {}, false).conv, "Mandel");
        const TPZFMatrix<STATE> r = an.FullResidual();
        REAL f = 0.;
        for (auto i : placa) f += r.GetVal(i, 0);
        return f;
    };
    // the problem is linear: two solutions give the plate displacement v that balances the force
    REAL v = 0.;
    auto passo = [&](REAL dt) {
        const REAL dv = -1.e-4, f1 = resolve(dt, v);
        an.Restore();
        const REAL f2 = resolve(dt, v + dv);
        an.Restore();
        v += (forca - f1) * dv / (f2 - f1);
        Confere(std::fabs(resolve(dt, v) / forca - 1.) < 1.e-6, "Mandel: forca da placa");
        an.Accept();
    };
    auto exata = [&](REAL x, REAL T) {
        return unsatref::MandelPressure(x, T * a * a / k.c, a, forca / a, k.B, p.nu, k.nuu, k.c);
    };
    Resultado r;
    r.elementos = pr.NElements(), r.equacoes = an.NEq() - int64_t(prescritas.size());
    if (csv) *csv << "T,x_m,p_p0,ref\n";
    if (csvCentro) *csvCentro << "T,p_p0,ref\n";
    if (csvU) *csvU << "T,ux,ux_ref,uy,uy_ref\n"; // 2G u_x/(sigma_0 a) at x = a and 2G u_y/(sigma_0 b) on the plate
    passo(1.e-6); // load applied: undrained response
    int n = 0;
    for (REAL T : {0.01, 0.05, 0.1, 0.3, 0.6}) {
        while (n < std::lround(T / dT)) {
            passo(dT * a * a / k.c), ++n;
            const REAL t = n * dT, pc = pr.Profile(an.WaterEq(), 0).begin()->second / k.p0Mandel, ref = exata(0., t) / k.p0Mandel;
            if (t > 0.01 - 1.e-9) r.piorCentro = std::max(r.piorCentro, std::fabs(pc - ref));
            if (pc > r.pico) r.pico = pc, r.Tpico = t;
            if (csvCentro) *csvCentro << t << "," << pc << "," << ref << "\n";
            const REAL f = 2. * k.G / Carga, ux = f * pr.DisplacementProfile(0, 0).rbegin()->second / a, uy = f * v / b;
            const REAL pm = p.alpha * (1. - 2. * p.nu) / Carga *
                            unsatref::MandelMeanPressure(t * a * a / k.c, a, Carga, k.B, p.nu, k.nuu, k.c);
            const REAL uxRef = p.nu + pm, uyRef = -(1. - p.nu) + pm;
            r.deslocamento = std::max({r.deslocamento, std::fabs(ux - uxRef), std::fabs(uy - uyRef)});
            if (csvU) *csvU << t << "," << ux << "," << uxRef << "," << uy << "," << uyRef << "\n";
        }
        const auto perfil = pr.Profile(an.WaterEq(), 0);
        r.T.push_back(T), r.erro.push_back(
            Relativo(CompareProfile(perfil, [&](REAL x) { return exata(x, T); }), k.p0Mandel));
        if (csv)
            for (auto &w : perfil)
                *csv << T << "," << w.first << "," << w.second / k.p0Mandel << "," << exata(w.first, T) / k.p0Mandel << "\n";
    }
    return r;
}

// ------------------------------------------------------------------------------------------------ programa
/**
 * @brief N elements in a row, graded towards the drained side (y = H or x = a).
 * @param N Number of elements
 * @param razao Ratio last / first element length
 * @return The element boundaries
 */
std::vector<REAL> Fileira(int N, REAL razao) { return Graded(0., 1., N, razao); }
/**
 * @brief Smallest N with error below 1% of p0 at the vertices, in both problems (./TerzaguiMandel estudo): with 5
 * the Mandel error exceeds 1% for every grading and Terzaghi is at the limit.
 */
const int NElem = 6;
/** @brief Grading ratio (last / first element length) used for the chosen meshes */
const REAL Razao = 0.6;

/** @brief Study of the error against the number of elements and the grading (resultados/estudo.csv). */
void Estudo() {
    std::ofstream csv(std::string(PASTA) + "/resultados/estudo.csv");
    csv << "problema,elementos,razao,incognitas,erro_vertices,erro_linha\n";
    for (int problema = 0; problema < 2; ++problema) {
        const char *nome = problema ? "Mandel" : "Terzaghi";
        std::cout << nome << ": maior |p_w - exata|/p0 (T >= 0,05) com a melhor graduacao de cada N\n"
                  << "  N  razao  incognitas  vertices  linha\n";
        for (int N = 1; N <= 8; ++N) {
            Resultado melhor;
            REAL razaoMelhor = 1.;
            for (REAL razao : {1., 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2}) {
                const Resultado r = problema ? Mandel(Fileira(N, razao)) : Terzaghi(Fileira(N, razao));
                csv << nome << "," << N << "," << razao << "," << r.equacoes << "," << r.Pior().nodes << ","
                    << r.Pior().line << "\n";
                if (melhor.erro.empty() || r.Pior().nodes < melhor.Pior().nodes) melhor = r, razaoMelhor = razao;
                if (N == 1) break;
            }
            std::cout << std::fixed << std::setprecision(2) << std::setw(3) << N << "  " << std::setw(5) << razaoMelhor
                      << "  " << std::setw(10) << melhor.equacoes << std::setprecision(4) << "  " << std::setw(8)
                      << melhor.Pior().nodes << "  " << melhor.Pior().line << std::defaultfloat << std::setprecision(6)
                      << std::endl;
        }
    }
}

/**
 * @brief Prints the errors of one problem.
 * @param nome Problem name
 * @param r Result of the run
 */
void Mostra(const char *nome, const Resultado &r) {
    std::cout << nome << ": " << r.elementos << " elementos de 8 nos, " << r.equacoes << " incognitas\n";
    for (size_t i = 0; i < r.T.size(); ++i)
        std::cout << "  T = " << std::setw(4) << r.T[i] << "   maior |p_w - exata|/p0: " << std::fixed
                  << std::setprecision(4) << r.erro[i].nodes << " nos vertices, " << r.erro[i].line << " na linha\n"
                  << std::defaultfloat << std::setprecision(6);
    std::cout << "  deslocamentos: maior erro relativo " << r.deslocamento << "\n";
}

/**
 * @brief Runs the study (argument "estudo") or solves both problems with the chosen meshes.
 * @param argc Number of arguments
 * @param argv Arguments
 * @return Exit code
 */
int main(int argc, char *argv[]) {
    if (argc > 1 && std::string(argv[1]) == "estudo") {
        Estudo();
        return 0;
    }
    const std::string dir = std::string(PASTA) + "/resultados/";
    std::ofstream ft(dir + "terzaghi.csv"), fm(dir + "mandel_perfis.csv"), fc(dir + "mandel_centro.csv");
    std::ofstream ftu(dir + "terzaghi_desloc.csv"), fmu(dir + "mandel_desloc.csv");
    const Resultado t = Terzaghi(Fileira(NElem, Razao), &ft, &ftu);
    Mostra("Terzaghi", t);
    const Resultado m = Mandel(Fileira(NElem, Razao), &fm, &fc, &fmu);
    Mostra("Mandel", m);
    std::cout << "  x = 0: maior erro " << m.piorCentro << ", pico p_w/p0 = " << m.pico << " em T = " << m.Tpico << "\n";
    return 0;
}
