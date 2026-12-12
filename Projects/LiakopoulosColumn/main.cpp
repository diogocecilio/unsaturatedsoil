/**
 * @file main.cpp
 * @brief LiakopoulosColumn: gravity drainage of a sand column, the test of Liakopoulos (1965), with 8-node
 * quadrilaterals and the smallest number of elements.
 *
 * Configuration of Section 4.1 of Callari and Abati (2009), with passive air.
 *
 * At t = 0 the column is saturated, with p_w = 0 over the whole height: this is the steady downward flow with unit
 * gradient. The water inflow at the top stops, and the column drains through the base (p_w = 0). The top and the sides
 * have no flow; p_a = 0 at all nodes. Two cases:
 *   ensaio    the sand of the test; compared with the measured points (flow rate at the base and p_w), in the Python
 *             script
 *   saturada  the same column kept saturated (c_L = 0, so S_w = k_rw = 1); it has an analytical solution
 *             (struct Analitica)
 *
 *   ./LiakopoulosColumn          solves the two cases with the chosen mesh and writes the CSV files to resultados/
 *   ./LiakopoulosColumn estudo   error versus the number of elements and the grading (resultados/estudo.csv)
 *   ./LiakopoulosColumn passo    effect of the time step on the chosen mesh (resultados/passo.csv)
 *
 * The mesh, the 8 displacement functions and the analysis are in UnsatCommon/UnsatQ8.h. In the results, z is the depth.
 */
#include "UnsatQ8.h"

#include <fstream>
#include <iomanip>
#include <iostream>

// ------------------------------------------------------------------------------------------------ dados
/** @brief Height and width of the column (m) */
const REAL H = 1., W = 0.1;
/** @brief End of the transient (s) */
const REAL Fim = 7500.;
/**
 * @brief Instants of the profiles (s): in the test, those of the p_w measurements and 7200 s; in the saturated
 * column, c t/H^2 from 0.075 to 0.75.
 */
const std::vector<REAL> InstantesEnsaio = {600., 1200., 1800., 7200.}, InstantesSaturada = {60., 120., 300., 600.};
/** @brief From the second measured point (299 s) on, the flow rate enters the comparison between meshes */
const REAL InicioVazao = 290.;

/**
 * @brief Del Monte sand (Callari and Abati 2009, Table 1; kN, m, s, kPa).
 * @param saturada If true the column is kept saturated (c_L = 0)
 * @return The soil parameters
 */
UnsatParams Areia(bool saturada) {
    UnsatParams p;
    p.E = 1300., p.nu = 0.4;
    p.c = 1.e5;                        // huge cohesion: the Mohr-Coulomb model stays elastic
    p.gamma = 1700. * 9.81e-3;         // constant unit weight
    p.n = 0.2975, p.Kw = 2.e6;
    p.ks = 9.81 * 4.5e-7;              // k_s = gamma_w k_w, with k_w = 4.5e-7 m2/(kPa s)
    p.bishop = TUnsat::EChiSaturation; // chi = S_w
    p.hydro.fRetention = TPZUnsaturatedHydraulics::ELiakopoulos; // S_w = 1 - c_L p_c^b_L, with p_c in kPa
    p.hydro.fLB = 2.4279;
    p.hydro.fLC = saturada ? 0. : 1.9722e-11 * std::pow(1000., p.hydro.fLB);
    p.hydro.fSwr = 0.;
    p.hydro.fKrw = TPZUnsaturatedHydraulics::ELiakopoulosW;      // k_rw = 1 - d_L (1 - S_w)^e_L
    p.hydro.fLD = 2.207, p.hydro.fLE = 1.0121;
    return p;
}

/**
 * @brief Time step: 1 s up to 60 s, 5 s up to 600 s, 10 s up to 2000 s and 20 s up to the end.
 * @param t Current time (s)
 * @return The time step (s)
 */
REAL Passo(REAL t) { return t < 60. - 1.e-6 ? 1. : t < 600. - 1.e-6 ? 5. : t < 2000. - 1.e-6 ? 10. : 20.; }

// ------------------------------------------------------------------------------------------------ solucao analitica
/**
 * @brief Analytical solution for the saturated column.
 *
 * Terzaghi consolidation with drainage at the base. The initial excess over the final hydrostatic pressure,
 * -gamma_w (H - z), is gamma_w (H - z), which is expanded in cos(l z), l = (2m + 1) pi / 2H.
 */
struct Analitica {
    REAL M, c, gw;
    /**
     * @brief Computes the confined modulus and the consolidation coefficient.
     * @param p Soil parameters
     */
    explicit Analitica(const UnsatParams &p) : gw(p.gw) {
        M = p.E * (1. - p.nu) / ((1. + p.nu) * (1. - 2. * p.nu));
        c = p.ks / p.gw / (1. / M + p.n / p.Kw);
    }
    /**
     * @brief Sum of the series of the excess pressure with the function f(l).
     * @param t Time
     * @param f Function of l
     * @return The sum
     */
    REAL Serie(REAL t, const std::function<REAL(REAL)> &f) const {
        REAL s = 0.;
        for (int m = 0; m < 5000; ++m) {
            const REAL l = (2. * m + 1.) * M_PI / (2. * H), e = std::exp(-l * l * c * t);
            s += 2. * gw / (H * l * l) * f(l) * e;
            if (l * l * c * t > 40.) break;
        }
        return s;
    }
    /**
     * @brief Water pressure at depth z.
     * @param z Depth
     * @param t Time
     * @return The pressure
     */
    REAL Pressao(REAL z, REAL t) const {
        return -gw * (H - z) + Serie(t, [z](REAL l) { return std::cos(l * z); });
    }
    /**
     * @brief Vertical displacement: integral of p_w/M from the base to the depth z.
     * @param z Depth
     * @param t Time
     * @return The displacement
     */
    REAL Deslocamento(REAL z, REAL t) const {
        return (-0.5 * gw * (H - z) * (H - z) +
                Serie(t, [z](REAL l) { return (std::sin(l * H) - std::sin(l * z)) / l; })) / M;
    }
    /**
     * @brief Flow rate at the base, per unit area: k_s times the gradient.
     * @param t Time
     * @return The flow rate
     */
    REAL Vazao(REAL t) const {
        return c * (1. / M) * Serie(t, [](REAL l) { return l * std::sin(l * H); });
    }
};

// ------------------------------------------------------------------------------------------------ a coluna
/** @brief Result of one run: sizes, cost, flow rate and top displacement histories and profiles at the instants. */
struct Coluna {
    int elementos = 0;
    int64_t equacoes = 0;
    int passos = 0, iteracoes = 0;
    std::map<REAL, REAL> vazao, topo;                ///< per instant: flow rate at the base (m/s) and top displacement (m)
    std::map<REAL, std::map<REAL, REAL>> pw, uy, Sw;   ///< per instant: profiles over the depth z
};

/**
 * @brief Stops the program with a message when the condition is false.
 * @param ok Condition (convergence)
 * @param onde Text identifying where the check was made
 */
void Confere(bool ok, const std::string &onde) {
    if (ok) return;
    std::cout << "nao convergiu: " << onde << std::endl;
    std::exit(1);
}

/**
 * @brief Solves the column on the row of elements ys (from the base to the top).
 * @param saturada If true the column is kept saturated
 * @param ys Element boundaries along the height
 * @param divisao Each time step is divided in this number of equal parts
 * @return Sizes, cost, histories and profiles of the run
 */
Coluna Resolve(bool saturada, const std::vector<REAL> &ys, int divisao = 1) {
    const UnsatParams p = Areia(saturada);
    UnsatProblemQ8 pr({0., W}, ys, p, {{EBase, {true, true}}, {ELeft, {true, false}}, {ERight, {true, false}}});
    auto &an = *pr.an;
    an.SetTolerances(1.e-7, 1.e-6, 40, 25);

    // initial state: p_w = p_a = 0; equilibrium of the weight with the pressures frozen and then u = 0
    an.ResetMemory();
    an.X().Zero();
    an.Restore();
    Confere(an.Solve(0., an.FrozenFixed(an.X()), {}, true).conv, "estado inicial");
    an.Accept();
    an.ResetDisplacements();
    an.Accept();

    // transient: passive air at all nodes and drained base
    std::map<int64_t, REAL> prescritas = an.DisplacementConstraints();
    for (auto &e : an.AirEq()) prescritas[e.second] = 0.;
    const auto base = an.BoundaryNodes(EBase);
    for (auto &n : base) prescritas[an.WaterEq().at(n.first)] = 0.;

    Coluna r;
    r.elementos = pr.NElements(), r.equacoes = an.NEq() - int64_t(prescritas.size());
    const auto &instantes = saturada ? InstantesSaturada : InstantesEnsaio;
    auto profundidade = [](const std::map<REAL, REAL> &perfil) {
        std::map<REAL, REAL> q;
        for (auto &v : perfil) q[H - v.first] = v.second;
        return q;
    };
    r.vazao[0.] = p.ks, r.topo[0.] = 0.;
    for (REAL t = 0.; t < Fim - 1.e-6;) {
        const REAL dt = Passo(t) / divisao, fim = t + Passo(t);
        REAL qb = 0.;
        for (int k = 0; k < divisao; ++k) {
            const auto res = an.Solve(dt, prescritas, {}, false);
            Confere(res.conv, "t = " + std::to_string(t + dt) + " s");
            r.iteracoes += res.iter - 1; // Solve also counts the final check
            // flow rate from the reactions of the water equation at the base; before Accept,
            // with the previous state still in memory
            const TPZFMatrix<STATE> R = an.FullResidual();
            qb = 0.;
            for (auto &n : base) qb -= R.GetVal(an.WaterEq().at(n.first), 0) / (dt * W);
            an.Accept();
            t += dt, ++r.passos;
        }
        t = fim;
        const auto u = profundidade(pr.DisplacementProfile(1, 1));
        r.vazao[t] = qb, r.topo[t] = u.begin()->second;
        for (REAL ti : instantes)
            if (std::fabs(t - ti) < 1.e-6) {
                r.pw[ti] = profundidade(pr.Profile(an.WaterEq(), 1)), r.uy[ti] = u;
                for (auto &v : r.pw[ti]) {
                    REAL S, Gamma;
                    p.hydro.Retention(-v.second, S, Gamma);
                    r.Sw[ti][v.first] = S;
                }
            }
    }
    return r;
}

// ------------------------------------------------------------------------------------------------ comparacoes
/**
 * @brief Value of a profile (or of a history) at x, linear between the points.
 * @param f Profile or history
 * @param x Abscissa
 * @return The interpolated value
 */
REAL Interpola(const std::map<REAL, REAL> &f, REAL x) {
    auto b = f.lower_bound(x - 1.e-9);
    if (b == f.begin()) return b->second;
    if (b == f.end()) return f.rbegin()->second;
    auto a = std::prev(b);
    const REAL s = std::min(REAL(1.), (x - a->first) / (b->first - a->first));
    return (1. - s) * a->second + s * b->second;
}

/**
 * @brief Largest difference at the nodes: p_w over gamma_w H, displacement over gamma_w H^2/2M (final settlement of
 * the saturated column) and flow rate over k_s, from InicioVazao on.
 */
struct Erro {
    REAL pw = 0., u = 0., q = 0.;
    /**
     * @brief Largest of the three errors.
     * @return The largest error
     */
    REAL Pior() const { return std::max({pw, u, q}); }
};

/**
 * @brief Compares a run of the saturated column with the analytical solution.
 * @param r Result of the run
 * @return The errors in p_w, u_y and flow rate
 */
Erro CompareAnalitica(const Coluna &r) {
    const UnsatParams p = Areia(true);
    const Analitica ref(p);
    const REAL p0 = p.gw * H, u0 = 0.5 * p.gw * H * H / ref.M;
    Erro e;
    for (auto &[t, perfil] : r.uy)
        for (auto &[z, u] : perfil) e.u = std::max(e.u, std::fabs(u - ref.Deslocamento(z, t)) / u0);
    for (auto &[t, perfil] : r.pw)
        for (auto &[z, pw] : perfil) e.pw = std::max(e.pw, std::fabs(pw - ref.Pressao(z, t)) / p0);
    for (auto &[t, q] : r.vazao)
        if (t >= InicioVazao) e.q = std::max(e.q, std::fabs(q - ref.Vazao(t)) / p.ks);
    return e;
}

/**
 * @brief Compares a run of the test with a run on a finer mesh.
 * @param r Result of the run
 * @param fina Result on the fine mesh
 * @return The errors in p_w, u_y and flow rate
 */
Erro CompareMalhaFina(const Coluna &r, const Coluna &fina) {
    const UnsatParams p = Areia(false);
    const REAL p0 = p.gw * H, u0 = 0.5 * p.gw * H * H / Analitica(p).M;
    Erro e;
    for (auto &[t, perfil] : r.uy)
        for (auto &[z, u] : perfil) e.u = std::max(e.u, std::fabs(u - Interpola(fina.uy.at(t), z)) / u0);
    for (auto &[t, perfil] : r.pw)
        for (auto &[z, pw] : perfil) e.pw = std::max(e.pw, std::fabs(pw - Interpola(fina.pw.at(t), z)) / p0);
    for (auto &[t, q] : r.vazao)
        if (t >= InicioVazao) e.q = std::max(e.q, std::fabs(q - fina.vazao.at(t)) / p.ks);
    return e;
}

// ------------------------------------------------------------------------------------------------ programa
/**
 * @brief N elements in a row.
 * @param N Number of elements
 * @param razao Ratio base element / top element
 * @return The element boundaries
 */
std::vector<REAL> Fileira(int N, REAL razao) { return Graded(0., H, N, 1. / razao); }
/** @brief Number of elements of the chosen mesh: with equal elements the error is the smallest for every N of the study */
const int NElem = 4;
/** @brief Grading ratio (base element / top element) of the chosen mesh */
const REAL Razao = 1.;
/** @brief Reference mesh of the test, which has no analytical solution */
const int NFina = 80;

/**
 * @brief Prints the three errors.
 * @param o Output stream
 * @param e Errors
 * @return The stream
 */
std::ostream &operator<<(std::ostream &o, const Erro &e) {
    return o << std::fixed << std::setprecision(4) << "p_w " << e.pw << ", u_y " << e.u << ", vazao " << e.q
             << std::defaultfloat << std::setprecision(6);
}

/** @brief Study of the error against the number of elements and the grading (resultados/estudo.csv). */
void Estudo() {
    const Coluna fina = Resolve(false, Fileira(NFina, 1.));
    std::ofstream csv(std::string(PASTA) + "/resultados/estudo.csv");
    csv << "caso,elementos,razao,incognitas,pw,uy,vazao\n";
    for (bool saturada : {true, false}) {
        std::cout << (saturada ? "saturada, contra a solucao analitica" : "ensaio, contra a malha fina") << "\n";
        for (int N = 1; N <= 10; ++N)
            for (REAL razao : {1., 0.8, 0.6, 0.5, 0.4, 0.3, 0.2}) {
                const Coluna r = Resolve(saturada, Fileira(N, razao));
                const Erro e = saturada ? CompareAnalitica(r) : CompareMalhaFina(r, fina);
                csv << (saturada ? "saturada," : "ensaio,") << N << "," << razao << "," << r.equacoes << "," << e.pw << ","
                    << e.u << "," << e.q << std::endl;
                std::cout << std::setw(3) << N << std::setw(5) << razao << "  " << e << std::endl;
                if (N == 1) break;
            }
    }
}

/** @brief Study of the effect of the time step on the chosen mesh (resultados/passo.csv). */
void EstudoPasso() {
    std::ofstream csv(std::string(PASTA) + "/resultados/passo.csv");
    csv << "caso,divisao,pw,uy,vazao\n";
    const Coluna fina = Resolve(false, Fileira(NElem, Razao), 16);
    for (bool saturada : {true, false})
        for (int d : {1, 2, 4}) {
            const Coluna r = Resolve(saturada, Fileira(NElem, Razao), d);
            const Erro e = saturada ? CompareAnalitica(r) : CompareMalhaFina(r, fina);
            csv << (saturada ? "saturada," : "ensaio,") << d << "," << e.pw << "," << e.u << "," << e.q << "\n";
            std::cout << (saturada ? "saturada" : "ensaio  ") << ", passos divididos por " << d << ": " << e << std::endl;
        }
}

/**
 * @brief Runs the grading study ("estudo"), the time step study ("passo") or both cases with the chosen mesh.
 * @param argc Number of arguments
 * @param argv Arguments
 * @return Exit code
 */
int main(int argc, char *argv[]) {
    const std::string opcao = argc > 1 ? argv[1] : "", dir = std::string(PASTA) + "/resultados/";
    if (opcao == "estudo") return Estudo(), 0;
    if (opcao == "passo") return EstudoPasso(), 0;
    for (bool saturada : {false, true}) {
        const std::string caso = saturada ? "saturada" : "ensaio";
        const Coluna r = Resolve(saturada, Fileira(NElem, Razao));
        std::ofstream hist(dir + caso + "_historia.csv"), pw(dir + caso + "_pw.csv"), uy(dir + caso + "_uy.csv");
        const Analitica ref(Areia(true));
        hist << "t_s,vazao_m_s,u_topo_m" << (saturada ? ",vazao_ref,u_topo_ref\n" : "\n");
        for (auto &[t, q] : r.vazao) {
            hist << t << "," << q << "," << r.topo.at(t);
            if (saturada) hist << "," << (t > 0. ? ref.Vazao(t) : q) << "," << ref.Deslocamento(0., t);
            hist << "\n";
        }
        pw << "t_s,z_m,pw_kPa," << (saturada ? "pw_ref\n" : "Sw\n"); // at the vertices
        for (auto &[t, perfil] : r.pw)
            for (auto &[z, v] : perfil)
                pw << t << "," << z << "," << v << "," << (saturada ? ref.Pressao(z, t) : r.Sw.at(t).at(z)) << "\n";
        uy << "t_s,z_m,uy_m" << (saturada ? ",uy_ref\n" : "\n"); // at the vertices and the mid-side nodes
        for (auto &[t, perfil] : r.uy)
            for (auto &[z, v] : perfil) {
                uy << t << "," << z << "," << v;
                if (saturada) uy << "," << ref.Deslocamento(z, t);
                uy << "\n";
            }
        std::cout << caso << ": " << r.elementos << " elementos de 8 nos, " << r.equacoes << " incognitas, " << r.passos
                  << " passos, " << REAL(r.iteracoes) / r.passos << " iteracoes por passo\n";
        if (saturada)
            std::cout << "  c = " << ref.c << " m2/s; erro contra a solucao analitica: " << CompareAnalitica(r) << "\n";
        for (auto &[t, perfil] : r.pw)
            std::cout << "  t = " << std::setw(4) << t << " s: topo p_w = " << perfil.begin()->second << " kPa, S_w = "
                      << r.Sw.at(t).begin()->second << ", u_y = " << 1.e3 * r.topo.at(t) << " mm; vazao "
                      << 1.e6 * r.vazao.at(t) << "e-6 m/s\n";
    }
    return 0;
}
