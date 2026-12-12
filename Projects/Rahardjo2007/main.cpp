/**
 * @file main.cpp
 * @brief Rahardjo2007: reproduction of Series B of H. Rahardjo, T. H. Ong, R. B. Rezaur and E. C. Leong (2007),
 * "Factors controlling instability of homogeneous soil slopes under rainfall", J. Geotech. Geoenviron. Eng.
 * 133(12):1532-1543.
 *
 * Series B (Table 2 of the paper): homogeneous slope with H_s = 10 m at 45 degrees (Fig. 2), initial water table
 * H_w = 5 m below the toe (rising 7 degrees into the soil mass), initial suction limited to 75 kPa, constant rainfall
 * I_r for 24 h, the three soils of Table 1 (f10,-4, f50,-5 and f100,-6) and seven intensities per soil; the FS along
 * 48 h (Fig. 5), the minimum FS against I_r (Figs. 6 and 7) and the position of the water table at the minimum FS
 * (Tables 3 and 5).
 *
 * The transient models (those of docs/nao_saturado/secoes_rahardjo.tex and of RainTransient):
 *   iii (the default): rigid skeleton and passive air, only the water seepage (the SEEP/W of the paper);
 *   ii:  coupled with passive air: the elastic skeleton (E, nu) is solved together, p_a = 0 in the whole domain;
 *   i:   the full model: coupled and with active air (p_a free, p_a = 0 only at the surface nodes; Brooks-Corey k_ra
 *        with lambda = 3 and floor 1e-4; mu_w / mu_a = 55.6).
 *   iv:  model i with the elastoplastic skeleton in the transient: the Mohr-Coulomb of the soil (c', phi' = psi, the
 *        same as in the factor) in place of the elastic one; the geostatic state already yields where the weight
 *        exceeds the criterion.
 * In the coupled models the transient starts from the geostatic state (the weight with the initial pressures frozen,
 * then u = 0 keeping the stress) and the skeleton is elastic in i and ii (the Mohr-Coulomb with c' = 1e9: the
 * transient only gives the pressures and the strain) and elastoplastic in iv. The FS is always the SRM (the paper uses
 * the simplified Bishop of SLOPE/W), with the pressures of the transient frozen (in i, p_w and p_a; with chi = 1 the
 * effective stress is sigma - p_w and p_a does not enter the strength).
 *
 * Usage: Rahardjo2007 [solo=f10|f50|f100] [I=<mm/h>] [modelo=iii|ii|i|iv] [E=2e4] [nu=0.3]
 *                   [tempos=artigo|<k>h|t1,...] [horas=48] [dt=0.1] [nref=4] [fs0=0.8] [dx=1] [eta0=0.003] [r=1.15]
 *                   [etamax=0.025] [saida=rah] [so_transiente=0|1] [grava_malha=<prefix>] [campos=t1,t2,...]
 *                   [chuva=24] [kramin=1e-4] [a=<kPa>] [ks=<m/s>] [newton_verbose=<h>] [linhas=x1,x2,...]
 *                   [tensoes=0|1] [tensoes_fel=0.1] [estado=0|1]
 *   I: the intensity (mm/h; default 1 k_s of the soil); tempos: the instants of the FS (artigo: those of Fig. 5, 0, 1,
 *   2, 3, 6, 12, 24, 28, 32, 40 and 48 h; <k>h: every k hours up to horas; or the list); dt: the transient time step
 *   (h); nref: the levels of the adaptive refinement of the factor; dx, eta0, r, etamax: the mesh of the transient
 *   (columns every dx m; layers in fractions of the height of each column, the first eta0 next to the surface,
 *   growing with ratio r up to etamax); campos: the instants (among those of the FS) at which it writes the p_w field
 *   (<pre>_campo_<t>h.csv) and the final mesh of the factor with the plastic indicator (<pre>_fator_<t>h.csv)
 *   E, nu: the elastic skeleton of the coupled models (kPa; the paper does not give them: those of det_3solos)
 *   fs0: the F with which the SRM applies the weight before the F path (SetSRMStart; 0.8 is the default of
 *   UnsatAnalysis; if the slope does not stand with it, UnsatAnalysis tries fs0/2). Tested with 0.1: the same FS
 *   (0.8260 against 0.8259 on the saturated plateau of f10 at 900 mm/h at 12 h; 2.0983 against 2.0980 at 0 h), 15 to
 *   25 % more expensive per FS
 *   chuva: the rainfall duration (h; the paper uses 24 h in all series); kramin: the floor of k_ra in model i (the
 *   default of TPZUnsaturatedHydraulics, 1e-4); a, ks: the Fredlund-Xing a (kPa) and the k_s (m/s) in place of those
 *   of the soil (the name becomes a<a>_ks<ks>; the other parameters are those of Table 1, equal in the three soils);
 *   succao: the limit of the initial suction (kPa; 75 in the paper; a large value removes the limit: hydrostatic up
 *   to the surface); newton_verbose=<h>: the Newton iterations of the transient from instant h on (diagnostic);
 *   linhas: the control verticals (x in m; LC1 = 20 and LC2 = 35 in the paper): p_w and p_a at all their nodes, at the
 *   instants of tempos=, in <prefix>_linhas.csv; tensoes=1 (with linhas=): also the effective stress on them, from the
 *   equilibrium with the weight and the pressures of the instant in an almost elastic material (strength /
 *   tensoes_fel; in iv, that of the transient itself), in <prefix>_tensoes.csv (see TensoesLinhas); estado=1: the
 *   state of the transient at each instant of tempos=, in <prefix>_estado_<t>h.csv (see GravaEstado); campos=todos:
 *   the field and the mesh of the factor at all instants of tempos=
 *   The assumptions of the paper, for tests (the defaults are those of the paper and of the report):
 *   retencao=fx|vg [avg=<1/kPa>] [nvg=<n>]: the retention curve, Fredlund-Xing (the default) or van Genuchten
 *     (S_wr = 0);
 *     krw=potencia|mualem: k_rw = S_e^4 (Leong and Rahardjo; the default) or Mualem-van Genuchten (with the n of vg),
 *     tabulated up to S_e = 1 - vg_tab (MualemTabelado.h, straight-line closure; vg_tab=1e-3) because of n < 2;
 *     kra=bc|mualem: k_ra of Brooks-Corey (lambda = 3; the default) or of Mualem-van Genuchten (only in model i)
 *   chi=constante|sw: chi = tan(phi^b)/tan(phi') (the default, with phib=26: chi = 1) or chi = S_w;
 *     phib=<degrees>
 *   gama=constante|mistura [gamas=<kN/m3>]: 20 kN/m3 in the whole domain (the default) or
 *     (1 - n) gamma_s + n S_w gamma_w (gamma_s default 28.34: 20 kN/m3 saturated)
 *   chuva_vertical=0|1: the rainfall per metre of inclined surface (the default, the unit flux of SEEP/W) or per
 *     metre of horizontal projection
 *   rotulo=<text>: appended to the file prefix (_<rotulo>)
 *   externo=<prefix>: the FS with the pressures of another program (the CODE_BRIGHT of the verification), without the
 *     transient: at each instant of tempos it reads <prefix>_<t>h.csv (header and lines x,y,p_w,p_a in kPa, the nodes
 *     of the transient mesh; p_a only in model i) and runs the same factor; writes <pre>_fs.csv
 *   The factor (the defaults are those of the paper), for the mesh and method studies:
 *   nunif=<k>: the uniform divisions of the initial mesh of the factor (1: sides of ~5 m, 140 triangles)
 *   frac=<f>: the triangles marked in the refinement are those with indicator >= f of the largest (0.1); frac=0 marks
 *     all, that is, uniform refinement with the same operator (each triangle in 4) and nested meshes: 140, 560, 2240,
 *     8960 and 35840 triangles at levels 0 to 4
 *   patamar=<tol>, maxpassos=<n>: the end of the F path (SetPlateauTolerance, 1e-3, and SetMaxPathSteps, 100)
 *   compara=1: at each level, after the arc-length SRM, the conventional SRM (prescribed factors every 0.2 starting
 *     from the F of the weight, bisection down to 0.01, cap of 25 Newton corrections) on the same model, with the
 *     memory restored to the starting state; at the last level, the table of variants (Variantes): the arc again with
 *     the default (it must give the same FS) and with plateau 1e-2, 1e-4 and 1e-5, and the conventional with another
 *     cap, another tolerance, another increment, without the retry, with the give-up rules of the arc (and tolerance
 *     0.01, 0.001 and 1e-4) and with tight controls (the reference). compara=2: the table at all levels. compara=3:
 *     only at the last level, the second table: the list with increments of 0.1, 0.05 and 0.02 without the retry, and
 *     with increments of 0.1 and 0.05 and the give-up rules (with and without the retry), plus the base and the arc
 *     with plateau 1e-4 and 1e-5. Writes <pre>_metodos.csv (one line per instant, level and method)
 *   caminho=1: the equilibrium path of each method (F against the largest displacement from the state of the
 *     weight), in <pre>_caminho_<t>h.csv; in the conventional one, also the factors that did not converge (ok = 0)
 * Outputs: <pre>_fs.csv (FS, refinement levels, pressures, water table at the crest, at mid-face and at the toe,
 *   category of Table 3, times, p_a) and <pre>_nivel.csv (the water table metre by metre at each instant of the FS),
 *   with <pre> = <saida>_<solo>_<I> in model iii and <saida>_<modelo>_<solo>_<I> in the others, plus _D<chuva> if the
 *   rainfall is not 24 h and _kra<kramin> if the floor is not the default; <pre>_refino.csv: one line per instant and
 *   level of the factor (triangles, equations, FS, times, the work of the SRM counted in assemblies and
 *   factorizations, the end of the path and the marked ones)
 *
 * The pieces are those of SlopeRandomFieldRefinement (UnsatModel, UnsatAnalysis, HPMaterial, LayerGMesh,
 * PointLocator, RainTransient), and the material and the factor are those of its rahardjo.cpp (the deterministic
 * rainfall driver), without changes.
 */

#include "HPMaterial.h"
#include "LayerGMesh.h"
#include "MualemTabelado.h"
#include "PointLocator.h"
#include "RainTransient.h"
#include "UnsatAnalysis.h"
#include "UnsatModel.h"

#include "Plasticity/TPZElasticResponse.h"
#include "Plasticity/TPZMatUnsaturatedUPwPa.h"
#include "Plasticity/TPZPlasticStepVoigt.h"
#include "Plasticity/TPZYCMohrCoulombPV2.h"
#include "TPZGeoLinear.h"
#include "TPZSpStructMatrix.h"
#include "pzgeotriangle.h"
#include "pzstepsolver.h"
#include "tpzgeoelrefpattern.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

/** @brief Mohr-Coulomb plastic model with elastic response */
using TMC = TPZPlasticStepVoigt<TPZYCMohrCoulombPV2, TPZElasticResponse>;
/** @brief Unsaturated material with the Mohr-Coulomb model and memory TPZUnsaturatedMem */
using TUnsat = TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>;
/** @brief HPMaterial of TUnsat: integration rule 2 (p_u - 1) in each element */
using TUnsatHP = HPMaterial<TUnsat>;

/** @brief Material and boundary ids (those of TriGMesh): -1 base, -2 right, -3 ground at the toe, -4 crest, -5 left,
 * -6 face */
enum EIds { matSolo = 1, base = -1, right = -2, topright = -3, topleft = -4, left = -5, face = -6 };
/** @brief Unit weight of water (kN/m3) */
constexpr REAL gammaW = 9.81;

/** @brief The slope of Fig. 2 (H = 10 m at 45 degrees): corners in counterclockwise order (left base, right base,
 * ground at the toe on the right, toe, crest, crest on the left); the crest at x = 30 m, the toe at x = 40 m */
const std::vector<std::vector<REAL>> gTalude = {{0, 0}, {70, 0}, {70, 20}, {40, 20}, {30, 30}, {0, 30}};
/** @brief Coordinates of the crest, the toe and the right end of the slope (m) */
constexpr REAL xCrista = 30., xPe = 40., yCrista = 30., yPe = 20., xFim = 70.;
/**
 * @brief Height of the ground surface at abscissa x
 * @param x Abscissa (m)
 * @return Surface height y (m)
 */
static REAL Superficie(REAL x) { return x <= xCrista ? yCrista : x >= xPe ? yPe : yCrista - (x - xCrista); }

/** @brief A soil of Table 1 (what changes from one to another: the Fredlund-Xing a and the k_s) */
struct Solo {
    /** @brief Name of the soil */
    std::string nome;
    /** @brief Fredlund-Xing a (kPa) */
    REAL a;
    /** @brief Saturated hydraulic conductivity k_s (m/s) */
    REAL ks;
};
/** @brief The three soils of Table 1 */
static const std::vector<Solo> gSolos = {{"f10", 10., 1.e-4}, {"f50", 50., 1.e-5}, {"f100", 100., 1.e-6}};
/** @brief What is equal in the three soils (kN, m, kPa); E and nu are not in the paper (limit equilibrium) and do
 * not change the FS */
struct SoloComum {
    /** @brief c' and phi' (phi^b = phi' = 26 degrees: chi = 1) */
    REAL c = 10., phi = 26. * M_PI / 180.;
    /** @brief Unit weight, the same above and below the water table */
    REAL gamma = 20.;
    /** @brief Elastic constants of the skeleton */
    REAL E = 2.e4, nu = 0.3;
};

/** @brief Options of the driver (the command-line options documented in the file header) */
struct Opcoes {
    /** @brief Soil */
    Solo solo = gSolos[1];
    /** @brief Rainfall intensity (mm/h; < 0: 1 k_s) */
    REAL I = -1.;
    /** @brief Transient model: iii, ii, i or iv */
    std::string modelo = "iii";
    /** @brief Elastic skeleton of the coupled models */
    REAL E = SoloComum().E, nu = SoloComum().nu;
    /** @brief Whether the model is coupled (all but iii) */
    bool Acoplado() const { return modelo != "iii"; }
    /** @brief Whether the air is active (models i and iv) */
    bool ArAtivo() const { return modelo == "i" || modelo == "iv"; }
    /** @brief Whether the skeleton is elastoplastic in the transient (model iv) */
    bool Plastico() const { return modelo == "iv"; }
    /** @brief The ERainModel of the chosen model */
    ERainModel Modelo() const {
        return ArAtivo() ? ERainModel::ECoupledActiveAir : Acoplado() ? ERainModel::ECoupledPassiveAir
                                                                      : ERainModel::EUncoupled;
    }
    /** @brief Instants of the FS (h) */
    std::vector<REAL> tempos;
    /** @brief Text of the option tempos= */
    std::string tempos_txt = "artigo";
    /** @brief Final time and time step of the transient (h) */
    REAL horas = 48., dt = 0.1;
    /** @brief Levels of the adaptive refinement of the factor */
    int nref = 4;
    /** @brief The F of the weight in the SRM */
    REAL fs0 = 0.8;
    /** @brief Mesh of the transient: column width, first layer, growth ratio and maximum layer */
    REAL dx = 1., eta0 = 0.003, r = 1.15, etamax = 0.025;
    /** @brief Output prefix and prefix of the mesh files (grava_malha=) */
    std::string saida = "rah", gravaMalha;
    /** @brief Only the transient, without the factor */
    bool soTransiente = false;
    /** @brief Instants at which the p_w field and the final mesh of the factor are written */
    std::vector<REAL> campos;
    /** @brief Control verticals (x, m): p_w and p_a at their nodes at each instant */
    std::vector<REAL> linhas;
    /** @brief The rainfall duration (h) */
    REAL chuva = 24.;
    /** @brief The floor of k_ra (the default of TPZUnsaturatedHydraulics) */
    REAL kraMin = 1.e-4;
    /** @brief >= 0: the Newton iterations of the transient from this instant (h) on, for diagnostics */
    REAL verboseDesde = -1.;
    /** @brief > 0: in place of the a and of the k_s of the soil */
    REAL aSolo = -1., ksSolo = -1.;
    /** @brief The limit of the initial suction (kPa; the paper uses 75) */
    REAL succao = 75.;
    /** @brief With linhas=: the effective stress on the verticals at each instant (TensoesLinhas) */
    bool tensoes = false;
    /** @brief The F of the almost elastic material of the stresses (strength / fel) */
    REAL fel = 0.1;
    /** @brief The state of the transient at each instant (GravaEstado) */
    bool estado = false;
    /** @brief campos=todos: the field and the mesh of the factor at all instants of tempos= */
    bool camposTodos = false;
    // the assumptions of the paper (the defaults are its own)
    /** @brief fx (Fredlund-Xing) or vg (van Genuchten, with avg and nvg) */
    std::string retencao = "fx";
    /** @brief van Genuchten: alpha (1/kPa) and n */
    REAL avg = -1., nvg = -1.;
    /** @brief potencia (k_s S_e^4) or mualem (tabulated Mualem-van Genuchten) */
    std::string krw = "potencia";
    /** @brief bc (Brooks-Corey) or mualem (Mualem-van Genuchten of the air) */
    std::string kra = "bc";
    /** @brief The cap S_e = 1 - eps of the tabulated Mualem */
    REAL vgTab = 1.e-3;
    /** @brief chi = S_w (in place of tan(phi^b)/tan(phi')) */
    bool chiSw = false;
    /** @brief phi^b (degrees) */
    REAL phib = 26.;
    /** @brief Unit weight (1 - n) gamma_s + n S_w gamma_w */
    bool mistura = false;
    /** @brief gamma_s (kN/m3; < 0: the value that gives 20 kN/m3 saturated) */
    REAL gamas = -1.;
    /** @brief The rainfall per metre of horizontal projection */
    bool chuvaVertical = false;
    /** @brief Appended to the prefix */
    std::string rotulo;
    /** @brief The FS with the pressures of another program: <externo>_<t>h.csv (without the transient) */
    std::string externo;
    // the factor: the mesh, the marking and the end of the path (the defaults are those of the paper) and the
    // comparison of the methods
    /** @brief Uniform divisions of the initial mesh of the factor (TriGMesh) */
    int nunif = 1;
    /** @brief Marked: indicator >= frac of the largest (0: all, uniform refinement) */
    REAL frac = 0.1;
    /** @brief The plateau of the F path (SetPlateauTolerance) */
    REAL patamar = 1.e-3;
    /** @brief The steps of the F path (SetMaxPathSteps) */
    int maxPassos = 100;
    /** @brief 1: the conventional SRM at each level and the table of variants at the last; 2: the table at all;
     * 3: only the second table (smaller increments), at the last level */
    int compara = 0;
    /** @brief The equilibrium path of each method in <pre>_caminho_<t>h.csv */
    bool caminho = false;
};

/** @brief The assumptions read by the Material (the factor and the transient use the same material); filled in main */
static Opcoes gHip;
/** @brief The tabulated Mualem k_r (krw=mualem) */
static TabelaVG gTabVG;

/**
 * @brief Parses a comma-separated list of numbers
 * @param s Text with the numbers separated by commas
 * @return The numbers
 */
static std::vector<REAL> Lista(const std::string &s) {
    std::vector<REAL> v;
    std::stringstream ss(s);
    for (std::string t; std::getline(ss, t, ',');) v.push_back(std::stod(t));
    return v;
}

/**
 * @brief Reads the command-line options (key=value); an invalid option prints a message and exits
 * @param argc Number of arguments
 * @param argv Arguments
 * @return The options, with the derived quantities (soil, intensity, gamma_s and instants) filled in
 */
static Opcoes LeOpcoes(int argc, char **argv) {
    Opcoes op;
    for (int i = 1; i < argc; i++) {
        const std::string s = argv[i];
        const size_t eq = s.find('=');
        const std::string k = s.substr(0, eq), v = eq == std::string::npos ? "" : s.substr(eq + 1);
        bool ok = true;
        if (k == "solo") {
            ok = false;
            for (const Solo &so : gSolos)
                if (so.nome == v) op.solo = so, ok = true;
        } else if (k == "I") op.I = std::stod(v);
        else if (k == "modelo") op.modelo = v, ok = v == "iii" || v == "ii" || v == "i" || v == "iv";
        else if (k == "E") op.E = std::stod(v);
        else if (k == "nu") op.nu = std::stod(v);
        else if (k == "tempos") op.tempos_txt = v;
        else if (k == "horas") op.horas = std::stod(v);
        else if (k == "dt") op.dt = std::stod(v);
        else if (k == "nref") op.nref = std::stoi(v);
        else if (k == "fs0") op.fs0 = std::stod(v);
        else if (k == "dx") op.dx = std::stod(v);
        else if (k == "eta0") op.eta0 = std::stod(v);
        else if (k == "r") op.r = std::stod(v);
        else if (k == "etamax") op.etamax = std::stod(v);
        else if (k == "saida") op.saida = v;
        else if (k == "grava_malha") op.gravaMalha = v;
        else if (k == "so_transiente") op.soTransiente = std::stoi(v) != 0;
        else if (k == "campos") v == "todos" ? void(op.camposTodos = true) : void(op.campos = Lista(v));
        else if (k == "linhas") op.linhas = Lista(v);
        else if (k == "tensoes") op.tensoes = std::stoi(v) != 0;
        else if (k == "tensoes_fel") op.fel = std::stod(v), ok = op.fel > 0.;
        else if (k == "estado") op.estado = std::stoi(v) != 0;
        else if (k == "chuva") op.chuva = std::stod(v), ok = op.chuva > 0.;
        else if (k == "kramin") op.kraMin = std::stod(v), ok = op.kraMin > 0. && op.kraMin < 1.;
        else if (k == "newton_verbose") op.verboseDesde = std::stod(v), ok = op.verboseDesde >= 0.;
        else if (k == "a") op.aSolo = std::stod(v), ok = op.aSolo > 0.;
        else if (k == "ks") op.ksSolo = std::stod(v), ok = op.ksSolo > 0.;
        else if (k == "succao") op.succao = std::stod(v), ok = op.succao > 0.;
        else if (k == "retencao") op.retencao = v, ok = v == "fx" || v == "vg";
        else if (k == "avg") op.avg = std::stod(v), ok = op.avg > 0.;
        else if (k == "nvg") op.nvg = std::stod(v), ok = op.nvg > 1.;
        else if (k == "krw") op.krw = v, ok = v == "potencia" || v == "mualem";
        else if (k == "kra") op.kra = v, ok = v == "bc" || v == "mualem";
        else if (k == "vg_tab") op.vgTab = std::stod(v), ok = op.vgTab >= 1.e-5 && op.vgTab <= 0.1;
        else if (k == "chi") op.chiSw = v == "sw", ok = v == "sw" || v == "constante";
        else if (k == "phib") op.phib = std::stod(v), ok = op.phib > 0. && op.phib <= 26.;
        else if (k == "gama") op.mistura = v == "mistura", ok = v == "mistura" || v == "constante";
        else if (k == "gamas") op.gamas = std::stod(v), ok = op.gamas > 0.;
        else if (k == "chuva_vertical") op.chuvaVertical = std::stoi(v) != 0;
        else if (k == "rotulo") op.rotulo = v, ok = !v.empty();
        else if (k == "externo") op.externo = v, ok = !v.empty();
        else if (k == "nunif") op.nunif = std::stoi(v), ok = op.nunif >= 0 && op.nunif <= 6;
        else if (k == "frac") op.frac = std::stod(v), ok = op.frac >= 0. && op.frac <= 1.;
        else if (k == "patamar") op.patamar = std::stod(v), ok = op.patamar > 0.;
        else if (k == "maxpassos") op.maxPassos = std::stoi(v), ok = op.maxPassos > 0;
        else if (k == "compara") op.compara = std::stoi(v), ok = op.compara >= 0 && op.compara <= 3;
        else if (k == "caminho") op.caminho = std::stoi(v) != 0;
        else ok = false;
        if (!ok) {
            std::fprintf(stderr, "opcao invalida: %s\n", argv[i]);
            std::exit(1);
        }
    }
    if (op.aSolo > 0. || op.ksSolo > 0.) { // a soil outside Table 1: the given a and k_s, the rest equal
        if (op.aSolo > 0.) op.solo.a = op.aSolo;
        if (op.ksSolo > 0.) op.solo.ks = op.ksSolo;
        char nm[64];
        std::snprintf(nm, sizeof nm, "a%g_ks%g", op.solo.a, op.solo.ks);
        op.solo.nome = nm;
    }
    if (op.I < 0.) op.I = op.solo.ks * 3.6e6;
    if (op.retencao == "vg" && !(op.avg > 0. && op.nvg > 1.)) {
        std::fprintf(stderr, "retencao=vg: de avg (1/kPa) e nvg (> 1)\n");
        std::exit(1);
    }
    if ((op.krw == "mualem" || op.kra == "mualem") && op.retencao != "vg") {
        std::fprintf(stderr, "krw=mualem e kra=mualem usam o n do van Genuchten: retencao=vg avg=... nvg=...\n");
        std::exit(1);
    }
    if (op.gamas < 0.) op.gamas = (20. - 0.45 * 9.81) / (1. - 0.45); // 20 kN/m3 saturated (n = 0.45)
    if (op.tempos_txt == "artigo") op.tempos = {0, 1, 2, 3, 6, 12, 24, 28, 32, 40, 48};
    else if (op.tempos_txt.back() == 'h') {
        const REAL k = std::stod(op.tempos_txt.substr(0, op.tempos_txt.size() - 1));
        for (int i = 0; i * k <= op.horas + 1.e-9; i++) op.tempos.push_back(i * k);
    } else op.tempos = Lista(op.tempos_txt);
    op.tempos.erase(std::remove_if(op.tempos.begin(), op.tempos.end(), [&](REAL t) { return t > op.horas + 1.e-9; }),
                    op.tempos.end());
    return op;
}

/**
 * @brief Mesh of the transient: layers that follow the ground (LayerGMesh), columns every dx m passing through the
 * crest and the toe, layers in fractions of the height of each column, thin next to the surface (the first with eta0)
 * and growing with ratio r up to etamax
 * @param dx Column width (m)
 * @param eta0 First layer, next to the surface (fraction of the column height)
 * @param r Growth ratio of the layers
 * @param etamax Maximum layer (fraction of the column height)
 * @return The geometric mesh
 */
static TPZGeoMesh *MalhaTransiente(REAL dx, REAL eta0, REAL r, REAL etamax) {
    LayerGMeshData d;
    d.superficie = {{0., yCrista}, {xCrista, yCrista}, {xPe, yPe}, {xFim, yPe}};
    d.idSuperficie = {topleft, face, topright};
    d.idMaterial = matSolo, d.idBase = base, d.idEsquerda = left, d.idDireita = right;
    // columns: each stretch (0-30, 30-40, 40-70) in parts of ~dx
    for (auto [a, b] : std::vector<std::pair<REAL, REAL>>{{0., xCrista}, {xCrista, xPe}, {xPe, xFim}}) {
        const int n = std::max(1, int(std::lround((b - a) / dx)));
        for (int i = d.xs.empty() ? 0 : 1; i <= n; i++) d.xs.push_back(a + (b - a) * i / n);
    }
    d.eta = {1.};
    for (REAL q : GeometricSteps(1., eta0, r, etamax)) d.eta.push_back(d.eta.back() - q);
    d.eta.back() = 0.;
    std::reverse(d.eta.begin(), d.eta.end());
    d.quadrilateros = false;
    return LayerGMesh(d);
}

/**
 * @brief Initial mesh of the factor, that of rahardjo.cpp (TriGMesh with 1 uniform division: sides of ~5 m), refined
 * afterwards by the plastic indicator; defined at the end of this file
 * @param points Corners of the slope
 * @param ref Number of uniform refinements
 * @return The geometric mesh
 */
TPZGeoMesh *TriGMesh(const std::vector<std::vector<REAL>> &points, int ref);

/**
 * @brief The hydraulic laws (retention, k_rw and k_ra) of the options. They belong to the material of
 * MaterialRahardjo of rahardjo.cpp: associated Mohr-Coulomb; Fredlund-Xing with C(psi) = 1, n = m = 1 and
 * theta_s = 0.45; k_w = k_s Theta^4; passive air; chi = tan(phi^b)/tan(phi') = 1 (the suction part of Eq. 5 of the
 * paper); without coupling: in the transient only the water seeps (skeleton at rest) and in the factor the pressures
 * stay frozen
 * @param r Rainfall data (soil parameters)
 * @param kraMin Floor of k_ra
 * @return The hydraulic laws
 */
static TPZUnsaturatedHydraulics Hidraulica(const RainData &r, REAL kraMin = 1.e-4) {
    TPZUnsaturatedHydraulics h;
    if (gHip.retencao == "vg") { // the assumptions (retencao=vg, krw=, kra=): the defaults are those of the paper
        h.fRetention = TPZUnsaturatedHydraulics::EVanGenuchten;
        h.fAVG = gHip.avg, h.fBVG = gHip.nvg, h.fSwr = 0.;
    } else {
        h.fRetention = TPZUnsaturatedHydraulics::EFredlundXing;
        h.fA = r.aFX, h.fN = r.nFX, h.fM = r.mFX;
    }
    h.fKrw = TPZUnsaturatedHydraulics::EPowerLaw;
    h.fPower = r.power;
    if (gHip.krw == "mualem") UsaTabela(h, gTabVG); // tabulated Mualem-van Genuchten up to S_e = 1 - eps
    h.fKra = gHip.kra == "mualem" ? TPZUnsaturatedHydraulics::EMualemAir
                                  : TPZUnsaturatedHydraulics::EBrooksCorey; // the air stays passive in models iii and ii
    h.fKraMin = kraMin; // the floor of k_ra (only counts in i)
    return h;
}

/**
 * @brief The soil material (associated Mohr-Coulomb, hydraulics of Hidraulica) shared by the factor and the transient
 * @param r Rainfall data (soil parameters)
 * @param kraMin Floor of k_ra
 * @return A new material (ownership goes to the caller)
 */
static TUnsatHP *Material(const RainData &r, REAL kraMin = 1.e-4) {
    const SoloComum s;
    TPZElasticResponse ER;
    ER.SetEngineeringData(s.E, s.nu);
    auto *mat = new TUnsatHP(matSolo);
    mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(s.phi, s.phi, s.c, ER), ER));
    mat->SetHydraulics(Hidraulica(r, kraMin));
    if (gHip.chiSw) mat->SetBishop(TUnsat::EChiSaturation);
    else mat->SetBishop(TUnsat::EChiConstant, std::tan(r.phib) / std::tan(s.phi));
    mat->SetPorosity(r.n);
    mat->SetBiot(1., 0.);
    mat->SetWaterBulkModulus(r.Kw);
    mat->SetConductivity(r.ks, gammaW, 1.e-3 / 1.8e-5);
    mat->SetAir(1.2 * 9.81e-3, 101.325);
    if (gHip.mistura) mat->SetUnitWeightMixture(gHip.gamas);
    else mat->SetUnitWeight(s.gamma);
    mat->SetLumpedStorage(true);
    mat->SetHydroMechanicalCoupling(false);
    return mat;
}

/**
 * @brief The material of the transient mesh: in iii, the Material (the skeleton stays at rest: the strength does not
 * enter); in the coupled models, the coupling of the mass equations on and the elastic skeleton (the same
 * Mohr-Coulomb with c' = 1e9: the projection is always the elastic one)
 * @param r Rainfall data (soil parameters)
 * @param op Options (model, elastic constants and k_ra floor)
 * @return A new material (ownership goes to the caller)
 */
static TUnsatHP *MaterialTransiente(const RainData &r, const Opcoes &op) {
    TUnsatHP *mat = Material(r, op.kraMin);
    if (!op.Acoplado()) return mat;
    if (!op.Plastico()) { // i and ii: the elastic skeleton; iv: the Mohr-Coulomb of the soil stays (that of the factor)
        TPZElasticResponse ER;
        ER.SetEngineeringData(op.E, op.nu);
        const REAL phi = SoloComum().phi;
        mat->SetPlasticModel(TMC(TPZYCMohrCoulombPV2(phi, phi, 1.e9, ER), ER));
    }
    mat->SetHydroMechanicalCoupling(true); // the S_pi alpha d(eps_v) terms in the mass equations
    return mat;
}

/**
 * @brief Displacement boundary conditions: base clamped, lateral sides fixed only in x
 * @param m Model that receives the conditions
 */
static void Apoios(UnsatModel<TUnsatHP> &m) {
    m.AddDirichletBC(right, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(left, TUnsat::EDirichletU, 0, {0});
    m.AddDirichletBC(base, TUnsat::EDirichletU, 0, {0, 1});
}

// ---- 3. the factor (the FatorAdaptativo of rahardjo.cpp): SRM with the p_w pressures of the transient (one per node
// of its mesh), adaptive refinement redone from scratch at each instant: TriGMesh(1) and nref levels in h (marked:
// sqrt(J2(eps_p)) >= 0.1 of the largest). niveis: the FS of each level; pa: p_a at the nodes of the transient (active
// air; empty: 0)
// The options nunif=, frac=, patamar= and maxpassos= change the initial mesh, the marking and the end of the F path
// (gHip)

/** @brief Memory of the integration points of the factor material (a copy keeps the starting state) */
using TMemoriaFator = std::decay_t<decltype(*std::declval<TUnsatHP &>().GetMemory())>;

/** @brief What Fator writes besides the FS (whatever is open): one line per level in the refino file; with compara=,
 * one line per method and level in the metodos file; with caminho=1, the steps of each method in the caminho file */
struct SaidaFator {
    /** @brief Instant (h) */
    REAL t = 0.;
    /** @brief Output streams (null: not written) */
    std::ostream *refino = nullptr, *metodos = nullptr, *caminho = nullptr;
};
/** @brief Header of the refino csv file */
static const char *gCabRefino =
    "t_h,nivel,triangulos,eq_livres,eq_total,FS,s_montagem,s_srm,s_refino,passos,tangentes,residuos,fatoracoes,solucoes,"
    "newton_falhos,arco_falhos,tang_peso,res_peso,fim,marcados,umax\n";
/** @brief Header of the metodos csv file */
static const char *gCabMetodos =
    "t_h,nivel,triangulos,eq_livres,metodo,dF,tol,teto,nova,diverge,subida,patamar,maxpassos,FS,F_falha,dF_fim,fim,s,"
    "tangentes,residuos,fatoracoes,solucoes,newton_falhos,arco_falhos,tang_peso,res_peso,passos,tentativas,umax\n";
/** @brief Header of the caminho csv file */
static const char *gCabCaminho = "nivel,metodo,passo,F,dF,umax,l,l_pedido,it,ok\n";

/** @brief The analysis type of the factor */
using TAnalise = UnsatAnalysis<TUnsatHP>;

/** @brief A variant of the method comparison (compara=): the F path by arc-length with another plateau, or the
 * conventional SRM (prescribed factors and bisection) with the controls c */
struct Variante {
    /** @brief Name of the variant */
    std::string nome;
    /** @brief Arc-length (true) or conventional (false) */
    bool arco = false;
    /** @brief Plateau tolerance of the arc */
    REAL patamar = 1.e-3;
    /** @brief Maximum number of path steps of the arc */
    int passos = 100;
    /** @brief Controls of the conventional SRM */
    TAnalise::ListControls c;
    /** @brief At all levels (the others, only at the last) */
    bool todos = false;
};

/**
 * @brief The table of variants: the base of the conventional one at all levels; the other variants change one
 * control at a time. tabela = 2 (compara=3): the second table, only at the last level, with the smaller increments of
 * the list crossed with the retry and with the give-up rules; the base and the arc with plateau 1e-5 enter again, so
 * that the cost and the reference come from the same run and the same mesh
 * @param tabela 1: the first table; 2: the second table
 * @return The variants
 */
static std::vector<Variante> Variantes(int tabela = 1) {
    std::vector<Variante> v;
    auto arco = [&v](const std::string &nome, REAL patamar, int passos) {
        Variante x;
        x.nome = nome, x.arco = true, x.patamar = patamar, x.passos = passos;
        v.push_back(x);
    };
    auto conv = [&v](const std::string &nome, REAL dF, REAL tol, int teto) -> Variante & {
        Variante x;
        x.nome = nome, x.c.dF = dF, x.c.tol = tol, x.c.maxIt = teto;
        v.push_back(x);
        return v.back();
    };
    if (tabela == 2) {
        conv("conv", 0.2, 0.01, 25);
        arco("arco_p1e-4", 1.e-4, 400);
        arco("arco_p1e-5", 1.e-5, 400); // reference
        conv("conv_semnova_dF0.1", 0.1, 0.01, 25).c.retry = false;
        conv("conv_semnova_dF0.05", 0.05, 0.01, 25).c.retry = false;
        conv("conv_semnova_dF0.02", 0.02, 0.01, 25).c.retry = false;
        struct Ab {
            const char *nome;
            REAL dF, tol;
            bool nova;
        };
        for (const Ab &x : {Ab{"conv_aborto_dF0.1", 0.1, 0.01, true}, Ab{"conv_aborto_dF0.05", 0.05, 0.01, true},
                            Ab{"conv_aborto_dF0.05_tol1e-4", 0.05, 1.e-4, true},
                            Ab{"conv_semnova_aborto_dF0.05", 0.05, 0.01, false},
                            Ab{"conv_semnova_aborto_dF0.02", 0.02, 0.01, false}}) {
            Variante &ab = conv(x.nome, x.dF, x.tol, 25);
            ab.c.diverge = 1., ab.c.subida = 5, ab.c.retry = x.nova;
        }
        return v;
    }
    conv("conv", 0.2, 0.01, 25).todos = true;
    arco("arco_rep", gHip.patamar, gHip.maxPassos); // the default again: it must give the FS of the level
    arco("arco_p1e-2", 1.e-2, 100);
    arco("arco_p1e-4", 1.e-4, 400);
    arco("arco_p1e-5", 1.e-5, 400); // reference
    conv("conv_teto10", 0.2, 0.01, 10);
    conv("conv_teto50", 0.2, 0.01, 50);
    conv("conv_teto100", 0.2, 0.01, 100);
    conv("conv_tol0.05", 0.2, 0.05, 25);
    conv("conv_tol0.001", 0.2, 0.001, 25);
    conv("conv_dF0.5", 0.5, 0.01, 25);
    conv("conv_dF0.1", 0.1, 0.01, 25);
    conv("conv_dF0.05", 0.05, 0.01, 25);
    conv("conv_semnova", 0.2, 0.01, 25).c.retry = false;
    // with the give-up rules of the arc step (residual above the load, or rising from the 5th assembly on)
    for (const auto &[nome, tol] : std::vector<std::pair<std::string, REAL>>{
             {"conv_aborto", 0.01}, {"conv_aborto_tol0.001", 0.001}, {"conv_aborto_tol1e-4", 1.e-4}}) {
        Variante &ab = conv(nome, 0.2, tol, 25);
        ab.c.diverge = 1., ab.c.subida = 5;
    }
    conv("conv_ref", 0.05, 1.e-4, 100); // reference
    return v;
}

/**
 * @brief Formats a number in fixed notation
 * @param x Number
 * @param casas Number of decimal places
 * @return The text
 */
static std::string Num(REAL x, int casas = 8) {
    char b[48];
    std::snprintf(b, sizeof b, "%.*f", casas, x);
    return b;
}

/**
 * @brief Writes one line of <pre>_metodos.csv: the method that has just run in the analysis a (v null: the arc of the
 * level)
 * @param f Output stream
 * @param t Instant (h)
 * @param nivel Refinement level
 * @param ntri Number of triangles
 * @param a Analysis that ran the method
 * @param v Variant (null: the arc of the level)
 * @param fs FS found
 * @param seg Time spent (s)
 */
static void LinhaMetodo(std::ostream &f, REAL t, int nivel, int64_t ntri, TAnalise &a, const Variante *v, REAL fs, double seg) {
    const auto &w = a.WorkCount(), &wp = a.WeightWork();
    const auto &cam = a.PathHistory();
    const bool arco = !v || v->arco;
    f << t << "," << nivel << "," << ntri << "," << a.FreeEquations().size() << "," << (v ? v->nome : "arco") << ",";
    if (arco) f << ",,,,,," << (v ? v->patamar : gHip.patamar) << "," << (v ? v->passos : gHip.maxPassos) << ",";
    else f << v->c.dF << "," << v->c.tol << "," << v->c.maxIt << "," << v->c.retry << "," << v->c.diverge << ","
           << v->c.subida << ",,,";
    f << Num(fs) << ",";
    REAL falha = -1.; // conventional: the smallest F above the FS that did not converge
    if (!arco)
        for (const auto &tr : a.Trials())
            if (!tr.ok && tr.F > fs && (falha < 0. || tr.F < falha)) falha = tr.F;
    if (falha > 0.) f << Num(falha) << "," << Num(falha - fs);
    else f << "," << (arco && !cam.empty() ? Num(cam.back().dv) : "");
    f << "," << a.PathEnd() << "," << seg << "," << w.tangentes << "," << w.residuos << "," << w.fatoracoes << ","
      << w.solucoes << "," << w.newtonFalhos << "," << w.arcoFalhos << "," << wp.tangentes << "," << wp.residuos << ","
      << cam.size() << ",";
    if (!arco) f << a.Trials().size();
    f << "," << (cam.empty() ? 0. : cam.back().umax) << "\n";
    f.flush();
}

/**
 * @brief Writes the steps of the method that has just run, in <pre>_caminho_<t>h.csv: the state of the weight (step
 * 0), the accepted steps and, in the conventional one, the factors that did not converge (ok = 0, no displacement)
 * @param f Output stream
 * @param nivel Refinement level
 * @param a Analysis that ran the method
 * @param nome Name of the method
 * @param arco Whether the method is the arc-length one
 */
static void LinhasCaminho(std::ostream &f, int nivel, TAnalise &a, const std::string &nome, bool arco) {
    const auto &cam = a.PathHistory();
    if (cam.empty()) return;
    f << nivel << "," << nome << ",0," << Num(cam.front().v - cam.front().dv) << ",0,0,0,0,0,1\n";
    if (arco) {
        for (const auto &p : cam)
            f << nivel << "," << nome << "," << p.passo << "," << Num(p.v) << "," << Num(p.dv) << "," << p.umax << ","
              << p.l << "," << p.lPedido << "," << p.it << ",1\n";
    } else {
        REAL Fok = cam.front().v - cam.front().dv;
        int n = 0;
        for (const auto &tr : a.Trials()) {
            f << nivel << "," << nome << "," << ++n << "," << Num(tr.F) << "," << Num(tr.F - Fok) << "," << tr.umax
              << ",0,0," << tr.it << "," << tr.ok << "\n";
            if (tr.ok) Fok = tr.F;
        }
    }
    f.flush();
}

/**
 * @brief The factor of safety by the SRM with the pressures of the transient frozen, with the adaptive refinement
 * redone from scratch (see the comment above this section)
 * @param r Rainfall data (soil parameters)
 * @param loc Locator of the transient mesh
 * @param pw p_w at the nodes of the transient mesh
 * @param pa p_a at the nodes of the transient mesh (empty: 0)
 * @param fs0 The F with which the SRM applies the weight
 * @param nref Levels of the adaptive refinement
 * @param niveis Output: the FS of each level
 * @param arqMalha File for the final mesh with the plastic indicator (empty: not written)
 * @param sai Extra outputs (refino, metodos, caminho); null: none
 * @return The FS of the last level
 */
static REAL Fator(const RainData &r, const PointLocator &loc, const std::vector<REAL> &pw, const std::vector<REAL> &pa,
                  REAL fs0, int nref, std::vector<REAL> &niveis, const std::string &arqMalha = "",
                  const SaidaFator *sai = nullptr) {
    using Clock = std::chrono::steady_clock;
    auto seg = [](Clock::time_point a) { return std::chrono::duration<double>(Clock::now() - a).count(); };
    TPZGeoMesh *g = TriGMesh(gTalude, gHip.nunif);
    std::unique_ptr<UnsatModel<TUnsatHP>> m;
    std::unique_ptr<TAnalise> a;
    REAL fs = 0.;
    niveis.clear();
    for (int k = 0;; k++) {
        const auto tm = Clock::now();
        a.reset(); // the analysis before the model (it points to it)
        m = std::make_unique<UnsatModel<TUnsatHP>>();
        m->SetGeoMesh(g);
        Apoios(*m);
        m->SetMaterial(Material(r));
        m->CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
        a = std::make_unique<TAnalise>(*m);
        a->SetVerbose(std::getenv("SRM_VERBOSE") != nullptr);
        TUnsatHP *mat = m->Material();
        a->SetLoadFactorFunction([mat](REAL l) { mat->SetGravityFactor(l); }, false);
        a->SetStrengthReductionFunction([mat](REAL F) { mat->PlasticModel().SetStrengthReductionFactor(F); });
        a->SetSRMStart(fs0);
        a->SetPlateauTolerance(gHip.patamar);
        a->SetMaxPathSteps(gHip.maxPassos);
        a->SetFrozenPressures([&](int espaco, const TPZVec<REAL> &x) {
            if (espaco == 2 && !pa.empty()) return loc.Interpolate(x[0], x[1], pa);
            return espaco == 1 ? loc.Interpolate(x[0], x[1], pw) : 0.;
        });
        const bool compara = sai && sai->metodos && gHip.compara > 0;
        std::unique_ptr<TMemoriaFator> partida; // compara=: the starting state (without stresses), for each variant
        if (compara) partida = std::make_unique<TMemoriaFator>(*mat->GetMemory());
        int64_t ntri = 0;
        for (TPZGeoEl *gel : g->ElementVec())
            if (gel && gel->Dimension() == 2 && !gel->HasSubElement()) ntri++;
        const double sMonta = seg(tm);
        const auto ts = Clock::now();
        a->ResetWork();
        fs = a->SRMArcLength();
        const double sSRM = seg(ts);
        niveis.push_back(fs);
        const auto tr = Clock::now();
        const std::vector<REAL> ind = a->PlasticIndicator();
        const REAL vmax = *std::max_element(ind.begin(), ind.end());
        std::set<int64_t> marcados;
        TPZGeoMesh *gNova = nullptr;
        if (k < nref) {
            for (TPZGeoEl *gel : g->ElementVec())
                if (gel && gel->Dimension() == 2 && ind[gel->Index()] >= gHip.frac * vmax) marcados.insert(gel->Index());
            std::vector<int64_t> pai;
            gNova = m->RefinedGeoMesh(marcados, pai);
        }
        const double sRef = seg(tr);
        if (sai && sai->refino) {
            const auto &w = a->WorkCount(), &wp = a->WeightWork();
            const auto &cam = a->PathHistory();
            *sai->refino << sai->t << "," << k << "," << ntri << "," << a->FreeEquations().size() << ","
                         << m->CompMesh()->NEquations() << "," << Num(fs) << "," << sMonta << "," << sSRM << "," << sRef
                         << "," << cam.size() << "," << w.tangentes << "," << w.residuos << "," << w.fatoracoes << ","
                         << w.solucoes << "," << w.newtonFalhos << "," << w.arcoFalhos << "," << wp.tangentes << ","
                         << wp.residuos << "," << a->PathEnd() << "," << marcados.size() << ","
                         << (cam.empty() ? 0. : cam.back().umax) << "\n";
            sai->refino->flush();
        }
        if (sai && sai->caminho) LinhasCaminho(*sai->caminho, k, *a, "arco", true);
        if (k == nref && !arqMalha.empty()) { // the final mesh of the factor with the plastic indicator of each triangle
            std::ofstream f(arqMalha);
            f << "x1,y1,x2,y2,x3,y3,sqrtJ2_eps_p\n";
            for (TPZGeoEl *gel : g->ElementVec()) {
                if (!gel || gel->Dimension() != 2 || gel->HasSubElement() || gel->NCornerNodes() != 3) continue;
                for (int i = 0; i < 3; i++) f << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1) << ",";
                f << ind[gel->Index()] << "\n";
            }
        }
        // compara=: the other methods on the same model, each from the starting state. The refinement has already been
        // decided by the arc of the level (ind): the meshes are the same with or without the comparison
        if (compara) {
            LinhaMetodo(*sai->metodos, sai->t, k, ntri, *a, nullptr, fs, sSRM);
            for (const Variante &v : Variantes(gHip.compara == 3 ? 2 : 1)) {
                if (!(v.todos || k == nref || gHip.compara == 2)) continue;
                *mat->GetMemory() = *partida;
                a->ResetWork();
                const auto tv = Clock::now();
                REAL fv = 0.;
                if (v.arco) {
                    a->SetPlateauTolerance(v.patamar);
                    a->SetMaxPathSteps(v.passos);
                    fv = a->SRMArcLength();
                } else fv = a->SRMListBisection(v.c);
                LinhaMetodo(*sai->metodos, sai->t, k, ntri, *a, &v, fv, seg(tv));
                if (sai->caminho) LinhasCaminho(*sai->caminho, k, *a, v.nome, v.arco);
            }
        }
        if (k == nref) break;
        g = gNova;
    }
    return fs;
}

// ---- 3b. tensoes=1 (with linhas=): the effective stress on the control verticals at each instant, for the
// Mohr-Coulomb Phi1 of the paper figure. In i, ii and iii, the equilibrium with the whole weight and the pressures of
// the instant frozen (as in the factor), redone from scratch at each instant in an almost elastic material: the
// strength divided by fel (0.1: c' x 10 and tan(phi') x 10; if some point yields, the number of triangles is printed
// on the terminal), on another copy of the transient mesh. In iv, the stress from the memory of the transient itself
// (the elastoplastic skeleton). The control verticals are sides of triangles of the transient mesh. In each triangle
// with a side on a vertical, the stress (linear in the triangle in the elastic case: u quadratic) comes from the
// integration points by least squares in 1, x, y and is evaluated at the ends and at the middle of the side; the mean
// of the triangles on both sides goes to <prefix>_tensoes.csv: t_h,x,y,sxx,syy,szz,sxy (the Bishop effective stress
// of the memory, kPa, tension positive; with chi = 1, sigma + p_w), p_w, p_a at the point, dep, the largest sqrt(J2)
// of the plastic strain since the initial state of the triangles of the point, and plast, 1 if any of them yields
// now. The Phi1 (with the c' and phi' of the soil) is computed in the figure script

/** @brief Memory of the integration points of the material (a copy keeps the reference state) */
using TMemoria = std::decay_t<decltype(*std::declval<TUnsatHP &>().GetMemory())>;

/**
 * @brief The plastic indicator of a point: sqrt(J2) of the plastic strain since the reference (in the coupled models,
 * the initial state: after the geostatic state the memory keeps eps_p - eps_t, ResetDisplacementReference); whether
 * the point yields now (the return type of the last accepted step, m_m_type != 0) is read separately by the callers
 * @param m Memory item of the point
 * @param ref Memory item of the reference state
 * @return sqrt(J2) of the plastic strain relative to the reference
 */
static REAL DeformacaoPlastica(const TPZUnsaturatedMem &m, const TPZUnsaturatedMem &ref) {
    TPZTensor<REAL> ep = m.m_elastoplastic_state.m_eps_p;
    ep -= ref.m_elastoplastic_state.m_eps_p;
    ep.XY() *= 0.5; // the memory keeps the engineering shear
    ep.XZ() *= 0.5;
    ep.YZ() *= 0.5;
    return std::sqrt(std::max<REAL>(ep.J2(), 0.));
}

/** @brief Effective stress on the control verticals at each instant (tensoes=1), see the comment above */
class TensoesLinhas {
public:
    /**
     * @brief Models i, ii and iii: the almost elastic equilibrium in a model of its own, redone at each instant
     * @param r Rainfall data (soil parameters)
     * @param op Options
     * @param loc Locator of the transient mesh
     */
    TensoesLinhas(const RainData &r, const Opcoes &op, const PointLocator &loc)
        : fLoc(loc), fFel(op.fel), fLinhas(op.linhas) {
        fModelo = std::make_unique<UnsatModel<TUnsatHP>>();
        fModelo->SetGeoMesh(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax)); // ~UnsatModel deletes it
        Apoios(*fModelo);
        fModelo->SetMaterial(Material(r));
        fModelo->CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
        fAnalise = std::make_unique<UnsatAnalysis<TUnsatHP>>(*fModelo);
        TUnsatHP *mat = fModelo->Material();
        fAnalise->SetLoadFactorFunction([mat](REAL l) { mat->SetGravityFactor(l); }, false);
        fAnalise->SetStrengthReductionFunction([mat](REAL F) { mat->PlasticModel().SetStrengthReductionFactor(F); });
        fPartida = std::make_unique<TMemoria>(*mat->GetMemory()); // without stresses
        fM = fModelo.get();
        fRef = fPartida.get();
        ColetaLados();
        std::printf("  tensoes nas verticais: equilibrio quase elastico (%zu lados de triangulos, %lld equacoes, "
                    "resistencia / %g)\n", fLados.size(), (long long)fModelo->CompMesh()->NEquations(), fFel);
    }
    /**
     * @brief Model iv: the stress from the memory of the transient itself, without solving anything
     * @param transiente Model of the transient
     * @param ref Memory of the initial state
     * @param op Options
     * @param loc Locator of the transient mesh
     */
    TensoesLinhas(UnsatModel<TUnsatHP> &transiente, const TMemoria &ref, const Opcoes &op, const PointLocator &loc)
        : fLoc(loc), fFel(op.fel), fLinhas(op.linhas), fM(&transiente), fRef(&ref) {
        ColetaLados();
        std::printf("  tensoes nas verticais: as do transiente (%zu lados de triangulos)\n", fLados.size());
    }
    /** @brief Destroys the analysis before the model */
    ~TensoesLinhas() {
        fAnalise.reset(); // the analysis before the model (it points to it); the model deletes the geometric mesh
        fModelo.reset();
    }

    /**
     * @brief Evaluates the stresses on the verticals at instant t and writes the lines of <prefix>_tensoes.csv
     * @param t Instant (h)
     * @param pw p_w at the nodes of the transient mesh
     * @param pa p_a at the nodes of the transient mesh (empty: 0)
     * @param out Output stream
     */
    void Avalia(REAL t, const std::vector<REAL> &pw, const std::vector<REAL> &pa, std::ostream &out) {
        if (fModelo && !Resolve(t, pw, pa)) return;
        std::vector<std::map<int64_t, std::pair<std::array<REAL, 6>, int>>> soma(fLinhas.size());
        for (const Lado &l : fLados) {
            std::array<std::array<REAL, 3>, 4> c;
            REAL dep = 0., plast = 0.;
            if (!Ajuste(l.cel, c, dep, plast)) continue;
            for (REAL y : {l.y0, 0.5 * (l.y0 + l.y1), l.y1}) {
                auto &[sm, n] = soma[l.k][std::llround(y * 1.e6)];
                for (int q = 0; q < 4; q++) sm[q] += c[q][0] + c[q][1] * fLinhas[l.k] + c[q][2] * y;
                sm[4] = std::max(sm[4], dep);
                sm[5] = std::max(sm[5], plast);
                n++;
            }
        }
        for (size_t k = 0; k < fLinhas.size(); k++)
            for (const auto &[chave, v] : soma[k]) {
                const REAL y = REAL(chave) * 1.e-6, xc = fLinhas[k];
                out << t << "," << xc << "," << y;
                for (int q = 0; q < 4; q++) out << "," << v.first[q] / v.second;
                out << "," << fLoc.Interpolate(xc, y, pw) << "," << (pa.empty() ? 0. : fLoc.Interpolate(xc, y, pa)) << ","
                    << v.first[4] << "," << v.first[5] << "\n";
            }
    }

private:
    /** @brief A triangle side on a control vertical */
    struct Lado {
        /** @brief The vertical */
        int k;
        /** @brief The triangle */
        TPZCompEl *cel;
        /** @brief The ends of the side on the vertical */
        REAL y0, y1;
    };
    /**
     * @brief The almost elastic equilibrium of the instant, from the state without stresses
     * @param t Instant (h)
     * @param pw p_w at the nodes of the transient mesh
     * @param pa p_a at the nodes of the transient mesh (empty: 0)
     * @return Whether the equilibrium converged
     */
    bool Resolve(REAL t, const std::vector<REAL> &pw, const std::vector<REAL> &pa) {
        TUnsatHP *mat = fModelo->Material();
        *mat->GetMemory() = *fPartida;
        fAnalise->SetFrozenPressures([&](int espaco, const TPZVec<REAL> &x) {
            if (espaco == 2 && !pa.empty()) return fLoc.Interpolate(x[0], x[1], pa);
            return espaco == 1 ? fLoc.Interpolate(x[0], x[1], pw) : 0.;
        });
        mat->PlasticModel().SetStrengthReductionFactor(fFel);
        TPZFMatrix<STATE> x(fModelo->CompMesh()->NEquations(), 1, 0.);
        int it = 0;
        if (!fAnalise->Newton(x, 1., it)) {
            std::printf("  tensoes: o equilibrio nao convergiu em t = %g h\n", t);
            return false;
        }
        fAnalise->AcceptSolution();
        // plastic: sqrt(J2(eps_p)) above 1e-9 (the elastic case leaves only round-off, near 1e-16)
        const std::vector<REAL> ind = fAnalise->PlasticIndicator();
        const long npl = long(std::count_if(ind.begin(), ind.end(), [](REAL v) { return v > 1.e-9; }));
        const REAL vmax = ind.empty() ? 0. : *std::max_element(ind.begin(), ind.end());
        if (npl) std::printf("  tensoes: %ld triangulos plasticos em t = %g h (sqrt(J2(eps_p)) ate %.3g)\n", npl, t, vmax);
        else if (t == 0.) std::printf("  tensoes: elastico (sqrt(J2(eps_p)) ate %.3g)\n", vmax);
        return true;
    }
    /** @brief Collects the triangles of the model with a side on a vertical */
    void ColetaLados() {
        TUnsatHP *mat = fM->Material();
        for (TPZCompEl *cel : fM->CompMesh()->ElementVec()) {
            if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != mat->Id()) continue;
            TPZGeoEl *gel = cel->Reference();
            if (gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
            for (int k = 0; k < int(fLinhas.size()); k++) {
                std::vector<REAL> ys;
                for (int i = 0; i < 3; i++)
                    if (std::abs(gel->NodePtr(i)->Coord(0) - fLinhas[k]) < 1.e-6) ys.push_back(gel->NodePtr(i)->Coord(1));
                if (ys.size() == 2) fLados.push_back({k, cel, std::min(ys[0], ys[1]), std::max(ys[0], ys[1])});
            }
        }
    }
    /**
     * @brief The stress of the triangle, linear, from the integration points (least squares)
     * @param cel The triangle
     * @param c Output: c[q] = coefficients of 1, x, y of sxx, syy, szz, sxy
     * @param dep Output: the largest sqrt(J2) of the plastic strain since the reference
     * @param plast Output: 1 if some point yields now
     * @return Whether the fit succeeded
     */
    bool Ajuste(TPZCompEl *cel, std::array<std::array<REAL, 3>, 4> &c, REAL &dep, REAL &plast) {
        TUnsatHP *mat = fM->Material();
        const TPZIntPoints &regra = cel->GetIntegrationRule();
        TPZManVector<int64_t> mem;
        cel->GetMemoryIndices(mem);
        const int np = regra.NPoints();
        if (np < 3 || int(mem.size()) != np) return false;
        REAL A[3][7] = {}; // [A^T A | A^T b] with the 4 components
        TPZManVector<REAL, 3> qsi(2, 0.), X(3, 0.);
        REAL w;
        dep = plast = 0.;
        for (int ip = 0; ip < np; ip++) {
            regra.Point(ip, qsi, w);
            cel->Reference()->X(qsi, X);
            const TPZUnsaturatedMem &mi = mat->MemItem(mem[ip]);
            TPZTensor<REAL> s = mi.m_sigma;
            dep = std::max(dep, DeformacaoPlastica(mi, (*fRef)[mem[ip]]));
            if (mi.m_elastoplastic_state.m_m_type != 0) plast = 1.;
            const REAL f[3] = {1., X[0], X[1]}, v[4] = {s.XX(), s.YY(), s.ZZ(), s.XY()};
            for (int i = 0; i < 3; i++) {
                for (int j = 0; j < 3; j++) A[i][j] += f[i] * f[j];
                for (int q = 0; q < 4; q++) A[i][3 + q] += f[i] * v[q];
            }
        }
        for (int i = 0; i < 3; i++) { // Gauss with partial pivoting
            int p = i;
            for (int j = i + 1; j < 3; j++)
                if (std::abs(A[j][i]) > std::abs(A[p][i])) p = j;
            if (std::abs(A[p][i]) < 1.e-14) return false;
            for (int j = 0; j < 7; j++) std::swap(A[i][j], A[p][j]);
            for (int j = 0; j < 3; j++) {
                if (j == i) continue;
                const REAL m = A[j][i] / A[i][i];
                for (int q = i; q < 7; q++) A[j][q] -= m * A[i][q];
            }
        }
        for (int q = 0; q < 4; q++)
            for (int i = 0; i < 3; i++) c[q][i] = A[i][3 + q] / A[i][i];
        return true;
    }
    /** @brief The model of its own (i, ii and iii); empty in iv */
    std::unique_ptr<UnsatModel<TUnsatHP>> fModelo;
    /** @brief The analysis of the model of its own */
    std::unique_ptr<UnsatAnalysis<TUnsatHP>> fAnalise;
    /** @brief Memory of the starting state (without stresses) */
    std::unique_ptr<TMemoria> fPartida;
    /** @brief Locator of the transient mesh */
    const PointLocator &fLoc;
    /** @brief The F of the almost elastic material */
    REAL fFel;
    /** @brief The control verticals (x, m) */
    std::vector<REAL> fLinhas;
    /** @brief The model the stress comes from: the own one or that of the transient */
    UnsatModel<TUnsatHP> *fM = nullptr;
    /** @brief The reference memory of the plastic strain */
    const TMemoria *fRef = nullptr;
    /** @brief The triangle sides on the verticals */
    std::vector<Lado> fLados;
};

/**
 * @brief estado=1: writes the state of the transient at the instant, in <prefix>_estado_<t>h.csv, one triangle of the
 * transient mesh per line: the vertices (x, y) with p_w, p_a and the displacement since the geostatic state (u_x, u_y;
 * zero in iii), and of the element the mean effective stress of the integration points (sxx, syy, szz, sxy; kPa,
 * tension positive; zero in iii), the largest sqrt(J2) of the plastic strain since the initial state (dep), the
 * fraction of the points that yield now (plast) and the mean S_w (sw, from the memory)
 * @param mT Model of the transient
 * @param aT Analysis of the transient
 * @param ref Memory of the initial state
 * @param pw p_w at the nodes of the transient mesh
 * @param pa p_a at the nodes of the transient mesh (empty: 0)
 * @param arq Output file name
 */
static void GravaEstado(UnsatModel<TUnsatHP> &mT, TPZUnsatAnalysis &aT, const TMemoria &ref, const std::vector<REAL> &pw,
                        const std::vector<REAL> &pa, const std::string &arq) {
    std::ofstream f(arq);
    f << "x1,y1,x2,y2,x3,y3,pw1,pw2,pw3,pa1,pa2,pa3,ux1,uy1,ux2,uy2,ux3,uy3,sxx,syy,szz,sxy,dep,plast,sw\n";
    TUnsatHP *mat = mT.Material();
    const auto &du = aT.DispEq();
    for (TPZCompEl *cel : mT.CompMesh()->ElementVec()) {
        if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != mat->Id()) continue;
        TPZGeoEl *gel = cel->Reference();
        if (gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
        int64_t no[3];
        for (int i = 0; i < 3; i++) no[i] = gel->NodeIndex(i);
        for (int i = 0; i < 3; i++) f << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1);
        for (int i = 0; i < 3; i++) f << "," << pw[no[i]];
        for (int i = 0; i < 3; i++) f << "," << (pa.empty() ? 0. : pa[no[i]]);
        for (int i = 0; i < 3; i++) {
            const auto it = du.find(no[i]);
            f << "," << (it == du.end() ? 0. : aT.X().GetVal(it->second, 0)) << ","
              << (it == du.end() ? 0. : aT.X().GetVal(it->second + 1, 0));
        }
        TPZManVector<int64_t> mem;
        cel->GetMemoryIndices(mem);
        REAL sm[4] = {0., 0., 0., 0.}, dep = 0., plast = 0., sw = 0.;
        int n = 0;
        for (int64_t im : mem) {
            if (im < 0) continue;
            const TPZUnsaturatedMem &mi = mat->MemItem(im);
            TPZTensor<REAL> sg = mi.m_sigma;
            sm[0] += sg.XX(), sm[1] += sg.YY(), sm[2] += sg.ZZ(), sm[3] += sg.XY();
            dep = std::max(dep, DeformacaoPlastica(mi, ref[im]));
            plast += mi.m_elastoplastic_state.m_m_type != 0 ? 1. : 0.;
            sw += mi.fS;
            n++;
        }
        for (int q = 0; q < 4; q++) f << "," << (n ? sm[q] / n : 0.);
        f << "," << dep << "," << (n ? plast / n : 0.) << "," << (n ? sw / n : 1.) << "\n";
    }
}

/**
 * @brief The water table at abscissa x: the top of the saturated zone that comes from the base (going up, the first
 * p_w < 0); the surface if p_w >= 0 up to it
 * @param loc Locator of the transient mesh
 * @param pw p_w at the nodes of the transient mesh
 * @param x Abscissa (m)
 * @return Height of the water table (m)
 */
static REAL Nivel(const PointLocator &loc, const std::vector<REAL> &pw, REAL x) {
    const REAL ys = Superficie(x) - 1.e-6, h = 0.02;
    REAL y0 = 0., p0 = loc.Interpolate(x, 0., pw);
    if (p0 < 0.) return 0.;
    for (REAL y = h;; y += h) {
        const REAL y1 = std::min(y, ys), p1 = loc.Interpolate(x, y1, pw);
        if (p1 < 0.) return y0 + (y1 - y0) * p0 / (p0 - p1);
        if (y1 >= ys) return Superficie(x);
        y0 = y1, p0 = p1;
    }
}
/**
 * @brief The category of Table 3 of the paper: I, the water table reaches the crest; II, mid-face; III, the toe; IV,
 * it does not reach
 * @param nCrista Water table at the crest (m)
 * @param nMeio Water table at mid-face (m)
 * @param nPe Water table at the toe (m)
 * @return "I", "II", "III" or "IV"
 */
static std::string Categoria(REAL nCrista, REAL nMeio, REAL nPe) {
    const REAL tol = 0.05; // m
    if (nCrista >= yCrista - tol) return "I";
    if (nMeio >= 0.5 * (yCrista + yPe) - tol) return "II";
    if (nPe >= yPe - tol) return "III";
    return "IV";
}

/**
 * @brief Writes the triangles of a mesh (x1,y1,x2,y2,x3,y3 per line), for the figure of the report
 * @param g Geometric mesh
 * @param arq Output file name
 */
static void GravaMalha(TPZGeoMesh *g, const std::string &arq) {
    std::ofstream f(arq);
    f << "x1,y1,x2,y2,x3,y3\n";
    for (TPZGeoEl *gel : g->ElementVec()) {
        if (!gel || gel->Dimension() != 2 || gel->HasSubElement()) continue;
        for (int i = 0; i < gel->NCornerNodes(); i++)
            f << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1);
        f << "\n";
    }
}

/**
 * @brief The prefix of the output files: <saida>[_<modelo>]_<solo>_<I>[_D<chuva>][_kra<piso>][_semlimite][_<rotulo>]
 * @param op Options
 * @return The prefix
 */
static std::string Prefixo(const Opcoes &op) {
    char sI[32], sD[32], sK[32];
    std::snprintf(sI, sizeof sI, "%g", op.I);
    std::snprintf(sD, sizeof sD, "_D%g", op.chuva);
    std::snprintf(sK, sizeof sK, "_kra%g", op.kraMin);
    return op.saida + (op.modelo == "iii" ? "" : "_" + op.modelo) + "_" + op.solo.nome + "_" + sI +
           (op.chuva != 24. ? sD : "") + (op.kraMin != 1.e-4 ? sK : "") + (op.succao != 75. ? "_semlimite" : "") +
           (op.rotulo.empty() ? "" : "_" + op.rotulo);
}

// ---- 5. the FS with the pressures of another program (externo=<prefix>): at each instant of tempos it reads
// <prefix>_<t>h.csv (x,y,p_w,p_a in kPa, one node of the transient mesh per line) and runs the same factor. The nodes
// are found by the column (the mesh columns are at integer x) and by the nearest y, within 1 mm (the file may have
// the coordinates with 6 digits); all the nodes of the triangles must come in the file

/**
 * @brief The largest p_a with free air: S_a >= 0.1 % (in the saturated zone p_a is only the variable of the system,
 * without air) and away from the lateral sides (at the top of the stretch with fixed p_w, the p_w tied to the initial
 * level leaves p_a > p_w without there being air there)
 * @param h Hydraulic laws
 * @param gm Geometric mesh of the transient
 * @param pw p_w at the nodes
 * @param pa p_a at the nodes
 * @return The largest p_a with free air (kPa)
 */
static REAL PaLivre(const TPZUnsaturatedHydraulics &h, TPZGeoMesh *gm, const std::vector<REAL> &pw,
                    const std::vector<REAL> &pa) {
    REAL m = 0.;
    for (size_t i = 0; i < pa.size() && i < pw.size() && int64_t(i) < gm->NNodes(); i++) {
        const REAL x = gm->NodeVec()[i].Coord(0);
        if (x < 1.e-6 || x > xFim - 1.e-6 || pa[i] <= pw[i]) continue;
        REAL S, G;
        h.Retention(pa[i] - pw[i], S, G);
        if (1. - S >= 1.e-3) m = std::max(m, pa[i]);
    }
    return m;
}

/**
 * @brief Runs the factor with the pressures read from files of another program (externo=), for each instant of
 * tempos, and writes <pre>_fs.csv and <pre>_refino.csv (and the metodos and caminho files if requested)
 * @param op Options
 * @param r Rainfall data (soil parameters)
 * @return 0 on success, 1 if a file or a node is missing
 */
static int FatorExterno(const Opcoes &op, const RainData &r) {
    std::unique_ptr<TPZGeoMesh> gm(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax));
    const PointLocator loc(gm.get());
    std::map<int64_t, std::vector<std::pair<REAL, int64_t>>> coluna; // rounded x (mm) -> (y, node) in order
    std::set<int64_t> usados;                                        // the nodes of the triangles
    for (TPZGeoEl *gel : gm->ElementVec()) {
        if (!gel || gel->Dimension() != 2) continue;
        for (int i = 0; i < gel->NCornerNodes(); i++) usados.insert(gel->NodeIndex(i));
    }
    for (int64_t no : usados) {
        const TPZGeoNode &nd = gm->NodeVec()[no];
        coluna[std::llround(nd.Coord(0) * 1.e3)].push_back({nd.Coord(1), no});
    }
    for (auto &[x, v] : coluna) std::sort(v.begin(), v.end());
    const std::string pre = Prefixo(op);
    std::ofstream ff(pre + "_fs.csv"), fr(pre + "_refino.csv"), fm;
    ff << "t_h,FS,niveis,pw_min,pw_max,pa_min,pa_max,s_fator,pa_livre\n";
    fr << gCabRefino;
    if (op.compara) fm.open(pre + "_metodos.csv"), fm << gCabMetodos;
    std::printf("  o FS com as pressoes de %s_<t>h.csv (%zu nos)\n", op.externo.c_str(), usados.size());
    std::printf("  %5s %8s %8s %8s %8s %8s\n", "t(h)", "FS", "pw min", "pw max", "pa max", "s fator");
    for (REAL t : op.tempos) {
        char tt[32];
        std::snprintf(tt, sizeof tt, "%g", t);
        const std::string arq = op.externo + "_" + tt + "h.csv";
        std::ifstream f(arq);
        if (!f) {
            std::fprintf(stderr, "sem o arquivo %s\n", arq.c_str());
            return 1;
        }
        std::vector<REAL> pw(gm->NNodes(), 0.), pa;
        if (op.ArAtivo()) pa.assign(gm->NNodes(), 0.);
        std::set<int64_t> lidos;
        std::string linha;
        std::getline(f, linha); // the header
        while (std::getline(f, linha)) {
            if (linha.empty()) continue;
            std::replace(linha.begin(), linha.end(), ',', ' ');
            std::stringstream ss(linha);
            REAL x, y, p, a = 0.;
            if (!(ss >> x >> y >> p)) continue;
            ss >> a;
            const auto c = coluna.find(std::llround(x * 1.e3));
            int64_t no = -1;
            if (c != coluna.end()) {
                const auto &v = c->second;
                auto it = std::lower_bound(v.begin(), v.end(), std::make_pair(y, int64_t(-1)));
                REAL melhor = 1.e-3;
                for (auto j = (it == v.begin() ? it : it - 1); j != v.end() && j <= it; ++j)
                    if (std::abs(j->first - y) < melhor) melhor = std::abs(j->first - y), no = j->second;
            }
            if (no < 0) {
                std::fprintf(stderr, "%s: nenhum no da malha em (%g, %g)\n", arq.c_str(), x, y);
                return 1;
            }
            pw[no] = p;
            if (!pa.empty()) pa[no] = a;
            lidos.insert(no);
        }
        if (lidos.size() != usados.size()) {
            std::fprintf(stderr, "%s: %zu nos lidos, a malha tem %zu\n", arq.c_str(), lidos.size(), usados.size());
            return 1;
        }
        REAL pmin = 1.e30, pmax = -1.e30, amin = 0., amax = 0.;
        for (int64_t no : usados) {
            pmin = std::min(pmin, pw[no]), pmax = std::max(pmax, pw[no]);
            if (!pa.empty()) amin = std::min(amin, pa[no]), amax = std::max(amax, pa[no]);
        }
        const REAL alivre = PaLivre(Hidraulica(r), gm.get(), pw, pa); // the nodes outside the mesh have p_w = p_a = 0: they are left out
        const auto tf = std::chrono::steady_clock::now();
        std::vector<REAL> niveis;
        std::ofstream fcam;
        if (op.caminho) fcam.open(pre + "_caminho_" + tt + "h.csv"), fcam << gCabCaminho;
        SaidaFator sai;
        sai.t = t, sai.refino = &fr, sai.metodos = op.compara ? &fm : nullptr, sai.caminho = op.caminho ? &fcam : nullptr;
        const REAL fs = Fator(r, loc, pw, pa, op.fs0, op.nref, niveis, "", &sai);
        const double sF = std::chrono::duration<double>(std::chrono::steady_clock::now() - tf).count();
        std::string nv;
        for (REAL v : niveis) nv += (nv.empty() ? "" : ";") + std::to_string(v);
        ff << t << "," << fs << "," << nv << "," << pmin << "," << pmax << "," << amin << "," << amax << "," << sF << ","
           << alivre << "\n";
        ff.flush();
        std::printf("  %5g %8.4f %8.2f %8.2f %8.2f %8.1f\n", t, fs, pmin, pmax, amax, sF);
        std::fflush(stdout);
    }
    return 0;
}

/**
 * @brief Driver of Series B: reads the options, runs the transient rain and the FS at each instant of tempos, and
 * writes the output files described in the file header
 * @param argc Number of arguments
 * @param argv Arguments
 * @return 0 on success
 */
int main(int argc, char **argv) {
    using Clock = std::chrono::steady_clock;
    const auto t0 = Clock::now();
    const Opcoes op = LeOpcoes(argc, argv);
    if (!op.gravaMalha.empty()) {
        std::unique_ptr<TPZGeoMesh> a(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax)), b(TriGMesh(gTalude, 1));
        GravaMalha(a.get(), op.gravaMalha + "_transiente.csv");
        GravaMalha(b.get(), op.gravaMalha + "_fator.csv");
        return 0;
    }
    const Solo &s = op.solo;
    gHip = op;
    if (op.krw == "mualem") gTabVG = MualemTabelado(op.nvg, 0., op.avg, op.vgTab, EFechoVG::Reta);
    RainData r;
    r.aFX = s.a, r.ks = s.ks;
    r.phib = op.phib * M_PI / 180.;
    r.rainVertical = op.chuvaVertical;
    r.intensity = op.I, r.duration = op.chuva;
    r.suctionMax = op.succao;
    r.dt = op.dt, r.dtMin = op.dt / 64.;
    r.xToe = xPe, r.yToe = yPe; // level 5 m below the toe, rising 7 degrees; suction up to 75 kPa (the defaults of RainData)
    std::printf("Rahardjo (2007), Serie B: solo %s (a = %g kPa, k_s = %g m/s), I_r = %g mm/h (%.4g k_s) por %g h, "
                "transiente ate %g h (dt = %g h), modelo (%s)%s\n",
                s.nome.c_str(), s.a, s.ks, op.I, op.I / (s.ks * 3.6e6), op.chuva, op.horas, op.dt, op.modelo.c_str(),
                op.Plastico() ? ": acoplado, ar ativo, esqueleto elastoplastico (Mohr-Coulomb do solo)"
                : op.ArAtivo() ? ": acoplado, ar ativo (p_a = 0 so na superficie)"
                : op.Acoplado() ? ": acoplado, ar passivo" : ": esqueleto rigido, ar passivo");
    if (op.Acoplado() && !op.Plastico()) std::printf("  esqueleto elastico: E = %g kPa, nu = %g\n", op.E, op.nu);
    if (op.ArAtivo()) std::printf("  ar: piso de k_ra = %g\n", op.kraMin);

    std::printf("  SRM: peso com F = %g, %d niveis adaptativos\n", op.fs0, op.nref);
    if (op.nunif != 1 || op.frac != 0.1 || op.patamar != 1.e-3 || op.maxPassos != 100)
        std::printf("  fator: malha inicial com %d divisoes, marcados com indicador >= %g do maior%s, patamar %g, ate %d "
                    "passos\n", op.nunif, op.frac, op.frac == 0. ? " (refinamento uniforme)" : "", op.patamar, op.maxPassos);
    if (op.compara) std::printf("  compara=%d: o SRM convencional e as variantes em <pre>_metodos.csv\n", op.compara);
    std::printf("  hipoteses: retencao %s", op.retencao == "vg" ? "van Genuchten" : "Fredlund-Xing");
    if (op.retencao == "vg") std::printf(" (alpha = %g 1/kPa, n = %g)", op.avg, op.nvg);
    std::printf(", k_rw %s, k_ra %s, chi %s, peso %s, chuva %s\n",
                op.krw == "mualem" ? "Mualem-van Genuchten (tabelado)" : "S_e^4",
                op.kra == "mualem" ? "Mualem-van Genuchten" : "Brooks-Corey",
                op.chiSw ? "= S_w" : (op.phib == 26. ? "= 1 (phi^b = phi')" : "= tan(phi^b)/tan(phi')"),
                op.mistura ? "da mistura" : "constante (20 kN/m3)", op.chuvaVertical ? "vertical" : "normal a face");
    if (op.mistura) std::printf("  gamma_s = %g kN/m3 (saturado: %g)\n", op.gamas, 0.55 * op.gamas + 0.45 * gammaW);
    if (op.phib != 26.) std::printf("  phi^b = %g graus: chi = %g\n", op.phib, std::tan(r.phib) / std::tan(26. * M_PI / 180.));
    if (op.krw == "mualem")
        std::printf("  Mualem tabelado: eps = %g, psi_c = %.4g kPa, k_c = %.4f, erro maximo %.3f%%\n", gTabVG.eps,
                    gTabVG.psiC, gTabVG.kC, 100. * gTabVG.erroMax);

    if (!op.externo.empty()) return FatorExterno(op, r); // the FS with the pressures of another program, without the transient

    // transient: in iii only the water, with u and p_a fixed; in the coupled models u (only the supports fixed) and, in
    // i, p_a (fixed only at the surface)
    UnsatModel<TUnsatHP> mT;
    mT.SetGeoMesh(MalhaTransiente(op.dx, op.eta0, op.r, op.etamax));
    Apoios(mT);
    mT.SetMaterial(MaterialTransiente(r, op));
    mT.CreateCompMesh({{2, 2}, {1, 1}, {1, 1}});
    TPZUnsatAnalysis aT(mT.CompMesh(), {{base, {true, true}}, {right, {true, false}}, {left, {true, false}}});
    TPZSpStructMatrix<STATE> strmat(mT.CompMesh());
    strmat.SetNumThreads(std::getenv("PZ_THREADS") ? std::atoi(std::getenv("PZ_THREADS")) : 8);
    aT.SetStructuralMatrix(strmat);
    TPZStepSolver<STATE> solver;
    solver.SetDirect(ELU);
    aT.SetSolver(solver);
    RainTransient chuva(aT, r, gammaW, {left, right}, {topleft, face, topright}, {}, op.Modelo());
    std::printf("  malha do transiente: %lld elementos, %lld equacoes\n", (long long)mT.GeoMesh()->NElements(),
                (long long)mT.CompMesh()->NEquations());
    if (!chuva.InitialState()) {
        std::printf("  o estado inicial falhou: %s\n", chuva.LastFailure().c_str());
        return 1;
    }
    const PointLocator loc(mT.GeoMesh());
    const TMemoria memInicial = *mT.Material()->GetMemory(); // the reference of the plastic strain (estado= and tensoes=)

    const std::string pre = Prefixo(op);
    std::ofstream ff(pre + "_fs.csv"), fn(pre + "_nivel.csv");
    ff << "t_h,FS,niveis,pw_min,pw_max,nos_face,infiltrado_m3m,nivel_crista,nivel_meio,nivel_pe,categoria,passos,"
          "s_transiente,s_fator,s_total,pa_min,pa_max,pa_livre\n";
    fn << "t_h,x,y_nivel\n";
    std::ofstream fr, fm; // the refinement of the factor and the comparison of the methods
    if (!op.soTransiente) fr.open(pre + "_refino.csv"), fr << gCabRefino;
    if (!op.soTransiente && op.compara) fm.open(pre + "_metodos.csv"), fm << gCabMetodos;
    // the control verticals: the nodes of each one, from bottom to top
    std::vector<std::pair<REAL, std::vector<std::pair<REAL, int64_t>>>> verticais;
    std::ofstream fl;
    if (!op.linhas.empty()) {
        for (REAL xc : op.linhas) {
            std::vector<std::pair<REAL, int64_t>> nos;
            for (int64_t i = 0; i < mT.GeoMesh()->NNodes(); i++) {
                const TPZGeoNode &nd = mT.GeoMesh()->NodeVec()[i];
                if (nd.Id() >= 0 && std::abs(nd.Coord(0) - xc) < 1.e-6) nos.push_back({nd.Coord(1), i});
            }
            std::sort(nos.begin(), nos.end());
            std::printf("  linha de controle x = %g m: %zu nos\n", xc, nos.size());
            verticais.push_back({xc, nos});
        }
        fl.open(pre + "_linhas.csv");
        fl << "t_h,x,y,pw,pa\n";
    }
    std::unique_ptr<TensoesLinhas> tens; // tensoes=1: the effective stress on the verticals
    std::ofstream ft;
    if (op.tensoes && !op.linhas.empty()) {
        tens = op.Plastico() ? std::make_unique<TensoesLinhas>(mT, memInicial, op, loc)
                             : std::make_unique<TensoesLinhas>(r, op, loc);
        ft.open(pre + "_tensoes.csv");
        ft << "t_h,x,y,sxx,syy,szz,sxy,pw,pa,dep,plast\n";
    }
    std::printf("  %5s %8s %8s %8s %8s %6s %7s %7s %7s %4s %8s %8s\n", "t(h)", "FS", "pw min", "pw max", "pa max", "face",
                "crista", "meio", "pe", "cat", "s fator", "s total");
    double sTrans = 0.;
    for (REAL t : op.tempos) {
        if (t > 0.) {
            const auto ta = Clock::now();
            if (op.verboseDesde >= 0. && t > op.verboseDesde) aT.SetVerbose(1); // newton_verbose=: the iterations
            const bool ok = chuva.AdvanceTo(t);
            sTrans += std::chrono::duration<double>(Clock::now() - ta).count();
            if (!ok) {
                std::printf("  o transiente parou em %.3f h: %s\n", chuva.Time(), chuva.LastFailure().c_str());
                return 1;
            }
        }
        const std::vector<REAL> pw = chuva.NodalWaterPressure();
        const std::vector<REAL> pa = op.ArAtivo() ? chuva.NodalAirPressure() : std::vector<REAL>();
        const REAL nC = Nivel(loc, pw, xCrista), nM = Nivel(loc, pw, 0.5 * (xCrista + xPe)), nP = Nivel(loc, pw, xPe);
        for (int x = 0; x <= int(xFim); x++) fn << t << "," << x << "," << Nivel(loc, pw, x) << "\n";
        for (const auto &[xc, nos] : verticais) // linhas=: p_w and p_a on the control verticals
            for (const auto &[y, i] : nos) fl << t << "," << xc << "," << y << "," << pw[i] << "," << (pa.empty() ? 0. : pa[i]) << "\n";
        if (fl.is_open()) fl.flush();
        if (tens) tens->Avalia(t, pw, pa, ft), ft.flush();
        const bool grava = op.camposTodos ||
                           std::any_of(op.campos.begin(), op.campos.end(), [t](REAL c) { return std::abs(c - t) < 1.e-9; });
        char tt[32];
        std::snprintf(tt, sizeof tt, "%g", t);
        if (op.estado) GravaEstado(mT, aT, memInicial, pw, pa, pre + "_estado_" + tt + "h.csv");
        if (grava) { // the p_w field: each triangle of the transient mesh with p_w at the vertices
            std::ofstream fc(pre + "_campo_" + tt + "h.csv");
            fc << "x1,y1,p1,x2,y2,p2,x3,y3,p3" << (pa.empty() ? "" : ",a1,a2,a3") << "\n";
            for (TPZGeoEl *gel : mT.GeoMesh()->ElementVec()) {
                if (!gel || gel->Dimension() != 2 || gel->NCornerNodes() != 3) continue;
                for (int i = 0; i < 3; i++)
                    fc << (i ? "," : "") << gel->NodePtr(i)->Coord(0) << "," << gel->NodePtr(i)->Coord(1) << ","
                       << pw[gel->NodeIndex(i)];
                for (int i = 0; i < 3 && !pa.empty(); i++) fc << "," << pa[gel->NodeIndex(i)];
                fc << "\n";
            }
        }
        const auto tf = Clock::now();
        std::vector<REAL> niveis;
        std::ofstream fcam;
        if (op.caminho && !op.soTransiente) fcam.open(pre + "_caminho_" + tt + "h.csv"), fcam << gCabCaminho;
        SaidaFator sai;
        sai.t = t, sai.refino = &fr, sai.metodos = op.compara ? &fm : nullptr, sai.caminho = op.caminho ? &fcam : nullptr;
        const REAL fs = op.soTransiente ? -1.
                                        : Fator(r, loc, pw, pa, op.fs0, op.nref, niveis,
                                                grava ? pre + "_fator_" + tt + "h.csv" : "", &sai);
        const double sF = std::chrono::duration<double>(Clock::now() - tf).count();
        const double sT = std::chrono::duration<double>(Clock::now() - t0).count();
        std::string nv;
        for (REAL x : niveis) nv += (nv.empty() ? "" : ";") + std::to_string(x);
        const auto pr = chuva.PressureRange(), pra = chuva.AirPressureRange();
        const REAL paLivre = PaLivre(Hidraulica(r), mT.GeoMesh(), pw, pa);
        const std::string cat = Categoria(nC, nM, nP);
        ff << t << "," << fs << "," << nv << "," << pr.first << "," << pr.second << "," << chuva.FaceNodes() << ","
           << chuva.Infiltrated() << "," << nC << "," << nM << "," << nP << "," << cat << "," << chuva.Steps() << ","
           << sTrans << "," << sF << "," << sT << "," << pra.first << "," << pra.second << "," << paLivre << "\n";
        ff.flush(), fn.flush();
        std::printf("  %5g %8.4f %8.2f %8.2f %8.2f %6zu %7.2f %7.2f %7.2f %4s %8.1f %8.1f\n", t, fs, pr.first, pr.second,
                    pra.second, chuva.FaceNodes(), nC, nM, nP, cat.c_str(), sF, sT);
        std::fflush(stdout);
    }
    std::printf("  CSV: %s_fs.csv, %s_nivel.csv; transiente %.1f s, total %.1f s\n", pre.c_str(), pre.c_str(), sTrans,
                std::chrono::duration<double>(Clock::now() - t0).count());
    return 0;
}

/**
 * @brief The TriGMesh of rahardjo.cpp (without writing geo.vtk): slope with 6 corners in counterclockwise order;
 * structured mesh with a step close to the slope height H: each horizontal and vertical stretch in
 * round(length / H) equal parts, each rectangle in two triangles and the wedge of the face in a single triangle
 * @param points Corners of the slope
 * @param ref Number of uniform refinements
 * @return The geometric mesh
 */
TPZGeoMesh *TriGMesh(const std::vector<std::vector<REAL>> &points, int ref) {
    if (points.size() != 6) DebugStop();
    const REAL x0 = points[0][0], y0 = points[0][1], L = points[1][0], yPe_ = points[2][1];
    const REAL xPe_ = points[3][0], xCr = points[4][0], yCr = points[4][1];
    if (points[1][1] != y0 || points[2][0] != L || points[3][1] != yPe_ || points[5][0] != x0 || points[5][1] != yCr ||
        !(x0 < xCr && xCr < xPe_ && xPe_ < L && y0 < yPe_ && yPe_ < yCr))
        DebugStop();
    const REAL H = yCr - yPe_;
    auto divide = [H](REAL a, REAL b) {
        const int n = std::max(1, int(std::lround((b - a) / H)));
        std::vector<REAL> v(n + 1);
        for (int k = 0; k <= n; k++) v[k] = a + (b - a) * k / n;
        return v;
    };
    std::vector<REAL> xs = divide(x0, xCr);
    const int iCr = int(xs.size()) - 1, iPe = iCr + 1;
    for (REAL x : divide(xPe_, L)) xs.push_back(x);
    const std::vector<REAL> ys = divide(y0, yPe_);
    const int nx = int(xs.size()) - 1, ny = int(ys.size()) - 1;
    auto no = [nx](int i, int j) { return int64_t(j) * (nx + 1) + i; };
    auto topo = [nx, ny](int i) { return int64_t(ny + 1) * (nx + 1) + i; };
    auto *gmesh = new TPZGeoMesh();
    gmesh->SetDimension(2);
    gmesh->NodeVec().Resize(topo(iCr) + 1);
    auto poeNo = [gmesh](int64_t id, REAL x, REAL y) {
        TPZManVector<REAL, 3> c = {x, y, 0.};
        gmesh->NodeVec()[id] = TPZGeoNode(id, c, *gmesh);
    };
    for (int j = 0; j <= ny; j++)
        for (int i = 0; i <= nx; i++) poeNo(no(i, j), xs[i], ys[j]);
    for (int i = 0; i <= iCr; i++) poeNo(topo(i), xs[i], yCr);
    auto triangulo = [gmesh](int64_t a, int64_t b, int64_t c) {
        TPZManVector<int64_t, 3> nodes = {a, b, c};
        new TPZGeoElRefPattern<pzgeom::TPZGeoTriangle>(nodes, matSolo, *gmesh);
    };
    for (int j = 0; j < ny; j++)
        for (int i = 0; i < nx; i++) {
            triangulo(no(i, j), no(i + 1, j), no(i, j + 1));
            triangulo(no(i + 1, j), no(i + 1, j + 1), no(i, j + 1));
        }
    for (int i = 0; i < iCr; i++) {
        triangulo(no(i, ny), no(i + 1, ny), topo(i));
        triangulo(no(i + 1, ny), topo(i + 1), topo(i));
    }
    triangulo(no(iCr, ny), no(iPe, ny), topo(iCr));
    auto linha = [gmesh](int64_t a, int64_t b, int id) {
        TPZManVector<int64_t, 2> nodes = {a, b};
        new TPZGeoElRefPattern<pzgeom::TPZGeoLinear>(nodes, id, *gmesh);
    };
    for (int i = 0; i < nx; i++) linha(no(i, 0), no(i + 1, 0), base);
    for (int j = 0; j < ny; j++) linha(no(nx, j), no(nx, j + 1), right);
    for (int i = nx; i > iPe; i--) linha(no(i, ny), no(i - 1, ny), topright);
    for (int i = iCr; i > 0; i--) linha(topo(i), topo(i - 1), topleft);
    linha(topo(0), no(0, ny), left);
    for (int j = ny; j > 0; j--) linha(no(0, j), no(0, j - 1), left);
    linha(no(iPe, ny), topo(iCr), face);
    gmesh->BuildConnectivity();
    for (int d = 0; d < ref; d++) {
        const int64_t nel = gmesh->NElements();
        TPZManVector<TPZGeoEl *> sub;
        for (int64_t iel = 0; iel < nel; iel++)
            if (!gmesh->Element(iel)->HasSubElement()) gmesh->Element(iel)->Divide(sub);
    }
    return gmesh;
}
