/**
 * @file RainTransient.h
 * @brief Rain transient with the unsaturated material, under the hypotheses of the SEEP/W of Rahardjo et al. (2007).
 *
 * Rigid skeleton (u = 0), passive air (p_a = 0) and only the water percolation, by implicit Euler, with the
 * TPZUnsatAnalysis of NeoPZ.
 * Boundaries: hydrostatic p_w on the lateral sides below the initial water level (or below a given total head); base
 * and lateral sides above the level without flux; on the surface, the rain flux or, where the water would pond
 * (p_w > 0), the seepage face (p_w = 0). The rain enters per metre of inclined surface (normal to the face: the
 * "unit flux" of GeoStudio; the default) or per metre of horizontal projection (vertical rain: rainVertical).
 * This is the RainTransient of Common (validated against Rahardjo), with the ids of the lateral sides and of the
 * surface as parameters.
 * The coupled models (ERainModel, variants i and ii of docs/nao_saturado/secoes_rahardjo.tex) also solve the
 * equilibrium: u is free with the supports of the analysis, starting from the geostatic state (InitialState).
 */
#pragma once

#include "TPZUnsatAnalysis.h"

#include <cmath>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

/**
 * @brief Soil, rain and initial state (kPa, m, s; times in hours).
 *
 * Default: Rahardjo et al. (2007), Series A, soil f50,-5 under I_r = 36 mm/h during 24 h, with the initial water level
 * 5 m below the toe, rising 7 degrees into the slope.
 */
struct RainData {
    // soil: Fredlund-Xing retention with C(psi) = 1 (a in kPa) and k_w = k_s Theta^power (Leong and Rahardjo 1997)
    /** @brief Saturated hydraulic conductivity (m/s) */
    REAL ks = 1.e-5;
    /** @brief Porosity */
    REAL n = 0.45;
    REAL aFX = 50., nFX = 1., mFX = 1., power = 4.;
    /** @brief phi^b (suction strength): chi = tan(phi^b) / tan(phi') */
    REAL phib = 26. * M_PI / 180.;
    /** @brief Bulk modulus of the water (kPa) */
    REAL Kw = 2.2e6;
    // rain
    /** @brief I_r (mm/h) */
    REAL intensity = 36.;
    /** @brief Hours of rain */
    REAL duration = 24.;
    /** @brief Time step (h) */
    REAL dt = 0.1;
    /** @brief If > 0: a step that does not converge is redone in two halves, down to dtMin (h); 0: stops (the old
     * behaviour) */
    REAL dtMin = 0.;
    /** @brief Halves of the Newton step in the line search (the one of TPZUnsatAnalysis::Solve) */
    int lineSearch = 4;
    /** @brief false: q = I per inclined metre (normal to the face); true: per metre of horizontal projection */
    bool rainVertical = false;
    // initial state: hydrostatic below the water level (line rising to the left), suction up to suctionMax
    /** @brief Toe of the slope (the one of TriGMesh) */
    REAL xToe = 40., yToe = 30.;
    /** @brief Depth of the water level below the toe (m) */
    REAL Hw = 5.;
    /** @brief Inclination of the water level */
    REAL betaW = 7. * M_PI / 180.;
    /** @brief kPa */
    REAL suctionMax = 75.;
    /**
     * @brief Height of the initial water level
     * @param x Abscissa
     * @return Ordinate of the water level at x
     */
    REAL WaterLevel(REAL x) const { return yToe - Hw + (xToe - x) * std::tan(betaW); }
    /** @brief Rain intensity in m/s */
    REAL Intensity() const { return intensity / 3.6e6; }
};

/**
 * @brief The model of the transient: the three variants of the comparison with Rahardjo
 * (docs/nao_saturado/secoes_rahardjo.tex).
 *
 * - EUncoupled: (iii) rigid skeleton (all u = 0) and passive air (p_a = 0 in the whole domain): only the percolation,
 *   as in the SEEP/W of the paper (the default, the usual one)
 * - ECoupledPassiveAir: (ii) the equilibrium is solved together (u free, only the supports of the analysis fixed)
 *   and the air stays passive
 * - ECoupledActiveAir: (i) u and p_a free, with p_a = 0 only at the surface nodes (the air enters and leaves through
 *   it)
 *
 * In the coupled models the material must have the coupling of the mass equations turned on
 * (SetHydroMechanicalCoupling(true)): RainTransient only chooses the fixed equations and the initial state. The law of
 * the skeleton is the one of the material (the rain driver uses an elastic skeleton: the transient gives only the
 * pressures and the deformation; a plastic skeleton does not go past the collapse).
 */
enum class ERainModel { EUncoupled, ECoupledPassiveAir, ECoupledActiveAir };

/** @brief Rain transient on the unsaturated analysis TPZUnsatAnalysis (see the file description) */
class RainTransient {
public:
    /**
     * @brief Constructor
     * @param an Analysis of the mesh of the transient, with u and p_a null
     * @param r Soil, rain and initial state
     * @param gammaw Unit weight of the water
     * @param laterais Ids of the lateral sides (hydrostatic p_w below the initial level)
     * @param superficie Ids of the surface (they receive the rain)
     * @param cargas The lateral sides with a given total head h (m, level elevation: p_w = gamma_w (h - y) below h) in
     * place of the initial level
     * @param modelo Rigid and passive air (the default) or one of the coupled models
     */
    RainTransient(TPZUnsatAnalysis &an, const RainData &r, REAL gammaw, const std::set<int> &laterais,
                  const std::set<int> &superficie, const std::map<int, REAL> &cargas = {},
                  ERainModel modelo = ERainModel::EUncoupled);

    /**
     * @brief State at t = 0: p_w = gamma_w (level - y), with the suction limited to suctionMax (and p_a = 0).
     *
     * In the coupled models, afterwards, the geostatic state: the whole weight with these pressures frozen (a Solve
     * with the supports of u), accepted, and u = 0 with the effective stress kept (ResetDisplacements); the
     * deformation of the transient starts from it.
     * @return false if the geostatic state did not converge (LastFailure says why; the state stays the one before it,
     * u = 0 without stresses)
     */
    bool InitialState();
    /** @brief The model of the transient */
    ERainModel Model() const { return fModel; }
    /**
     * @brief Steps of dt up to the instant t
     * @param t Instant (h)
     * @return false if a step did not converge (the state stays at the last accepted step)
     */
    bool AdvanceTo(REAL t);
    /**
     * @brief Steady percolation with the infiltration q, from the current state.
     *
     * Implicit Euler steps with dt doubling from dt0 (h) up to 1e8 h, and halved when a step does not converge; it
     * stops when the largest change of p_w in a step with dt >= 1e4 h is below tol (kPa). In those steps the storage is
     * negligible: the step is the steady solution. The clock goes back to 0 (the rain starts afterwards).
     * @param q Infiltration (m/s, in the rain convention: per inclined metre or of the horizontal projection)
     * @param dt0 Initial time step (h)
     * @param tol Tolerance on the change of p_w (kPa)
     * @param mudanca The last largest change
     * @return false if it did not reach the steady state (the state stays at the last accepted step)
     */
    bool SteadyState(REAL q, REAL dt0 = 0.1, REAL tol = 1.e-6, REAL *mudanca = nullptr);
    /** @brief Number of steps of the last SteadyState */
    int64_t SteadySteps() const { return fSteadySteps; }

    /** @brief Current time (h) */
    REAL Time() const { return fTime / 3600.; }
    /** @brief Number of accepted steps */
    int64_t Steps() const { return fSteps; }
    /** @brief Sum of the Newton iterations of all the steps */
    int64_t NewtonIterations() const { return fNewton; }
    /** @brief Number of surface nodes on the seepage face now */
    size_t FaceNodes() const { return fFace.size(); }
    /** @brief Why the last step did not converge (Newton or face) */
    const std::string &LastFailure() const { return fFalha; }
    /** @brief Smallest and largest p_w (kPa) */
    std::pair<REAL, REAL> PressureRange() const;
    /** @brief Smallest and largest p_a (kPa; 0 and 0 with the passive air) */
    std::pair<REAL, REAL> AirPressureRange() const;
    /** @brief Largest |u| at the vertices since InitialState (m; 0 in the rigid model) */
    REAL MaxDisplacement() const;
    /**
     * @brief p_w of each node of the geometric mesh (by the node index; 0 at the nodes that have no p_w): what goes to
     * the other mesh
     * @return Vector with p_w by node index
     */
    std::vector<REAL> NodalWaterPressure() const;
    /**
     * @brief The same for p_a (the active air; with the passive air, zeros)
     * @return Vector with p_a by node index
     */
    std::vector<REAL> NodalAirPressure() const;

    /**
     * @brief Newton diagnostic (option newton_trace= of the drivers).
     *
     * When Advance gives up a step (at dt_min, or without subdivision), it redoes the Solve of the last step that
     * failed, from the accepted state, with maxit - 2, maxit - 1 and maxit iterations, and appends to the file arq the
     * 10 nodes with the largest |p_w(maxit) - p_w(maxit - 1)|: node, x, y, the three p_w and whether the node is on
     * the surface and on the face (a cycle of 2 iterations appears as p_w(maxit) = p_w(maxit - 2)). Once per
     * transient. tolU, tolP, maxit and maxitFrozen are the ones set in TPZUnsatAnalysis (the newton= of the driver, or
     * the defaults 1e-7, 1e-6, 40 and 25), which are restored at the end.
     * @param arq Output file
     * @param tolU Tolerance on u
     * @param tolP Tolerance on the pressures
     * @param maxit Maximum number of Newton iterations
     * @param maxitFrozen Maximum number of Newton iterations with the frozen state
     * @param rotulo Label that identifies the transient in the file
     */
    void SetNewtonTrace(const std::string &arq, REAL tolU, REAL tolP, int maxit, int maxitFrozen,
                        const std::string &rotulo = "");
    /**
     * @brief A node of the seepage face only goes back to the rain flux if R / (dt L) > q (1 + rel) + 1e-10 (default 0:
     * the former behaviour)
     * @param rel Relative tolerance
     */
    void SetFaceTolerance(REAL rel) { fFaceTol = rel; }

    /**
     * @brief The state of the transient at an instant (to go back to it): the accepted solution, the memory of the
     * points, the face, the clock, the counters and the accumulated infiltration
     */
    struct Snapshot {
        TPZFMatrix<STATE> x;
        std::vector<TPZAdmChunkVector<TPZUnsaturatedMem>> mem;
        std::set<int64_t> face;
        REAL time = 0.;
        int64_t steps = 0, newton = 0;
        REAL infiltrated = 0.;
    };
    /**
     * @brief Saves the state of the transient
     * @return The snapshot
     */
    Snapshot Save() const;
    /**
     * @brief Goes back to a saved state
     * @param s Snapshot returned by Save
     */
    void Load(const Snapshot &s);
    /**
     * @brief Water that entered through the surface since InitialState (or the end of SteadyState), in m3 per metre of
     * thickness: q L dt at the nodes with rain and R at the nodes of the seepage face (R < 0: the water leaves), summed
     * over the accepted steps
     */
    REAL Infiltrated() const { return fInfiltrado; }
    /**
     * @brief The rain intensity from now on (mm/h), for a rain that changes in time: the driver changes the intensity
     * and advances to the end of the interval with AdvanceTo (Kang2020 applies the hourly rain of Fig. 2 of the paper
     * this way). The drivers that call nothing from here stay as they were
     * @param mmh Intensity (mm/h)
     */
    void SetIntensity(REAL mmh) { fRain.intensity = mmh; }

private:
    /**
     * @brief A step with the mean rain q (m/s): solves with a trial face and corrects it until it repeats
     * @param dt Time step (s)
     * @param q Mean rain (m/s)
     * @return true if the step converged
     */
    bool Step(REAL dt, REAL q);
    /**
     * @brief A step of dt from fTime with the mean rain of the interval (and, with dtMin > 0, the halves if it does not
     * converge)
     * @param dt Time step (s)
     * @return true if the step converged
     */
    bool Advance(REAL dt);
    /** @brief newton_trace: the three Solve of the last step that failed and the block of the file */
    void NewtonTrace();

    /** @brief Analysis of the transient */
    TPZUnsatAnalysis &fAn;
    /** @brief Soil, rain and initial state */
    RainData fRain;
    /** @brief Unit weight of the water */
    REAL fGammaW;
    /** @brief Model of the transient */
    ERainModel fModel = ERainModel::EUncoupled;
    /**
     * @brief Equations always imposed: u (all u = 0 in the rigid model; the supports in the coupled ones), p_a = 0
     * (all of them with the passive air; those of the surface with the active one) and p_w of the lateral sides
     */
    std::map<int64_t, REAL> fFixed;
    /** @brief Surface node -> length of influence (m), which receives the rain */
    std::map<int64_t, REAL> fSurface;
    /** @brief Nodes of the seepage face in the last accepted step */
    std::set<int64_t> fFace;
    /** @brief Time (s) */
    REAL fTime = 0.;
    int64_t fSteps = 0, fNewton = 0, fSteadySteps = 0;
    std::string fFalha;
    /** @brief Relative slack of the return of the face to the flux */
    REAL fFaceTol = 0.;
    /** @brief m3 per metre of thickness */
    REAL fInfiltrado = 0.;
    // newton_trace: file, label, tolerances of TPZUnsatAnalysis and the inputs of the last Solve that failed
    std::string fTraceArq, fTraceRotulo;
    REAL fTraceTolU = 1.e-7, fTraceTolP = 1.e-6, fTraceDt = 0., fTraceQ = 0.;
    int fTraceMaxIt = 40, fTraceMaxItFrozen = 25;
    /** @brief Already written; the last failure was the Newton's (and not the face's) */
    bool fTraceFeito = false, fFalhaNewton = false;
    std::map<int64_t, REAL> fTraceFixed, fTraceChuva;
    std::set<int64_t> fTraceFace;
};
