/**
 * @file UnsatAnalysis.h
 * @brief Analysis of an UnsatModel: equations (space of each one, the Dirichlet ones and the free ones), seepage,
 * safety-factor path (GIM or SRM, by arc-length) and post-processing.
 *
 * Generic in the material TMat, like UnsatModel: what changes from one material to another (how the factor lambda and
 * the reduction F enter) comes from the problem, through SetLoadFactorFunction and SetStrengthReductionFunction.
 * The accepted materials are at the end of UnsatAnalysis.cpp (one line per material).
 */
#pragma once

#include "UnsatModel.h"

#include "TPZLinearAnalysis.h"

#include <functional>
#include <map>
#include <string>
#include <vector>

/**
 * @brief Analysis of an UnsatModel: equations, seepage, safety-factor path (GIM or SRM, by arc-length) and
 * post-processing.
 * @tparam TMat Domain material of the model
 */
template <class TMat>
class UnsatAnalysis : public TPZLinearAnalysis {
public:
    /**
     * @brief Constructor: non-symmetric sparse matrix (PARDISO) with LU and the equations identified
     * (IdentifyEquations).
     * @param model Model whose computational mesh is analysed
     */
    explicit UnsatAnalysis(UnsatModel<TMat> &model);

    /** @name What changes with the material (the problem chooses)
     * @{ */
    /**
     * @brief GIM: how the factor lambda enters the material. E.g. u-p:
     *   [mat, d](REAL l) { mat->SetBodyForce(TPZManVector<REAL, 3>({0., -l * d.gamma, 0.})); }
     * @param f Function that sets lambda in the material
     * @param scaleFrozen The analysis also multiplies the frozen pressures by lambda (u-p: yes; the unsaturated
     * material scales the pressures itself, with SetGravityFactor)
     */
    void SetLoadFactorFunction(const std::function<void(REAL)> &f, bool scaleFrozen)
    {
        fSetLoadFactor = f;
        fScaleFrozen = scaleFrozen;
    }
    /**
     * @brief Strength reduction F in the material (c / F and tan(phi) / F). Mandatory in the SRM (it is the parameter
     * of the path). In the GIM it is optional: the arc-length uses it only in the tangent predictor of the first step,
     * with F = 1 + 1e-6: in the converged state the plastic points are on the yield surface, and the slightly smaller
     * surface makes them use the plastic tangent instead of the elastic one (like the Common, which gives 0.885747 on
     * the coarse mesh of H = 10 m; without the hook, 0.885930). E.g. Mohr-Coulomb:
     *   [mat](REAL F) { mat->PlasticModel().SetStrengthReductionFactor(F); }
     * Cam Clay has no strength reduction: leave it unset (and no SRM).
     * @param f Function that sets F in the material
     */
    void SetStrengthReductionFunction(const std::function<void(REAL)> &f) { fSetReduction = f; }
    /**
     * @brief Turns on or off the output lines of each Newton iteration and of each arc-length step (Monte Carlo).
     * @param v false: no such lines
     */
    void SetVerbose(bool v) { fVerbose = v; }
    /** @} */

    /** @name Solve
     * @{ */
    /**
     * @brief Steady-state seepage with the skeleton at rest (u = 0): solves the free pressures and stores the field
     * in fX0.
     */
    void SolveSeepage();
    /**
     * @brief Frozen pressures given by a function, in place of SolveSeepage: fX0 = p(space, x) at each node of the
     * pressure meshes (space 1 = p_w, 2 = p_a), zero displacement. E.g.: the pressures of an instant of the transient,
     * computed on another mesh (the transfer from the transient mesh to the factor mesh). Only the vertex connects:
     * P1 pressure.
     * @param p Pressure as a function of the space and of the position x
     */
    void SetFrozenPressures(const std::function<REAL(int espaco, const TPZVec<REAL> &x)> &p);
    /**
     * @brief Gamma factor of the GIM: path of lambda from the stress-free state, with the frozen pressures (fX0) and
     * the cylindrical arc-length (Box 4.4 of de Souza Neto et al. 2008).
     * @return The lambda of the collapse
     */
    REAL GIMArcLength();
    /**
     * @brief FS factor of the SRM (the limit-equilibrium factor: Bishop, Rahardjo et al. 2007): whole weight
     * (lambda = 1) with the frozen pressures and c' / F, tan(phi') / F until the collapse. The suction term,
     * chi s tan(phi'), falls together: it is the tan(phi^b) / F of Bishop. It needs SetStrengthReductionFunction (and
     * SetLoadFactorFunction, for the weight).
     *  1. weight: lambda from 0 to 1 with F = F0 (SetSRMStart, default 0.8), from the starting state (ApplyWeight); if
     *     the slope does not stand (FS < F0), again from the starting state with F0 / 2 and, if needed, F0 / 4. With
     *     F0 < 1, an FS slightly below 1 is found by the F path, continuous: with F0 = 1 (the old one), the weight
     *     sometimes converged with F = 1 on a slope with FS just below 1, and the FS came out >= 1 (a hole in the
     *     histogram just below 1)
     *  2. F path by arc-length, the same as the GIM, with the tangent load -dR/dF by finite difference
     *     (ReductionLoad). With no or few plastic points this load is zero or small (the path becomes vertical: the
     *     predictor would ask for a jump of F larger than 25%): Newton with F 10% larger, and half of that when the
     *     Newton does not converge
     * Like the SRM of the Common (which gave 2.116 and 1.060 on the f50,-5 of Rahardjo at 0 and 24 h).
     * @return The largest F of the path
     */
    REAL SRMArcLength();
    /**
     * @brief F of the SRM weight (the start of the F path): default 0.8; 1 reproduces the old SRM.
     * @param F0 F of the weight
     */
    void SetSRMStart(REAL F0) { fSRMStart = F0; }
    /**
     * @brief End of the path (GIM and SRM) by plateau: an accepted step that raises v by less than tol, measured with
     * the requested arc (dv lPedido / l < tol). Default 0.001. The criterion looks at the slope dv/dl, and not at
     * whether v still rises: on a path with a knee (e.g. a long strip with fixed ends, where the interior slides and
     * the ends still hold) the slope after the knee can be below 0.001 per step with v still rising, and the path
     * stops before the collapse. With smaller tol (1e-4, 1e-5) it goes on; PathHistory shows whether the end was a
     * plateau (dv falling to zero).
     * @param tol Tolerance of the plateau
     */
    void SetPlateauTolerance(REAL tol) { fTolPatamar = tol; }
    /**
     * @brief Maximum number of steps of the path (default 100).
     * @param n Maximum number of steps
     */
    void SetMaxPathSteps(int n) { fMaxPassos = n; }
    /**
     * @brief An accepted step of the last path: v (lambda or F) after the step, the increase dv, the arc l used and
     * the requested one (l < lPedido: the arc was cut by failed steps; 0 and 0 in the vertical step of the SRM) and
     * the assemblies.
     */
    struct PathStep {
        int passo;
        REAL v, dv, l, lPedido;
        int it;
        REAL umax = 0.; ///< largest displacement of the vertices after the step, from the weight state
                        ///< (MaxDisplacement)
    };
    /** @brief Accepted steps of the last path. */
    const std::vector<PathStep> &PathHistory() const { return fCaminho; }
    /**
     * @brief Reason for the end of the last path: "patamar", "F limite" or "lambda limite", "vertical", "arco minimo",
     * "<n> passos" (the maximum) or "sem caminho" (the GIM or the SRM weight did not find the first point).
     */
    const std::string &PathEnd() const { return fFim; }
    /**
     * @brief Accepted state at the end of the last path (the one that stays loaded on the mesh).
     */
    const TPZFMatrix<STATE> &PathState() const { return fX; }
    /**
     * @brief In the SRM, the state at the end of the weight, before reducing the strength (the geostatic state: the
     * mechanism and the displacement are measured from it).
     */
    const TPZFMatrix<STATE> &WeightState() const { return fXPeso; }
    /**
     * @brief Increment of the last accepted step of the path, only in the free equations (empty if the last step was
     * vertical): near the collapse it is the shape of the mechanism (the "velocity" of the sliding mass).
     */
    const TPZFMatrix<STATE> &PathIncrement() const { return fDu; }
    /**
     * @brief Equilibrium with fixed lambda: Newton on the free displacements from x (initial guess and solution),
     * with the frozen pressures and the Dirichlet of u. Converges with |R| < 1e-7 |fbar| in the free ones. The memory
     * of the points does not change (only with AcceptSolution); the converged solution stays loaded on the mesh.
     * @param x Initial guess on input, solution on output
     * @param lambda Load factor
     * @param iter Output: corrections made
     * @return true if it converged
     */
    bool Newton(TPZFMatrix<STATE> &x, REAL lambda, int &iter);
    /** @brief Memory of the integration points <- state of the solution loaded on the mesh (after a converged
     * Newton). */
    void AcceptSolution();
    /** @} */

    /** @name Conventional SRM (to compare with SRMArcLength on the same mesh, with the same weight and the same Newton)
     * @{ */
    /**
     * @brief Prescribed factors and bisection: after the weight with F = F0 (the same as SRMArcLength), F grows by dF
     * at a time; each F is a Newton from the last state that converged, with at most maxIt corrections; the first F
     * that does not converge closes an interval, halved until it is smaller than tol. The FS is the largest F that
     * converged: the "failure" is the lack of convergence of the Newton, and for this reason the result depends on
     * maxIt.
     */
    struct ListControls {
        REAL dF = 0.2;     ///< increment of the prescribed factors, from the F of the weight (0.8; 1; 1.2; ...)
        REAL tol = 0.01;   ///< the bisection stops when the interval [F that converged, F that failed] is < tol
        int maxIt = 25;    ///< ceiling of Newton corrections for each F
        bool retry = true; ///< with the interval closed, tries again the F that failed from the closest state; if it
                           ///< converges, the failure was due to the distant initial guess and the list goes on (the
                           ///< CollapseSearch of UnsatCommon/UnsatFS.h)
        REAL diverge = 0.; ///< > 0: the Newton gives up when |R|/|fbar| goes past this (0: only the
                           ///< ceiling of corrections)
        int subida = 0;    ///< > 0: the Newton gives up when the residual rises from one assembly to the next, from
                           ///< assembly `subida` on. diverge = 1 and subida = 5 are the give-up rules of the arc step
        REAL Fmax = 10.;   ///< end without failure (the "F limite" of the path)
    };
    /**
     * @brief An attempt of SRMListBisection: the prescribed F, whether the Newton converged, the assemblies of the
     * tangent and the largest displacement of the vertices from the weight state (of the converged state; 0 if it did
     * not converge).
     */
    struct Trial {
        REAL F;
        bool ok;
        int it;
        REAL umax;
    };
    /**
     * @brief Conventional SRM by prescribed factors and bisection.
     * @param c Controls of the search
     * @return The largest F that converged (0: no equilibrium even at the weight). PathEnd(): "intervalo" (the
     * bisection closed), "F limite" or "sem caminho". The state of the largest F stays loaded on the mesh and in the
     * memory (PlasticIndicator).
     */
    REAL SRMListBisection(const ListControls &c);
    /** @brief Attempts of the last SRMListBisection. */
    const std::vector<Trial> &Trials() const { return fTentativas; }
    /**
     * @brief Largest |u(x) - u(ref)| among the vertices of the mesh (ref empty: from zero). Only the vertex connects
     * of the u mesh: the coefficients of the P2 edge functions are hierarchical, they are not displacements.
     * @param x Solution
     * @param ref Reference solution (empty: zero)
     * @return The largest displacement difference
     */
    REAL MaxDisplacement(const TPZFMatrix<STATE> &x, const TPZFMatrix<STATE> &ref) const;
    /**
     * @brief Work done since the last ResetWork (the cost measure that does not depend on the machine load): tangent
     * assemblies, residual-only assemblies (the SRM load, the weight load and the memory writing), factorizations,
     * solves with the factorized matrix, Newton with prescribed parameter that did not converge and arc increments
     * that failed.
     */
    struct Work {
        long long tangentes = 0, residuos = 0, fatoracoes = 0, solucoes = 0;
        int newtonFalhos = 0, arcoFalhos = 0;
    };
    /** @brief Work counters since the last ResetWork. */
    const Work &WorkCount() const { return fWork; }
    /** @brief Zeroes the work counters. */
    void ResetWork() { fWork = Work(); }
    /**
     * @brief The counters at the end of the weight of the last SRM (SRMWeight; with ResetWork before the SRM, the work
     * of the weight alone): the part equal in both methods; the difference to WorkCount is the F path.
     */
    const Work &WeightWork() const { return fWorkPeso; }
    /** @} */

    /** @name Postprocess
     * @{ */
    /**
     * @brief Largest sqrt(J2(eps_p)) of the integration points of each element, by geometric index (the refinement
     * indicator); 0 in the elements that are not of the domain. Reads the memory: the state of the last
     * AcceptSolution.
     * @return Indicator of each element
     */
    std::vector<REAL> PlasticIndicator();
    /**
     * @brief A VTK, <nome>.vtk, with the triangles of the domain and:
     *   at the nodes    the fields of the loaded solution, by the names of the material (u-p {"PorePressure"} and
     *                   {"Displacement"}; unsaturated {"WaterPressure"} and {"Displacement"})
     *   at the cells    sqrtJ2_eps_p (the PlasticIndicator) and ordem_u (the order of u of each element)
     * After the GIM, in u-p the pressures of the solution are multiplied by the final lambda (the GIM also scales the
     * water weight); in the unsaturated case they are not (the material scales internally). To see the seepage, call
     * right after SolveSeepage.
     * @param nome File name, without the extension
     * @param scalars Names of the scalar variables
     * @param vectors Names of the vector variables
     */
    void PostProcess(const std::string &nome, const TPZVec<std::string> &scalars, const TPZVec<std::string> &vectors);
    using TPZLinearAnalysis::PostProcess; // the one above would hide the PostProcess(int ...) of neopz
    /** @} */

    /** @name Equations
     * @{ */
    /** @brief Space of equation eq: 0 = u, 1 = p_w, 2 = p_a. */
    int Field(int64_t eq) const { return fField[eq]; }
    /** @brief Dirichlet values: equation -> imposed value. */
    const std::map<int64_t, REAL> &DirichletValues() const { return fDirichlet; }
    /** @brief Free u equations (without support): those of the factor path. */
    const std::vector<int64_t> &FreeEquations() const { return fFree; }
    /** @brief Result of SolveSeepage. */
    const TPZFMatrix<STATE> &SeepageSolution() const { return fX0; }

    /**
     * @brief Loads the solution on the multiphysics mesh and on the atomic ones: the material reads u, p_w and p_a
     * from the atomic ones, and without this it would see the old solution (TPZPoroElastoPlasticUPAnalysis and
     * TPZUnsatAnalysis do the same).
     * @param sol Solution
     */
    void LoadSolution(const TPZFMatrix<STATE> &sol) override;
    using TPZLinearAnalysis::LoadSolution; // the one above would hide the other LoadSolution of neopz
    /** @} */

private:
    /**
     * @brief Space of each equation (by the connect index: those of atomic mesh 0 come first, then those of 1, ...),
     * the Dirichlet ones with the value (fModel.DirichletBCs()) and the free ones.
     */
    void IdentifyEquations();
    /**
     * @brief Filter of the matrix: only the equations of the list enter the system.
     * @param free Equations that enter the system
     */
    void SetFreeEquations(const std::vector<int64_t> &free);
    /**
     * @brief Assemble() that reuses the structure of the sparse matrix: TPZLinearAnalysis only reuses the matrix when
     * it has NEquations() rows, and with the filter it has only the free ones, so at each assembly it redid the graph
     * and the renumbering (16% of the GIM). Here the first assembly after SetFreeEquations keeps a copy of the matrix
     * not yet factorized (fMolde); the following ones assemble on a copy of it. A copy, and not the same matrix
     * zeroed, because the PARDISO of neopz does not accept factorizing an already factorized matrix again.
     */
    void AssembleSystem();
    /**
     * @brief Solves K dx = rhs in the free equations (those of the filter) with the assembled matrix; dx has all the
     * equations (0 in the fixed ones).
     * @param rhs Right-hand side, with all the equations
     * @return dx
     */
    TPZFMatrix<STATE> SolveFree(const TPZFMatrix<STATE> &rhs);
    /**
     * @brief Norm of v only in the free equations (those of the filter).
     * @param v Vector with all the equations
     */
    REAL FreeNorm(const TPZFMatrix<STATE> &v);
    /**
     * @brief Dot product only in the free equations (those of the filter).
     * @param a First vector
     * @param b Second vector
     */
    REAL FreeDot(const TPZFMatrix<STATE> &a, const TPZFMatrix<STATE> &b);
    /**
     * @brief Copy of v with zero in the fixed equations.
     * @param v Vector with all the equations
     */
    TPZFMatrix<STATE> FreeOnly(const TPZFMatrix<STATE> &v);
    /**
     * @brief Values of the fixed equations of the factor path in x: frozen pressures (lambda fX0 with fScaleFrozen,
     * otherwise fX0; without SolveSeepage, zero: dry slope) and the Dirichlet of u.
     * @param x Vector whose fixed equations are set
     * @param lambda Load factor
     */
    void SetFixed(TPZFMatrix<STATE> &x, REAL lambda) const;
    /**
     * @brief -R(x, lambda) in all the equations (the neopz vector is -R), with the fixed ones of SetFixed; only the
     * vector, without the matrix.
     * @param x State
     * @param lambda Load factor
     * @return -R(x, lambda)
     */
    TPZFMatrix<STATE> ResidualAt(TPZFMatrix<STATE> x, REAL lambda);
    /**
     * @brief External load per unit of lambda, fbar = R(x, 0) - R(x, 1): with the frozen pressures the residual is
     * linear in lambda, R(x, lambda) = R(x, 0) - lambda fbar (fbar: the weight and the pressures). Leaves lambda = 0
     * in the material.
     * @param x State
     * @return fbar
     */
    TPZFMatrix<STATE> LoadVector(const TPZFMatrix<STATE> &x);
    /**
     * @brief Tangent load of the SRM, fbar = -dR/dF at x, by finite difference: rhs = -R(x) with the reduction F and
     * the residual with F (1 + 1e-6). Only the plastic points contribute (in the elastic ones the stress does not
     * depend on F). Leaves F in the material.
     * @param x State
     * @param rhs -R(x) with the reduction F
     * @param F Strength reduction
     * @return fbar
     */
    TPZFMatrix<STATE> ReductionLoad(const TPZFMatrix<STATE> &x, const TPZFMatrix<STATE> &rhs, REAL F);
    /**
     * @brief Parameter v of the path in the material: GIM lambda = v (and, with the hook, F = 1 + 1e-6 in the tangent
     * predictor); SRM lambda = 1 and F = v (v (1 + 1e-6) in the predictor).
     * @param v Parameter of the path
     * @param preditor true in the tangent predictor
     */
    void SetParameter(REAL v, bool preditor);
    /**
     * @brief Weight from lambda = 0 to 1 with the reduction that is in the material, from x (the starting state):
     * Newton steps, each one accepted in the memory; the step starts at 0.5, grows 1.5 times when it converges in up
     * to 8 iterations and is halved when it fails (the continuation of the Common).
     * @param x Starting state on input; the state at lambda = 1 on output
     * @return false: the step became smaller than 0.002 before lambda = 1
     */
    bool ApplyWeight(TPZFMatrix<STATE> &x);
    /**
     * @brief The Newton loop (the body of the public Newton): lambda in the material, the fixed ones of SetFixed and
     * the corrections until |R| < 1e-7 fref in the free ones, with at most maxit corrections; diverge > 0: gives up
     * when |R|/fref goes past this; subida > 0: gives up when the residual rises, from assembly `subida` on. The
     * filter of the free ones must already be set (SetFreeEquations).
     * @param x Initial guess on input, solution on output
     * @param lambda Load factor
     * @param fref Reference norm of the residual
     * @param maxit Maximum number of corrections
     * @param diverge Divergence limit of |R|/fref (0: none)
     * @param subida Assembly from which a rising residual makes it give up (0: never)
     * @param iter Output: corrections made
     * @return true if it converged
     */
    bool NewtonLoop(TPZFMatrix<STATE> &x, REAL lambda, REAL fref, int maxit, REAL diverge, int subida, int &iter);
    /**
     * @brief The SRM weight (the beginning of SRMArcLength and SRMListBisection): lambda from 0 to 1 with
     * F = fSRMStart from the starting state and, if the slope does not stand, again with F / 2 and F / 4. Leaves
     * fXPeso, fX, fV (the F used), fDu, fDv and fFRef.
     * @return false: no equilibrium even with F / 4 (leaves F = 1 in the material)
     */
    bool SRMWeight();
    /**
     * @brief An arc-length increment from the last accepted state (fX, fV).
     * @param l Length of the arc
     * @param x Output: the new state (loaded on the mesh if it converged)
     * @param v Output: the new parameter
     * @param iter Output: assemblies made
     * @param vertical Output: it failed because the tangent load is zero (SRM without plastic points)
     * @return true if it converged
     */
    bool ArcLengthStep(REAL l, TPZFMatrix<STATE> &x, REAL &v, int &iter, bool &vertical);
    /**
     * @brief Arc-length path from the accepted state (fX, fV), the same in the GIM and in the SRM.
     * @param fim Output: reason for the end
     * @return The largest v
     */
    REAL ArcLengthPath(std::string &fim);

    /** @brief Model whose computational mesh is analysed. */
    UnsatModel<TMat> &fModel;
    /** @brief Space of each equation. */
    std::vector<int> fField;
    /** @brief Dirichlet equation -> value. */
    std::map<int64_t, REAL> fDirichlet;
    /** @brief Free u equations. */
    std::vector<int64_t> fFree;
    /** @brief Seepage pressures with lambda = 1 (frozen in the GIM). */
    TPZFMatrix<STATE> fX0;
    /** @brief Sets lambda in the material (SetLoadFactorFunction). */
    std::function<void(REAL)> fSetLoadFactor;
    /** @brief The analysis also scales the frozen pressures by lambda (SetLoadFactorFunction). */
    bool fScaleFrozen = true;
    /** @brief Sets F in the material; optional (empty: no reduction in the predictor). */
    std::function<void(REAL)> fSetReduction;
    /** @brief Prints the lines of each Newton iteration and of each arc-length step (SetVerbose). */
    bool fVerbose = true;
    /** @brief F of the weight in the SRM (SetSRMStart). */
    REAL fSRMStart = 0.8;
    /** @brief End of the path by plateau (SetPlateauTolerance). */
    REAL fTolPatamar = 0.001;
    /** @brief Steps of the path (SetMaxPathSteps). */
    int fMaxPassos = 100;
    /** @brief Accepted steps of the last path (PathHistory). */
    std::vector<PathStep> fCaminho;
    /** @brief Reason for the end of the last path (PathEnd). */
    std::string fFim;

    // state of the arc-length path (GIMArcLength and SRMArcLength)
    /** @brief Parameter of the path: lambda (GIM) or F (SRM). */
    bool fSRM = false;
    /** @brief Last accepted state (all the equations). */
    TPZFMatrix<STATE> fX;
    /** @brief SRM: state at the end of the weight (lambda = 1, before the F path). */
    TPZFMatrix<STATE> fXPeso;
    /** @brief Parameter (lambda or F) of the last accepted state. */
    REAL fV = 0.;
    /** @brief Increment of the last accepted step, only in the free equations (empty: none yet). */
    TPZFMatrix<STATE> fDu;
    /** @brief Increment of the parameter in the last accepted step. */
    REAL fDv = 0.;
    /** @brief GIM: load per unit of lambda (LoadVector). */
    TPZFMatrix<STATE> fFbar;
    /** @brief |weight load| in the free equations: reference of the residual. */
    REAL fFRef = 1.;
    /** @brief Matrix of the free equations not factorized (AssembleSystem). */
    TPZAutoPointer<TPZMatrix<STATE>> fMolde;
    /** @brief The attempts of the last SRMListBisection (Trials). */
    std::vector<Trial> fTentativas;
    /** @brief Work counters (WorkCount). */
    Work fWork;
    /** @brief The counters at the end of the weight of the last SRM (WeightWork). */
    Work fWorkPeso;
    /** @brief The assembled matrix has not been factorized yet (the next solve factorizes). */
    bool fFatorar = false;
};
