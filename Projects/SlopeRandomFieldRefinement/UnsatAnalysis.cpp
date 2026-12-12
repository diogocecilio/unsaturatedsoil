/**
 * @file UnsatAnalysis.cpp
 * @brief Implementation of UnsatAnalysis: equations, seepage, safety-factor path (GIM and SRM by arc-length) and
 * post-processing, with the explicit instantiations for the accepted materials.
 */

#include "UnsatAnalysis.h"

#include "TPZSpStructMatrix.h"
#include "TPZVTKGeoMesh.h"
#include "pzstepsolver.h"
#include "pzcompel.h"
#include "pzgeoel.h"
#include "TPZMaterial.h"
#include "pzmultiphysicselement.h"
#include "pzinterpolationspace.h"
#include "pzerror.h"

#include <cstdlib>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <limits>

// Materials of the instantiations at the end of the file
#include "Plasticity/TPZElasticResponse.h"
#include "Plasticity/TPZMatPoroElastoPlasticUP.h"
#include "Plasticity/TPZMatUnsaturatedUPwPa.h"
#include "Plasticity/TPZPlasticStepModifiedCamClay.h"
#include "Plasticity/TPZPlasticStepVoigt.h"
#include "Plasticity/TPZYCMohrCoulombPV2.h"
#include "HPMaterial.h"

// false: the equations are not renumbered, as in TPZPoroElastoPlasticUPAnalysis
template <class TMat>
UnsatAnalysis<TMat>::UnsatAnalysis(UnsatModel<TMat> &model) : TPZLinearAnalysis(model.CompMesh(), false), fModel(model)
{
    // Non-symmetric sparse matrix (stores only the nonzeros): the u-p coupling (-Q and Q^T), the plastic tangent and
    // the pressure-dependent permeability break the symmetry. The analysis keeps a copy
    TPZSpStructMatrix<STATE> strmat(model.CompMesh());
    // Assembly threads: 8, or the value of the environment variable PZ_THREADS (0 = serial; on the cluster, with one
    // process per core, use PZ_THREADS=0)
    const char *nth = std::getenv("PZ_THREADS");
    strmat.SetNumThreads(nth ? std::atoi(nth) : 8);
    SetStructuralMatrix(strmat);

    // Direct solver: LU factorization; with the sparse matrix and MKL, PARDISO does the factorization
    TPZStepSolver<STATE> solver;
    solver.SetDirect(ELU);
    SetSolver(solver);

    IdentifyEquations(); // space of each equation, the Dirichlet ones and the free ones
}

template <class TMat>
void UnsatAnalysis<TMat>::IdentifyEquations()
{
    TPZMultiphysicsCompMesh *cmesh = fModel.CompMesh();
    TPZVec<TPZCompMesh *> &meshvec = cmesh->MeshVector();
    const int nspaces = meshvec.size();
    TPZBlock &block = cmesh->Block();
    const int64_t neq = cmesh->NEquations();

    // The connects of the multiphysics mesh are those of the atomic ones in sequence: first those of mesh 0 (u), then
    // those of mesh 1 (p_w), ... Connect ic of atomic mesh s is connect offset[s] + ic of the multiphysics mesh
    TPZManVector<int64_t, 4> offset(nspaces + 1, 0);
    for (int s = 0; s < nspaces; s++) offset[s + 1] = offset[s] + meshvec[s]->NConnects();

    // 1. space of each equation: the equations of a connect are at Position(seq) ... Position(seq) + Size(seq) - 1
    fField.assign(neq, -1);
    for (int s = 0; s < nspaces; s++) {
        for (int64_t ic = offset[s]; ic < offset[s + 1]; ic++) {
            const int64_t seq = cmesh->ConnectVec()[ic].SequenceNumber();
            if (seq < 0) continue; // connect not in use
            const int64_t pos = block.Position(seq);
            for (int k = 0; k < block.Size(seq); k++) fField[pos + k] = s;
        }
    }

    // 2. Dirichlet: the connects of the boundary elements of each BC, in the space of the BC. In a connect with nstate
    // components, equation pos + k belongs to component k % nstate (a high-order connect has several functions)
    fDirichlet.clear();
    const int matid = fModel.Material()->Id();
    for (const auto &bc : fModel.DirichletBCs()) {
        TPZCompMesh *atomic = meshvec[bc.field];
        const int nstate = atomic->FindMaterial(matid)->NStateVariables();
        for (TPZCompEl *cel : atomic->ElementVec()) {
            if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != bc.id) continue;
            TPZGeoEl *gel = cel->Reference();
            for (int i = 0; i < cel->NConnects(); i++) {
                const int64_t seq = cmesh->ConnectVec()[offset[bc.field] + cel->ConnectIndex(i)].SequenceNumber();
                const int64_t pos = block.Position(seq);
                // value: f at the node for the vertex connects (the first NCornerNodes()); for the others (edge
                // midpoints) 0, the hierarchical coefficient of a linear value on the edge (f of higher degree is not
                // reproduced)
                TPZManVector<STATE, 3> v2(nstate, 0.);
                if (bc.f && i < gel->NCornerNodes()) {
                    TPZManVector<REAL, 3> x(3, 0.);
                    gel->NodePtr(i)->GetCoordinates(x);
                    TPZFMatrix<STATE> v1(nstate, nstate, 0.);
                    bc.f(x, v2, v1);
                }
                for (int k = 0; k < block.Size(seq); k++)
                    for (int c : bc.comps)
                        if (k % nstate == c) fDirichlet[pos + k] = (k < nstate) ? v2[c] : 0.;
            }
        }
    }

    // 3. free: displacements without Dirichlet (those of the factor path; the pressures stay frozen)
    fFree.clear();
    for (int64_t eq = 0; eq < neq; eq++)
        if (fField[eq] == 0 && !fDirichlet.count(eq)) fFree.push_back(eq);
}

template <class TMat>
void UnsatAnalysis<TMat>::SetFreeEquations(const std::vector<int64_t> &free)
{
    // The filter lives in the structural matrix: in Assemble only the active equations enter, and the matrix and the
    // vector have free.size() rows (in increasing order of the equations). The others keep the value in the solution
    TPZVec<int64_t> ativas(free.size());
    for (size_t i = 0; i < free.size(); i++) ativas[i] = free[i];
    TPZEquationFilter &filtro = StructMatrix()->EquationFilter();
    filtro.Reset(); // SetActiveEquations stops if the filter already has equations (from a previous call)
    filtro.SetActiveEquations(ativas);
    // the sparse matrix keeps the structure (where the nonzeros are) of the equations of the old filter, and Assemble
    // only creates another one if the number of rows changes: by erasing it, the next Assemble creates the matrix with
    // the structure of the new filter
    if (fSolver) MatrixSolver<STATE>().ResetMatrix();
    fMolde = nullptr; // the structure of the free equations changed
}

template <class TMat>
void UnsatAnalysis<TMat>::LoadSolution(const TPZFMatrix<STATE> &sol)
{
    TPZLinearAnalysis::LoadSolution(sol); // solution on the multiphysics mesh
    fModel.CompMesh()->LoadSolutionFromMultiPhysics(); // and on the atomic ones (the material reads the fields there)
}

template <class TMat>
void UnsatAnalysis<TMat>::AssembleSystem()
{
    TPZMatrixSolver<STATE> &sol = MatrixSolver<STATE>();
    fWork.tangentes++;
    fFatorar = true; // new matrix: the next solve factorizes
    if (!fMolde) { // first assembly with this filter: creates the matrix and keeps a copy before factorizing
        Assemble();
        fMolde = dynamic_cast<TPZMatrix<STATE> *>(sol.Matrix()->Clone());
        return;
    }
    sol.SetMatrix(dynamic_cast<TPZMatrix<STATE> *>(fMolde->Clone()));
    sol.Matrix()->Zero();
    fRhs.Redim(fCompMesh->NEquations(), 1);
    fStructMatrix->Assemble(*sol.Matrix(), fRhs, fGuiInterface);
}

template <class TMat>
TPZFMatrix<STATE> UnsatAnalysis<TMat>::SolveFree(const TPZFMatrix<STATE> &rhs)
{
    // the matrix has only the free equations and the vector has all of them: gather the free ones of the vector
    // (Gather), solve and scatter the answer back to their positions (Scatter). It does not use Solve() of
    // TPZLinearAnalysis, which would load dx on the mesh
    TPZEquationFilter &filtro = StructMatrix()->EquationFilter();
    TPZFMatrix<STATE> br(filtro.NActiveEquations(), 1, 0.), yr, y(rhs.Rows(), 1, 0.);
    filtro.Gather(rhs, br);
    fWork.solucoes++;
    if (fFatorar) fWork.fatoracoes++, fFatorar = false;
    MatrixSolver<STATE>().Solve(br, yr); // the first time it factorizes (PARDISO LU)
    filtro.Scatter(yr, y);
    return y;
}

template <class TMat>
REAL UnsatAnalysis<TMat>::FreeNorm(const TPZFMatrix<STATE> &v)
{
    TPZEquationFilter &filtro = StructMatrix()->EquationFilter();
    TPZFMatrix<STATE> vr(filtro.NActiveEquations(), 1, 0.);
    filtro.Gather(v, vr);
    return Norm(vr);
}

template <class TMat>
REAL UnsatAnalysis<TMat>::FreeDot(const TPZFMatrix<STATE> &a, const TPZFMatrix<STATE> &b)
{
    TPZEquationFilter &filtro = StructMatrix()->EquationFilter();
    TPZFMatrix<STATE> ar(filtro.NActiveEquations(), 1, 0.), br(filtro.NActiveEquations(), 1, 0.);
    filtro.Gather(a, ar);
    filtro.Gather(b, br);
    return Dot(ar, br);
}

template <class TMat>
TPZFMatrix<STATE> UnsatAnalysis<TMat>::FreeOnly(const TPZFMatrix<STATE> &v)
{
    TPZEquationFilter &filtro = StructMatrix()->EquationFilter();
    TPZFMatrix<STATE> vr(filtro.NActiveEquations(), 1, 0.), w(v.Rows(), 1, 0.);
    filtro.Gather(v, vr);
    filtro.Scatter(vr, w);
    return w;
}

// Steady-state seepage after the drawdown, with the skeleton at rest:
//   free: p_w without Dirichlet          fixed: u = 0 (rigid skeleton), p_w of Dirichlet, p_a = 0 (passive air)
// Newton on the free ones: in u-p the problem is linear (converges in one iteration); in the unsaturated case the
// permeability drops where p_w < 0 and the problem is nonlinear
template <class TMat>
void UnsatAnalysis<TMat>::SolveSeepage()
{
    TMat *mat = fModel.Material();
    const int64_t neq = fModel.CompMesh()->NEquations();

    // starting state: everything zero and the Dirichlet values of the pressures (u stays zero even with Dirichlet of u:
    // the skeleton does not move during the seepage)
    TPZFMatrix<STATE> x(neq, 1, 0.);
    for (const auto &[eq, v] : fDirichlet)
        if (fField[eq] > 0) x(eq, 0) = v;

    // free: only the water pressures (space 1) without Dirichlet; all the others keep the value of x
    std::vector<int64_t> livres;
    for (int64_t eq = 0; eq < neq; eq++)
        if (fField[eq] == 1 && !fDirichlet.count(eq)) livres.push_back(eq);
    SetFreeEquations(livres);

    // Steady state: the material does an implicit time step, R = storage + dt x flow. With a huge dt the storage (which
    // does not grow with dt) becomes negligible and the step is the steady state, with or without storage in the
    // material (the library used dt = 1 and zeroed the storage in the material: Kw = 1e30, S_w = 1)
    mat->SetTimeStep(1.e12);
    REAL r0 = 0.;
    bool convergiu = false;
    for (int it = 0; it < 30; it++) {
        LoadSolution(x);
        AssembleSystem(); // Rhs() = -R in all equations; the tangent matrix only in the free ones
        const REAL r = FreeNorm(Rhs());
        if (it == 0) r0 = r;
        if (fVerbose) std::cout << "  percolacao: iteracao " << it << "  |R|/|R0| = " << (r0 > 0. ? r / r0 : 0.) << std::endl;
        if (r <= 1.e-10 * r0) {
            convergiu = true;
            break;
        }
        x += SolveFree(Rhs()); // Newton: K dx = -R
    }
    mat->SetTimeStep(0.); // back to the default (no flow): in the GIM the pressures stay frozen
    if (!convergiu) DebugStop(); // the seepage did not converge in 30 iterations
    fX0 = x;
    LoadSolution(fX0); // the pressure field stays on the mesh (post-processing)
}

// The connects of the pressure meshes come after those of u in the multiphysics mesh (offset = NConnects of the
// previous ones). In each element (domain and boundary), the first NCornerNodes() connects are those of the vertices;
// at a node shared by several elements the value is the same (the function depends only on the position)
template <class TMat>
void UnsatAnalysis<TMat>::SetFrozenPressures(const std::function<REAL(int espaco, const TPZVec<REAL> &x)> &p)
{
    TPZMultiphysicsCompMesh *cmesh = fModel.CompMesh();
    TPZVec<TPZCompMesh *> &meshvec = cmesh->MeshVector();
    TPZBlock &block = cmesh->Block();
    fX0.Redim(cmesh->NEquations(), 1);
    int64_t offset = meshvec[0]->NConnects();
    for (int s = 1; s < meshvec.size(); s++) {
        for (TPZCompEl *cel : meshvec[s]->ElementVec()) {
            if (!cel || !cel->Reference()) continue;
            TPZGeoEl *gel = cel->Reference();
            for (int i = 0; i < gel->NCornerNodes() && i < cel->NConnects(); i++) {
                const int64_t seq = cmesh->ConnectVec()[offset + cel->ConnectIndex(i)].SequenceNumber();
                if (seq < 0) continue;
                TPZManVector<REAL, 3> x(3, 0.);
                gel->NodePtr(i)->GetCoordinates(x);
                fX0(block.Position(seq), 0) = p(s, x);
            }
        }
        offset += meshvec[s]->NConnects();
    }
}

template <class TMat>
void UnsatAnalysis<TMat>::SetFixed(TPZFMatrix<STATE> &x, REAL lambda) const
{
    const REAL s = fScaleFrozen ? lambda : 1.; // u-p: pressures x lambda; unsaturated: the material scales
    const bool seepage = fX0.Rows() == x.Rows();
    for (int64_t eq = 0; eq < x.Rows(); eq++)
        if (fField[eq] > 0) x(eq, 0) = seepage ? s * fX0.GetVal(eq, 0) : 0.;
    for (const auto &[eq, v] : fDirichlet)
        if (fField[eq] == 0) x(eq, 0) = v;
}

template <class TMat>
TPZFMatrix<STATE> UnsatAnalysis<TMat>::ResidualAt(TPZFMatrix<STATE> x, REAL lambda)
{
    fSetLoadFactor(lambda);
    SetFixed(x, lambda);
    LoadSolution(x);
    fWork.residuos++;
    AssembleResidual();
    return Rhs();
}

template <class TMat>
TPZFMatrix<STATE> UnsatAnalysis<TMat>::LoadVector(const TPZFMatrix<STATE> &x)
{
    // -R(x, 1) - (-R(x, 0)) = R(x, 0) - R(x, 1): the internal part (stresses of x) is the same in both and cancels
    TPZFMatrix<STATE> fbar = ResidualAt(x, 1.);
    fbar -= ResidualAt(x, 0.);
    return fbar;
}

// Newton with fixed lambda: K(x) dx = -R(x) in the free equations, x <- x + dx, until |R| < 1e-7 |fbar| (the
// tolerance of the Common and of TPZUnsatAnalysis). In the fixed ones, x keeps the values of SetFixed. The stresses of
// each iteration come from the memory (the last accepted state) and from the strain of x; the memory only changes in
// AcceptSolution
template <class TMat>
bool UnsatAnalysis<TMat>::Newton(TPZFMatrix<STATE> &x, REAL lambda, int &iter)
{
    if (!fSetLoadFactor) { // the problem has to say how lambda enters the material
        std::cerr << "UnsatAnalysis::Newton: falta SetLoadFactorFunction (como lambda entra no material)" << std::endl;
        DebugStop();
    }
    SetFreeEquations(fFree);
    const REAL fref = FreeNorm(LoadVector(x)); // reference: the external load with lambda = 1, in the free equations
    return NewtonLoop(x, lambda, fref, 20, 0., 0, iter);
}

// The Newton loop, separated so that SRMListBisection can use it with another ceiling of corrections and without
// redoing the filter and the reference load at each factor. With maxit = 20, diverge = 0 and subida = 0 it is the
// usual Newton
template <class TMat>
bool UnsatAnalysis<TMat>::NewtonLoop(TPZFMatrix<STATE> &x, REAL lambda, REAL fref, int maxit, REAL diverge, int subida,
                                     int &iter)
{
    const REAL tol = 1.e-7;
    fSetLoadFactor(lambda);
    SetFixed(x, lambda);
    bool ok = false;
    REAL ePrev = -1.; // |R|/|fbar| of the previous assembly (rise rule)
    for (iter = 0;; iter++) {
        LoadSolution(x);
        AssembleSystem(); // Rhs() = -R(x) and the tangent K(x) in the free equations
        const REAL e = FreeNorm(Rhs()) / fref;
        if (fVerbose)
            std::cout << "    Newton (lambda = " << lambda << "): iteracao " << iter << "  |R|/|fbar| = " << e << std::endl;
        if (!std::isfinite(e)) break; // diverged
        if (e < tol) { // x converged and loaded on the mesh
            ok = true;
            break;
        }
        if (diverge > 0. && e > diverge) break; // the residual went past the given limit: give up before the ceiling
        if (subida > 0 && iter + 1 >= subida && ePrev > 0. && e > ePrev) break; // residual rising (iter + 1 assemblies)
        ePrev = e;
        if (iter == maxit) break;
        try {
            x += SolveFree(Rhs()); // dx only in the free equations
        } catch (...) { // singular tangent (collapse)
            break;
        }
    }
    if (!ok) fWork.newtonFalhos++;
    return ok;
}

// SRM: fbar = -dR/dF = (R(x, F) - R(x, F + h)) / h; the neopz vector is -R, so fbar = (rhs(F + h) - rhs(F)) / h
template <class TMat>
TPZFMatrix<STATE> UnsatAnalysis<TMat>::ReductionLoad(const TPZFMatrix<STATE> &x, const TPZFMatrix<STATE> &rhs, REAL F)
{
    const REAL h = 1.e-6 * F;
    fSetReduction(F + h);
    TPZFMatrix<STATE> f = ResidualAt(x, 1.); // -R(x) with F + h (only the vector: the assembled tangent stays)
    fSetReduction(F);
    f -= rhs;
    f *= 1. / h;
    return f;
}

template <class TMat>
void UnsatAnalysis<TMat>::SetParameter(REAL v, bool preditor)
{
    if (fSRM) {
        fSetLoadFactor(1.);
        fSetReduction(preditor ? v * (1. + 1.e-6) : v);
        return;
    }
    fSetLoadFactor(v);
    if (fSetReduction) fSetReduction(preditor ? 1. + 1.e-6 : 1.);
}

// One increment of the cylindrical arc-length (de Souza Neto et al. 2008, Box 4.4) from the last accepted state
// (fX, fV): finds x and the parameter v (lambda in the GIM, F in the SRM) with R(x, v) = 0 and |Du| = l, where
// Du = x - fX in the free equations.
//  predictor: secant (the previous accepted increment fDu, stretched to length l) or, in the first step of the path,
//             tangent (dv = l / |dwb|, Eq. 4.122, with the sign of the secant criterion, Eq. 4.123)
//  corrector: dws = K^-1 (-R) and dwb = K^-1 fbar (the dws and dwb of its IterativeProcessArcLength);
//             du = dws + dv dwb, with dv from the constraint |Du + du| = l (Eqs. 4.116-4.117) and, of the two roots,
//             the one of smaller angle (Eq. 4.118). fbar = -dR/dv: in the GIM the load fFbar, the same along the
//             whole path; in the SRM the ReductionLoad, again at each assembly (it depends on the state: only the
//             plastic points contribute)
template <class TMat>
bool UnsatAnalysis<TMat>::ArcLengthStep(REAL l, TPZFMatrix<STATE> &x, REAL &v, int &iter, bool &vertical)
{
    const REAL tol = 1.e-7; // |R| / |fbar| in the free equations, as in the Newton
    const int kmax = 12; // steps counting the predictor
    REAL ePrev = -1.; // |R| / |fbar| of the previous assembly of the step (divergence rule)
    x = fX;
    v = fV;
    vertical = false;
    TPZFMatrix<STATE> Du(x.Rows(), 1, 0.); // increment of the step, only in the free equations: x = fX + Du
    iter = 0;

    // secant predictor: the previous increment itself gives the direction (and the sign); only if l is not out of
    // proportion to it
    const REAL normDun = fDu.Rows() ? FreeNorm(fDu) : 0.;
    const bool secante = normDun > 0. && l < 100. * normDun;
    int k = 1;
    if (secante) {
        const REAL s = l / normDun;
        Du = fDu;
        Du *= s;
        x += Du;
        v += s * fDv;
        k = 2; // the predictor already took the first step
    }
    const int kfirst = k;
    for (; k <= kmax; k++) {
        iter = k - kfirst + 1; // assemblies up to here
        if (!(v > 0.)) return false; // the path went back to v <= 0
        SetParameter(v, k == 1); // slightly smaller surface only in the tangent predictor
        SetFixed(x, fSRM ? 1. : v);
        LoadSolution(x);
        AssembleSystem(); // Rhs() = -R(x, v) and the tangent K(x) in the free equations
        const TPZFMatrix<STATE> rhs = Rhs(); // copy: the SRM load assembles another residual in its place
        const REAL e = FreeNorm(rhs) / fFRef;
        // diverged: the residual went past the load fbar itself (in the steps that converge it stays below ~0.1);
        // before, the limit was 1e6 and the doomed steps spent all the assemblies up to kmax before the arc was
        // reduced
        if (!std::isfinite(e) || e > 1.) return false;
        if (k > 1 && e < tol) return true; // converged (at k = 1, x is still the accepted state)
        // from the 5th assembly on, residual rising: the step will not converge, give up now (the arc is reduced)
        if (iter >= 5 && ePrev > 0. && e > ePrev) return false;
        ePrev = e;
        TPZFMatrix<STATE> dws, dwb;
        try {
            dws = SolveFree(rhs); // K dws = -R: the correction with v fixed
            // K dwb = fbar: how much x moves per unit of v (same factorization)
            dwb = SolveFree(fSRM ? ReductionLoad(x, rhs, k == 1 ? v * (1. + 1.e-6) : v) : fFbar);
        } catch (...) {
            return false; // singular tangent
        }
        const REAL a = FreeDot(dwb, dwb);
        if (!(a > 0.)) {
            vertical = a == 0.; // zero tangent load: no plastic point (SRM)
            return false;
        }
        REAL dv;
        if (k == 1) {
            // tangent predictor: |dv dwb| = l, with the sign of fDu . dwb (its computelamda0 used u, zeroed at each
            // step, and the sign always came out +)
            const REAL sinal = (fDu.Rows() && FreeDot(fDu, dwb) < 0.) ? -1. : 1.;
            dv = sinal * l / std::sqrt(a);
            // SRM with few plastic points (e.g. the start with the strength doubled): the tangent load is small and the
            // predictor asks for a huge jump of F, which the corrector does not reach. The path is still almost
            // vertical
            if (fSRM && std::abs(dv) > 0.25 * v) {
                vertical = true;
                return false;
            }
        } else {
            // constraint |Du + dws + dv dwb| = l: a dv^2 + b dv + c = 0 (the aa, bb and cc of its computelamda)
            TPZFMatrix<STATE> w(Du);
            w += dws;
            const REAL b = 2. * FreeDot(w, dwb), c = FreeDot(w, w) - l * l, disc = b * b - 4. * a * c;
            if (disc < 0.) return false; // no real root: the arc does not cut the path near here
            // roots without numerical cancellation: q = -(b + sign(b) sqrt(disc)) / 2, r1 = q / a, r2 = c / q
            const REAL q = -0.5 * (b + (b >= 0. ? 1. : -1.) * std::sqrt(disc));
            const REAL r1 = q / a, r2 = q != 0. ? c / q : r1;
            // smallest angle between the new and the current increment: maximizes (Du + dws + dv dwb) . Du, that is,
            // dv (dwb . Du). It does not need the two extra assemblies of the choice by residual of its
            // computelamdacris
            const REAL dir = FreeDot(dwb, Du);
            dv = r1 * dir >= r2 * dir ? r1 : r2;
        }
        v += dv;
        TPZFMatrix<STATE> du(dwb);
        du *= dv;
        du += dws; // du = dws + dv dwb, only in the free equations
        x += du;
        Du += du;
    }
    return false; // did not converge in kmax steps
}

// The path, with the parameters of the Common (the same in the GIM and in the SRM):
//  - the arc l starts at 0.25 |u| of the initial state and is adjusted to ~10 assemblies per step (between half and
//    double, at most 2 |u|); if the step fails, l is halved, from the same accepted state;
//  - vertical step (SRM with no or few plastic points: F hardly changes the residual and the arc does not move):
//    Newton with F 10% larger from the accepted state; if the Newton does not converge, the collapse is earlier: the
//    increase is halved (down to 0.1%: end "vertical", FS with that precision). The next step goes back to the
//    tangent predictor;
//  - end: plateau (v grows less than fTolPatamar, default 0.001, in a step with the requested l), v >= 10,
//    l < 1e-4 |u| or fMaxPassos (default 100) steps.
// Each accepted step goes to fCaminho (PathHistory) and the reason for the end to fFim (PathEnd).
template <class TMat>
REAL UnsatAnalysis<TMat>::ArcLengthPath(std::string &fim)
{
    const REAL tolPatamar = fTolPatamar, limite = 10.;
    const int alvo = 10, maxPassos = fMaxPassos;
    const REAL uRef = FreeNorm(fX); // size of the displacements of the initial state: the scale of the arc
    const REAL lMax = 2. * uRef, lMin = 1.e-4 * uRef;
    REAL l = 0.25 * uRef, lPedido = l, maior = fV;
    REAL aumento = 0.1; // vertical step: F grows 10% (half at each Newton that fails)
    fim = std::to_string(maxPassos) + " passos";
    fCaminho.clear();
    for (int passo = 1; passo <= maxPassos; passo++) {
        TPZFMatrix<STATE> xn;
        REAL vn = 0.;
        int it = 0;
        bool vertical = false;
        if (!ArcLengthStep(l, xn, vn, it, vertical)) {
            if (vertical && fSRM) {
                xn = fX;
                vn = (1. + aumento) * fV;
                SetParameter(vn, false);
                if (!Newton(xn, 1., it)) {
                    if (fVerbose)
                        std::printf("    %5d %10.5f %10s %4d %11s  falhou: aumento pela metade\n", passo, vn, "", it,
                                    "(vertical)");
                    aumento *= 0.5;
                    if (aumento < 1.e-3) {
                        fim = "vertical";
                        break;
                    }
                    continue;
                }
                AcceptSolution();
                fCaminho.push_back({passo, vn, vn - fV, 0., 0., it, MaxDisplacement(xn, fXPeso)});
                fX = xn;
                fV = vn;
                fDu.Resize(0, 0);
                fDv = 0.;
                maior = std::max(maior, fV);
                if (fVerbose) std::printf("    %5d %10.5f %10s %4d %11s\n", passo, fV, "", it, "(vertical)");
                continue;
            }
            if (fVerbose) std::printf("    %5d %10s %10s %4d %11.3e  falhou: arco pela metade\n", passo, "", "", it, l);
            fWork.arcoFalhos++;
            l *= 0.5;
            if (l < lMin) {
                fim = "arco minimo";
                break;
            }
            continue;
        }
        AcceptSolution(); // memory <- converged state (loaded on the mesh by ArcLengthStep)
        TPZFMatrix<STATE> du(xn);
        du -= fX;
        fDu = FreeOnly(du);
        fDv = vn - fV;
        fX = xn;
        fV = vn;
        maior = std::max(maior, fV);
        fCaminho.push_back({passo, fV, fDv, l, lPedido, it, MaxDisplacement(fX, fSRM ? fXPeso : TPZFMatrix<STATE>())});
        if (fVerbose) std::printf("    %5d %10.5f %+10.5f %4d %11.3e\n", passo, fV, fDv, it, l);
        if (fDv * lPedido / l < tolPatamar) { // v stopped growing: the collapse
            fim = "patamar";
            break;
        }
        if (fV >= limite) {
            fim = fSRM ? "F limite" : "lambda limite";
            break;
        }
        l = std::min(lMax, l * std::min(2., std::max(0.5, std::sqrt(REAL(alvo) / it))));
        lPedido = l;
    }
    fFim = fim;
    return maior;
}

// Gamma factor of the GIM by arc-length, with the parameters of the Common (which gave 0.885747 on the coarse mesh
// of H = 10 m):
//  1. first point: Newton with lambda = 0.5 from the stress-free state (half of it if it does not converge)
//  2. the lambda path (ArcLengthPath). Gamma = the largest lambda of the path
template <class TMat>
REAL UnsatAnalysis<TMat>::GIMArcLength()
{
    if (!fSetLoadFactor) { // the problem has to say how lambda enters the material
        std::cerr << "UnsatAnalysis::GIMArcLength: falta SetLoadFactorFunction (como lambda entra no material)" << std::endl;
        DebugStop();
    }
    const int64_t neq = fModel.CompMesh()->NEquations();
    fSRM = false;
    fCaminho.clear();
    fFim = "sem caminho"; // until ArcLengthPath

    // 1. first point of the path
    TPZFMatrix<STATE> x(neq, 1, 0.);
    REAL lambda = 0.5;
    int it = 0;
    while (!Newton(x, lambda, it)) {
        lambda *= 0.5;
        if (lambda < 0.01) {
            std::cout << "  GIM: sem equilibrio nem com lambda pequeno" << std::endl;
            return 0.;
        }
        x.Zero(); // again from the stress-free state
    }
    AcceptSolution();
    fX = x;
    fV = lambda;
    fDu.Resize(0, 0);
    fDv = 0.;
    fFbar = LoadVector(fX); // the same along the whole path (frozen pressures)
    fFRef = FreeNorm(fFbar);

    // 2. path
    if (fVerbose) {
        std::printf("  GIM arc-length\n    %5s %10s %10s %4s %11s\n", "passo", "lambda", "dlambda", "it", "arco l");
        std::printf("    %5d %10.5f %10s %4d %11s\n", 0, fV, "", it, "(Newton)");
    }
    std::string fim;
    const REAL gamma = ArcLengthPath(fim);
    if (fVerbose) std::printf("  GIM: Gamma = %.6f (fim: %s)\n", gamma, fim.c_str());
    if (fSetReduction) fSetReduction(1.); // a step that failed in the predictor may have left 1 + 1e-6 in the material
    LoadSolution(fX); // the mesh keeps the last accepted state (the collapse mechanism)
    return gamma;
}

template <class TMat>
bool UnsatAnalysis<TMat>::ApplyWeight(TPZFMatrix<STATE> &x)
{
    REAL lambda = 0., dl = 0.5;
    while (lambda < 1. && dl > 2.e-3 * std::max(lambda, REAL(0.01))) {
        const REAL lt = std::min(lambda + dl, REAL(1.));
        TPZFMatrix<STATE> xt(x);
        int it = 0;
        if (Newton(xt, lt, it)) {
            AcceptSolution();
            x = xt;
            lambda = lt;
            if (it <= 8) dl *= 1.5;
        } else {
            dl *= 0.5; // again from the last accepted state (x and the memory did not change)
        }
    }
    return lambda >= 1.;
}

template <class TMat>
REAL UnsatAnalysis<TMat>::SRMArcLength()
{
    if (!fSetLoadFactor || !fSetReduction) {
        std::cerr << "UnsatAnalysis::SRMArcLength: falta SetLoadFactorFunction (o peso) ou SetStrengthReductionFunction (F)"
                  << std::endl;
        DebugStop();
    }
    // 1. the weight (SRMWeight)
    if (!SRMWeight()) return 0.;

    // 2. F path
    fSRM = true;
    if (fVerbose) {
        std::printf("  SRM arc-length\n    %5s %10s %10s %4s %11s\n", "passo", "F", "dF", "it", "arco l");
        std::printf("    %5d %10.5f %10s %4s %11s\n", 0, fV, "", "", "(peso)");
    }
    std::string fim;
    const REAL fs = ArcLengthPath(fim);
    if (fVerbose) std::printf("  SRM: FS = %.6f (fim: %s)\n", fs, fim.c_str());
    fSRM = false;
    fSetReduction(1.);
    fSetLoadFactor(1.);
    LoadSolution(fX); // the mesh keeps the last accepted state (the collapse mechanism)
    return fs;
}

// The SRM weight: the beginning of SRMArcLength, separated so that SRMListBisection starts from the same state
template <class TMat>
bool UnsatAnalysis<TMat>::SRMWeight()
{
    TMat *mat = fModel.Material();
    const auto partida = *mat->GetMemory(); // starting state: stress-free (and the properties of each point)
    const int64_t neq = fModel.CompMesh()->NEquations();
    fSRM = false;
    fCaminho.clear();
    fFim = "sem caminho"; // until ArcLengthPath

    // whole weight with F = F0 (below 1: the F path crosses F = 1 continuously) and, if the slope does not stand
    // (FS < F0), F0 / 2
    TPZFMatrix<STATE> x(neq, 1, 0.);
    REAL F0 = fSRMStart;
    fSetReduction(F0);
    while (!ApplyWeight(x)) {
        if (fVerbose) std::printf("  SRM: o talude nao fica em pe com o peso todo e F = %g\n", F0);
        F0 *= 0.5;
        if (F0 < 0.2) {
            std::cout << "  SRM: sem equilibrio com o peso todo nem com F = " << 2. * F0 << std::endl;
            fSetReduction(1.);
            return false;
        }
        *mat->GetMemory() = partida; // again from the starting state
        x.Zero();
        fSetReduction(F0);
    }
    fXPeso = x;
    fX = x;
    fV = F0;
    fDu.Resize(0, 0);
    fDv = 0.;
    fFRef = FreeNorm(LoadVector(fX)); // residual reference: the weight load, as in the GIM
    fWorkPeso = fWork;
    return true;
}

// Conventional SRM: prescribed factors and bisection (the search of CollapseSearch in UnsatCommon/UnsatFS.h), with
// the weight and the Newton loop of SRMArcLength. Each F starts from the last state that converged (x and the
// memory); a Newton that fails does not change the memory (it only changes in AcceptSolution), and its x is discarded
template <class TMat>
REAL UnsatAnalysis<TMat>::SRMListBisection(const ListControls &c)
{
    if (!fSetLoadFactor || !fSetReduction) {
        std::cerr << "UnsatAnalysis::SRMListBisection: falta SetLoadFactorFunction (o peso) ou "
                     "SetStrengthReductionFunction (F)" << std::endl;
        DebugStop();
    }
    fTentativas.clear();
    if (!SRMWeight()) return 0.;
    const REAL F0 = fV, inf = std::numeric_limits<REAL>::infinity();
    if (fVerbose) {
        std::printf("  SRM por fatores prescritos (dF = %g, tol = %g, teto de %d correcoes%s%s)\n    %5s %10s %4s\n", c.dF,
                    c.tol, c.maxIt, c.retry ? ", nova tentativa" : "",
                    c.diverge > 0. || c.subida > 0 ? ", desistencia por divergencia" : "", "n", "F", "it");
        std::printf("    %5d %10.5f %4s  (peso)\n", 0, F0, "");
    }
    REAL Fok = F0, Ffail = inf;
    TPZFMatrix<STATE> xok = fX;
    std::string fim = "intervalo";
    for (int n = 1;; n++) {
        REAL F;
        if (std::isfinite(Ffail) && Ffail - Fok > c.tol) F = 0.5 * (Fok + Ffail); // bisection
        else if (std::isfinite(Ffail)) {
            if (!c.retry) break;
            F = Ffail; // closed interval: the F that failed, again, from the closest state
        } else F = F0 + c.dF * (std::floor((Fok - F0) / c.dF + 1.e-9) + 1.); // the next one in the list
        if (F > c.Fmax) {
            fim = "F limite";
            break;
        }
        TPZFMatrix<STATE> xt(xok);
        fSetReduction(F);
        int it = 0;
        const bool ok = NewtonLoop(xt, 1., fFRef, c.maxIt, c.diverge, c.subida, it);
        if (fVerbose) std::printf("    %5d %10.5f %4d  %s\n", n, F, it, ok ? "" : "nao convergiu");
        if (ok) {
            AcceptSolution();
            xok = xt;
            const REAL um = MaxDisplacement(xok, fXPeso);
            fTentativas.push_back({F, true, it, um});
            fCaminho.push_back({n, F, F - Fok, 0., 0., it, um});
            if (F == Ffail) Ffail = inf; // the new attempt converged: the list goes on
            Fok = F;
        } else {
            fTentativas.push_back({F, false, it, 0.});
            if (std::isfinite(Ffail) && F == Ffail) break; // the new attempt also failed
            Ffail = F;
        }
    }
    fX = xok;
    fV = Fok;
    fFim = fim;
    if (fVerbose) std::printf("  SRM: FS = %.6f (fim: %s)\n", Fok, fim.c_str());
    fSetReduction(1.);
    fSetLoadFactor(1.);
    LoadSolution(fX); // the mesh keeps the last state that converged
    return Fok;
}

template <class TMat>
REAL UnsatAnalysis<TMat>::MaxDisplacement(const TPZFMatrix<STATE> &x, const TPZFMatrix<STATE> &ref) const
{
    TPZMultiphysicsCompMesh *cmesh = fModel.CompMesh();
    TPZCompMesh *mu = cmesh->MeshVector()[0]; // the u mesh: its connects are the first ones of the multiphysics mesh
    TPZBlock &block = cmesh->Block();
    const bool temRef = ref.Rows() == x.Rows();
    REAL m2 = 0.;
    for (TPZCompEl *cel : mu->ElementVec()) {
        if (!cel || !cel->Reference()) continue;
        TPZGeoEl *gel = cel->Reference();
        for (int i = 0; i < gel->NCornerNodes() && i < cel->NConnects(); i++) {
            const int64_t seq = cmesh->ConnectVec()[cel->ConnectIndex(i)].SequenceNumber();
            if (seq < 0) continue;
            const int64_t pos = block.Position(seq);
            REAL d2 = 0.;
            for (int k = 0; k < block.Size(seq); k++) {
                const REAL d = x.GetVal(pos + k, 0) - (temRef ? ref.GetVal(pos + k, 0) : 0.);
                d2 += d * d;
            }
            m2 = std::max(m2, d2);
        }
    }
    return std::sqrt(m2);
}

template <class TMat>
void UnsatAnalysis<TMat>::AcceptSolution()
{
    // with fUpdateMem on, the residual assembly writes in each integration point the state of the loaded solution
    // (stress, plastic strain, ...); afterwards the material goes back to only reading the memory (as in
    // TPZPoroElastoPlasticUPAnalysis)
    TMat *mat = fModel.Material();
    mat->SetUpdateMem(true);
    fWork.residuos++;
    AssembleResidual();
    mat->SetUpdateMem(false);
}

// Plastic indicator of each element: the largest sqrt(J2) of the plastic strain among its integration points.
// J2 is the second invariant of the deviatoric part, J2 = (1/2) e:e; sqrt(J2) is a measure of the plastic distortion,
// and is large where the soil yielded (the failure surface at collapse)
template <class TMat>
std::vector<REAL> UnsatAnalysis<TMat>::PlasticIndicator()
{
    TPZMultiphysicsCompMesh *cmesh = fModel.CompMesh();
    TMat *mat = fModel.Material();
    std::vector<REAL> ind(cmesh->Reference()->NElements(), 0.);
    for (TPZCompEl *cel : cmesh->ElementVec()) {
        if (!cel || !cel->Reference() || cel->Reference()->MaterialId() != mat->Id()) continue;
        TPZManVector<int64_t> mem;
        cel->GetMemoryIndices(mem); // one memory item per integration point of the element
        REAL &v = ind[cel->Reference()->Index()];
        for (int64_t im : mem) {
            if (im < 0) continue;
            TPZTensor<REAL> ep = mat->MemItem(im).m_elastoplastic_state.m_eps_p;
            // the memory stores the engineering shear (gamma = 2 eps); J2 is of the tensor: half of it (as in the
            // Common)
            ep.XY() *= 0.5;
            ep.XZ() *= 0.5;
            ep.YZ() *= 0.5;
            v = std::max(v, std::sqrt(std::max<REAL>(ep.J2(), 0.)));
        }
    }
    return ind;
}

// A single VTK, <nome>.vtk, with the domain elements as they are (triangles: VTK type 5) and:
//  - at the nodes: the requested fields, by the names of the material, evaluated at the vertices of each element;
//  - at the cells: the plastic indicator (sqrtJ2_eps_p) and the order of u (ordem_u).
// It does not use the TPZVTKGraphMesh of neopz: it writes each triangle as a quadrilateral with the last vertex
// repeated (a, b, c, c), and ParaView ("Surface With Edges") hides the diagonal a-c of the quadrilateral, which here
// is a side of the triangle: each triangle appeared with only two sides. Only the computational elements enter (the
// leaves): in a mesh refined with Divide, the parents do not appear on top of the children
template <class TMat>
void UnsatAnalysis<TMat>::PostProcess(const std::string &nome, const TPZVec<std::string> &scalars,
                                      const TPZVec<std::string> &vectors)
{
    TPZMultiphysicsCompMesh *cmesh = fModel.CompMesh();
    TPZGeoMesh *gmesh = fModel.GeoMesh();
    TMat *mat = fModel.Material();
    const int64_t nnos = gmesh->NNodes();

    // domain elements
    std::vector<TPZCompEl *> els;
    for (TPZCompEl *cel : cmesh->ElementVec())
        if (cel && cel->Reference() && cel->Reference()->MaterialId() == mat->Id()) els.push_back(cel);

    // requested variables: index in the material and number of components in the file (VTK vector: always 3)
    struct Var {
        std::string nome;
        int indice, ncomp;
        std::vector<STATE> valor; // per node: valor[no * ncomp + c]
    };
    std::vector<Var> vars;
    auto adiciona = [&](const std::string &n, int ncomp) {
        const int iv = mat->VariableIndex(n);
        if (iv < 0) {
            std::cerr << "UnsatAnalysis::PostProcess: o material nao conhece a variavel " << n << std::endl;
            return;
        }
        vars.push_back({n, iv, ncomp, std::vector<STATE>(nnos * ncomp, 0.)});
    };
    for (const std::string &n : scalars) adiciona(n, 1);
    for (const std::string &n : vectors) adiciona(n, 3);

    // fields at the vertices: Solution(qsi) of the multiphysics element, with qsi the vertex in the reference element.
    // u and p are continuous, so any element that has the node gives the same value
    for (TPZCompEl *cel : els) {
        TPZGeoEl *gel = cel->Reference();
        for (int i = 0; i < gel->NCornerNodes(); i++) {
            TPZManVector<REAL, 3> qsi(gel->Dimension(), 0.);
            gel->CenterPoint(i, qsi);
            const int64_t no = gel->NodeIndex(i);
            for (Var &v : vars) {
                TPZManVector<STATE, 9> sol;
                cel->Solution(qsi, v.indice, sol);
                for (int c = 0; c < v.ncomp && c < sol.size(); c++) v.valor[no * v.ncomp + c] = sol[c];
            }
        }
    }

    // plastic indicator and order of u of each element
    const std::vector<REAL> ind = PlasticIndicator();
    auto ordemU = [](TPZCompEl *cel) {
        auto *mf = dynamic_cast<TPZMultiphysicsElement *>(cel);
        auto *sp = mf ? dynamic_cast<TPZInterpolationSpace *>(mf->Element(0)) : nullptr;
        return sp ? sp->MaxOrder() : 0;
    };

    // file
    std::ofstream out(nome + ".vtk");
    out << "# vtk DataFile Version 3.0\n" << nome << "\nASCII\nDATASET UNSTRUCTURED_GRID\n";
    out << "POINTS " << nnos << " double\n";
    for (int64_t i = 0; i < nnos; i++) {
        TPZManVector<REAL, 3> x(3, 0.);
        gmesh->NodeVec()[i].GetCoordinates(x);
        out << x[0] << " " << x[1] << " " << x[2] << "\n";
    }
    int64_t tamanho = 0;
    for (TPZCompEl *cel : els) tamanho += 1 + cel->Reference()->NCornerNodes();
    out << "CELLS " << els.size() << " " << tamanho << "\n";
    for (TPZCompEl *cel : els) {
        TPZGeoEl *gel = cel->Reference();
        out << gel->NCornerNodes();
        for (int i = 0; i < gel->NCornerNodes(); i++) out << " " << gel->NodeIndex(i);
        out << "\n";
    }
    out << "CELL_TYPES " << els.size() << "\n";
    for (TPZCompEl *cel : els) out << TPZVTKGeoMesh::GetVTK_ElType(cel->Reference()) << "\n";
    out << "CELL_DATA " << els.size() << "\nSCALARS sqrtJ2_eps_p double 1\nLOOKUP_TABLE default\n";
    for (TPZCompEl *cel : els) out << ind[cel->Reference()->Index()] << "\n";
    out << "SCALARS ordem_u int 1\nLOOKUP_TABLE default\n";
    for (TPZCompEl *cel : els) out << ordemU(cel) << "\n";
    if (!vars.empty()) out << "POINT_DATA " << nnos << "\n";
    for (const Var &v : vars) {
        if (v.ncomp == 1) out << "SCALARS " << v.nome << " double 1\nLOOKUP_TABLE default\n";
        else out << "VECTORS " << v.nome << " double\n";
        for (int64_t i = 0; i < nnos; i++) {
            for (int c = 0; c < v.ncomp; c++) out << (c ? " " : "") << v.valor[i * v.ncomp + c];
            out << "\n";
        }
    }
}

// ---- accepted materials: the same ones as at the end of UnsatModel.cpp
#include "Plasticity/TPZPlasticStepPV.h"
#include "Plasticity/TPZYCMohrCoulombPV.h"
using TMC = TPZPlasticStepVoigt<TPZYCMohrCoulombPV2, TPZElasticResponse>;
template class UnsatAnalysis<TPZMatPoroElastoPlasticUP<TMC, TPZElastoPlasticMem>>;                           // u-p, Mohr-Coulomb
template class UnsatAnalysis<TPZMatPoroElastoPlasticUP<TPZPlasticStepModifiedCamClay, TPZElastoPlasticMem>>; // u-p, Cam Clay
template class UnsatAnalysis<TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>>; // u-p_w-p_a, Mohr-Coulomb
// the same with the hp integration rule (HPMaterial.h)
template class UnsatAnalysis<HPMaterial<TPZMatPoroElastoPlasticUP<TMC, TPZElastoPlasticMem>>>;
template class UnsatAnalysis<HPMaterial<TPZMatPoroElastoPlasticUP<TPZPlasticStepModifiedCamClay, TPZElastoPlasticMem>>>;
template class UnsatAnalysis<HPMaterial<TPZMatUnsaturatedUPwPa<TMC, TPZUnsaturatedMem>>>;
// u-p_w-p_a with the PV Mohr-Coulomb, which accepts dilatancy psi != phi (PV2 is associated only): Projects/Cho2016
template class UnsatAnalysis<HPMaterial<TPZMatUnsaturatedUPwPa<TPZPlasticStepPV<TPZYCMohrCoulombPV, TPZElasticResponse>, TPZUnsaturatedMem>>>;
