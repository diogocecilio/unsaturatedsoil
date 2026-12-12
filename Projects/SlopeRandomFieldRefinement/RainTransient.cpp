/**
 * @file RainTransient.cpp
 * @brief Implementation of the RainTransient class (rain transient of the unsaturated material, see RainTransient.h).
 */
#include "RainTransient.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>

RainTransient::RainTransient(TPZUnsatAnalysis &an, const RainData &r, REAL gammaw, const std::set<int> &laterais,
                             const std::set<int> &superficie, const std::map<int, REAL> &cargas, ERainModel modelo)
    : fAn(an), fRain(r), fGammaW(gammaw), fModel(modelo)
{
    if (modelo == ERainModel::EUncoupled)
        fFixed = an.AllDisplacements(TPZFMatrix<STATE>(an.NEq(), 1, 0.)); // rigid skeleton: all u = 0
    else
        fFixed = an.DisplacementConstraints(); // coupled: only the supports (u = 0 there)
    if (modelo != ERainModel::ECoupledActiveAir)
        for (const auto &[no, eq] : an.AirEq()) fFixed[eq] = 0.; // passive air
    for (int id : laterais) {                                    // lateral sides below the level: hydrostatic
        const auto h = cargas.find(id);
        for (const auto &[no, L] : an.BoundaryNodes(id)) {
            const REAL nivel = h != cargas.end() ? h->second : r.WaterLevel(an.Coord(no, 0)), y = an.Coord(no, 1);
            if (y <= nivel) fFixed[an.WaterEq().at(no)] = gammaw * (nivel - y);
        }
    }
    // rain per metre of surface (inclined on the face; or of the horizontal projection, vertical rain); a node between
    // two stretches adds the halves of the edges of both
    for (int id : superficie)
        for (const auto &[no, L] : an.BoundaryNodes(id, r.rainVertical)) fSurface[no] += L;
    if (modelo == ERainModel::ECoupledActiveAir) // active air: the atmosphere only at the surface
        for (const auto &[no, L] : fSurface) fFixed[an.AirEq().at(no)] = 0.;
}

bool RainTransient::InitialState()
{
    TPZFMatrix<STATE> x(fAn.NEq(), 1, 0.);
    for (const auto &[no, eq] : fAn.WaterEq())
        x(eq, 0) = std::max(fGammaW * (fRain.WaterLevel(fAn.Coord(no, 0)) - fAn.Coord(no, 1)), -fRain.suctionMax);
    fAn.X() = x;
    fAn.Restore();
    fAn.Accept(); // the memory keeps p_w of the previous step (the storage of the first step starts from it)
    fFace.clear();
    fTime = 0.;
    fSteps = fNewton = 0;
    fInfiltrado = 0.;
    if (fModel == ERainModel::EUncoupled) return true;
    // coupled: the geostatic state (the whole weight at once, with the initial pressures frozen and the supports of u),
    // accepted into the memory; then u = 0 with the effective stress kept. The memory keeps the initial pressures (those
    // of Accept)
    const TPZUnsatAnalysis::StepResult g = fAn.Solve(0., fAn.FrozenFixed(fAn.X()), {}, true);
    fNewton += g.iter;
    if (!g.conv) {
        char b[160];
        std::snprintf(b, sizeof b, "estado geostatico sem convergir (%d iteracoes, |r_u|/|peso| %.2e)", g.iter, g.eu);
        fFalha = b;
        fAn.Restore();
        return false;
    }
    fAn.Accept();
    fAn.ResetDisplacements();
    return true;
}

bool RainTransient::AdvanceTo(REAL t)
{
    const REAL alvo = t * 3600., dt0 = fRain.dt * 3600.;
    while (fTime < alvo - 1.e-6 * dt0) {
        const REAL dt = std::min(dt0, alvo - fTime);
        if (!Advance(dt)) return false;
    }
    return true;
}

bool RainTransient::Advance(REAL dt)
{
    const REAL fim = fRain.duration * 3600.;
    // mean rain in the step (a step that crosses the end of the rain receives only the part before it)
    const REAL q = fRain.Intensity() * std::max(REAL(0), std::min(fTime + dt, fim) - fTime) / dt;
    if (Step(dt, q)) {
        fTime += dt;
        fSteps++;
        return true;
    }
    if (!(fRain.dtMin > 0.) || 0.5 * dt < fRain.dtMin * 3600. * (1. - 1.e-9)) { // gives up the step
        if (!fTraceArq.empty() && !fTraceFeito) NewtonTrace();
        return false;
    }
    return Advance(0.5 * dt) && Advance(0.5 * dt);
}

bool RainTransient::SteadyState(REAL q, REAL dt0, REAL tol, REAL *mudanca)
{
    REAL dt = dt0 * 3600., dp = 1.e300;
    const REAL dtFim = 1.e4 * 3600., dtMax = 1.e8 * 3600.;
    fSteadySteps = 0;
    for (int k = 0; k < 200; k++) {
        const TPZFMatrix<STATE> antes = fAn.X();
        if (!Step(dt, q)) {
            dt *= 0.5;
            if (dt < 1.) break;
            continue;
        }
        fSteadySteps++;
        dp = 0.;
        for (const auto &[no, eq] : fAn.WaterEq()) dp = std::max(dp, std::abs(fAn.X().GetVal(eq, 0) - antes.GetVal(eq, 0)));
        if (dt >= dtFim && dp < tol) {
            fTime = 0.;
            fInfiltrado = 0.; // the infiltration counts from here, like the clock
            if (mudanca) *mudanca = dp;
            return true;
        }
        dt = std::min(2. * dt, dtMax);
    }
    fTime = 0.;
    fInfiltrado = 0.;
    if (mudanca) *mudanca = dp;
    return false;
}

bool RainTransient::Step(REAL dt, REAL q)
{
    const REAL tolP = 1.e-6, tolQ = 1.e-10;
    const REAL qFace = fFaceTol > 0. ? q * (1. + fFaceTol) : q; // the flow above which a face node goes back to flux
    std::set<int64_t> face = fFace; // trial: the face of the previous step and the nodes that already have p_w > 0
    for (const auto &[no, L] : fSurface)
        if (fAn.Nodal(fAn.X(), no, 1) > tolP) face.insert(no);
    for (int it = 0; it < 40; it++) {
        std::map<int64_t, REAL> fixed = fFixed, chuva;
        for (const auto &[no, L] : fSurface) {
            const int64_t eq = fAn.WaterEq().at(no);
            if (face.count(no)) fixed[eq] = 0.; // seepage face
            else chuva[eq] = q * L;             // nodal rain flow (m3/s per metre of thickness)
        }
        const TPZUnsatAnalysis::StepResult r = fAn.Solve(dt, fixed, chuva, false, fRain.lineSearch);
        fNewton += r.iter;
        if (!r.conv) {
            char b[160];
            std::snprintf(b, sizeof b, "Newton (dt %.5f h, %d iteracoes, |r_p| %.2e, %zu nos na face)", dt / 3600., r.iter,
                          r.normp, face.size());
            fFalha = b;
            if (!fTraceArq.empty()) { // newton_trace: the inputs of this Solve, to redo it if Advance gives up
                fFalhaNewton = true;
                fTraceDt = dt, fTraceQ = q;
                fTraceFixed = fixed, fTraceChuva = chuva, fTraceFace = face;
            }
            fAn.Restore();
            return false;
        }
        // checks the face: at a node with imposed p_w = 0, R_w / dt is the flow entering through it
        const TPZFMatrix<STATE> R = fAn.FullResidual();
        const TPZFMatrix<STATE> x = fAn.Mesh()->Solution();
        std::set<int64_t> nova = face;
        for (const auto &[no, L] : fSurface) {
            const int64_t eq = fAn.WaterEq().at(no);
            if (face.count(no)) {
                if (R.GetVal(eq, 0) / (dt * L) > qFace + tolQ) nova.erase(no); // would absorb more than the rain: goes back to flux
            } else if (x.GetVal(eq, 0) > tolP) {
                nova.insert(no); // p_w > 0 under the rain: the water ponds, the node goes to the face
            }
        }
        if (nova == face) {
            for (const auto &[no, L] : fSurface) // the water that entered through the surface in the step
                fInfiltrado += face.count(no) ? R.GetVal(fAn.WaterEq().at(no), 0) : q * L * dt;
            fAn.Accept();
            fFace = face;
            return true;
        }
        face = nova;
    }
    fFalha = "face de percolacao sem repetir em 40 tentativas (dt " + std::to_string(dt / 3600.) + " h, " +
             std::to_string(face.size()) + " nos)";
    fFalhaNewton = false;
    fAn.Restore();
    return false;
}

void RainTransient::SetNewtonTrace(const std::string &arq, REAL tolU, REAL tolP, int maxit, int maxitFrozen,
                                   const std::string &rotulo)
{
    fTraceArq = arq, fTraceRotulo = rotulo;
    fTraceTolU = tolU, fTraceTolP = tolP, fTraceMaxIt = maxit, fTraceMaxItFrozen = maxitFrozen;
    fTraceFeito = false;
}

void RainTransient::NewtonTrace()
{
    fTraceFeito = true;
    std::ofstream f(fTraceArq, std::ios::app);
    f << std::setprecision(10) << "# " << fTraceRotulo << (fTraceRotulo.empty() ? "" : ": ")
      << "o transiente parou em t = " << Time() << " h: " << fFalha << "\n";
    if (!fFalhaNewton) {
        f << "# a ultima falha foi da face de percolacao (o Newton convergiu): sem replay\n\n";
        return;
    }
    f << "# replay do ultimo Solve a partir do estado aceito (dt = " << fTraceDt / 3600. << " h, q = " << fTraceQ
      << " m/s, " << fTraceFace.size() << " nos na face, busca linear " << fRain.lineSearch << ", tol_p " << fTraceTolP
      << " kPa):\n";
    std::vector<TPZFMatrix<STATE>> xs; // the iterates maxit - 2, maxit - 1 and maxit (Solve leaves the last one in the mesh)
    for (int k = 2; k >= 0; k--) {
        const int maxit = std::max(1, fTraceMaxIt - k);
        fAn.SetTolerances(fTraceTolU, fTraceTolP, maxit, fTraceMaxItFrozen);
        const TPZUnsatAnalysis::StepResult r = fAn.Solve(fTraceDt, fTraceFixed, fTraceChuva, false, fRain.lineSearch);
        xs.push_back(fAn.Mesh()->Solution());
        f << "#   maxit " << maxit << ": conv " << r.conv << ", " << r.iter << " iteracoes, |r_p| " << r.normp << "\n";
    }
    fAn.SetTolerances(fTraceTolU, fTraceTolP, fTraceMaxIt, fTraceMaxItFrozen);
    fAn.Restore();
    // the 10 p_w equations with the largest change in the last iteration
    std::vector<std::pair<REAL, int64_t>> d; // |p_w(N) - p_w(N - 1)|, node
    for (const auto &[no, eq] : fAn.WaterEq()) d.push_back({std::abs(xs[2].GetVal(eq, 0) - xs[1].GetVal(eq, 0)), no});
    const size_t n = std::min<size_t>(10, d.size());
    std::partial_sort(d.begin(), d.begin() + n, d.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
    f << "no x y pw_N-2 pw_N-1 pw_N |pw_N-pw_N-1| |pw_N-pw_N-2| superficie face\n";
    for (size_t i = 0; i < n; i++) {
        const int64_t no = d[i].second, eq = fAn.WaterEq().at(no);
        const REAL a = xs[0].GetVal(eq, 0), b = xs[1].GetVal(eq, 0), c = xs[2].GetVal(eq, 0);
        f << no << " " << fAn.Coord(no, 0) << " " << fAn.Coord(no, 1) << " " << a << " " << b << " " << c << " "
          << std::abs(c - b) << " " << std::abs(c - a) << " " << fSurface.count(no) << " " << fTraceFace.count(no) << "\n";
    }
    f << "\n";
}

RainTransient::Snapshot RainTransient::Save() const
{
    Snapshot s;
    s.x = fAn.X();
    s.mem = fAn.SaveMemory();
    s.face = fFace;
    s.time = fTime, s.steps = fSteps, s.newton = fNewton, s.infiltrated = fInfiltrado;
    return s;
}

void RainTransient::Load(const Snapshot &s)
{
    fAn.X() = s.x;
    fAn.RestoreMemory(s.mem);
    fAn.Restore(); // the accepted solution in the mesh
    fFace = s.face;
    fTime = s.time, fSteps = s.steps, fNewton = s.newton, fInfiltrado = s.infiltrated;
}

std::pair<REAL, REAL> RainTransient::PressureRange() const
{
    REAL pmin = 1.e300, pmax = -1.e300;
    for (const auto &[no, eq] : fAn.WaterEq()) {
        const REAL p = fAn.X().GetVal(eq, 0);
        pmin = std::min(pmin, p), pmax = std::max(pmax, p);
    }
    return {pmin, pmax};
}

std::pair<REAL, REAL> RainTransient::AirPressureRange() const
{
    REAL pmin = 1.e300, pmax = -1.e300;
    for (const auto &[no, eq] : fAn.AirEq()) {
        const REAL p = fAn.X().GetVal(eq, 0);
        pmin = std::min(pmin, p), pmax = std::max(pmax, p);
    }
    return {pmin, pmax};
}

REAL RainTransient::MaxDisplacement() const
{
    REAL u = 0.;
    for (const auto &[no, eq] : fAn.DispEq())
        u = std::max(u, std::hypot(fAn.X().GetVal(eq, 0), fAn.X().GetVal(eq + 1, 0)));
    return u;
}

std::vector<REAL> RainTransient::NodalWaterPressure() const
{
    std::vector<REAL> pw(fAn.Mesh()->Reference()->NNodes(), 0.);
    for (const auto &[no, eq] : fAn.WaterEq()) pw[no] = fAn.X().GetVal(eq, 0);
    return pw;
}

std::vector<REAL> RainTransient::NodalAirPressure() const
{
    std::vector<REAL> pa(fAn.Mesh()->Reference()->NNodes(), 0.);
    for (const auto &[no, eq] : fAn.AirEq()) pa[no] = fAn.X().GetVal(eq, 0);
    return pa;
}
