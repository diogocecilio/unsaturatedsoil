/**
 * @file TPZMatPoroElastoPlasticUP.h
 * @brief Monolithic mixed u-p material for Biot consolidation with elastoplastic effective stress
 * (plane strain, axisymmetry and three dimensions with a single six-component Voigt operator).
 */

#ifndef TPZMATPOROELASTOPLASTICUP_H
#define TPZMATPOROELASTOPLASTICUP_H

#include "TPZMatBase.h"
#include "TPZMatCombinedSpaces.h"
#include "TPZMatWithMem.h"
#include "TPZMaterialDataT.h"
#include "TPZBndCondT.h"
#include "TPZElastoPlasticMem.h"
#include "TPZTensor.h"
#include "pzfmatrix.h"
#include <functional>
#include <atomic>

class TPZCompMesh;

/**
 * @ingroup matcombinedspaces
 * @brief Non-template interface of the u-p poro-elastoplastic materials, used by the incremental
 * driver TPZPoroElastoPlasticUPAnalysis (time step, load factor, boundary condition types and
 * failure of the local stress update).
 */
class TPZMatPoroElastoPlasticUPBase {
public:

    /** @brief Kinematic model of the strain-displacement operator, eq. (28) of the article */
    enum EKinematics {
        EPlaneStrain = 0,   ///< 2D plane strain (rows XZ, YZ and ZZ of B vanish)
        EAxisymmetric = 1,  ///< 2D axisymmetric, x = r and y = z; the ZZ row carries the hoop strain u_r/r
        EThreeDimensional = 2 ///< 3D
    };

    /**
     * @brief Boundary condition types of the u-p material
     *
     * The values of the boundary condition are given in Val2 (and the components in Val1 for the
     * directional condition). A forcing function of the boundary condition, if present, replaces Val2.
     *
     * The Dirichlet conditions are imposed by penalty (BigNumber) in Contribute. The driver
     * TPZPoroElastoPlasticUPAnalysis eliminates their equations by default (SetEliminateDirichlet) and
     * imposes the values directly on the solution; in that case the forcing functions of the Dirichlet
     * conditions are evaluated at the nodes.
     */
    enum EBCType {
        EDirichletU = 0,        ///< all displacement components prescribed: u = Val2[0..dim-1]
        ENeumannU = 1,          ///< traction t = lambda Val2[0..dim-1], scaled by the load factor lambda
        EDirichletP = 2,        ///< pore pressure prescribed: p = Val2[0] (drained boundary)
        EDirichletUDirectional = 3, ///< components d with Val1(d,d) != 0 prescribed: u_d = Val2[d]
        ENeumannUFixed = 4      ///< traction t = Val2[0..dim-1], not scaled by the load factor
    };

    /** @brief Default constructor */
    TPZMatPoroElastoPlasticUPBase() = default;

    /**
     * @brief Copy constructor (the failure counter is not copied)
     * @param cp object to be copied
     */
    TPZMatPoroElastoPlasticUPBase(const TPZMatPoroElastoPlasticUPBase &cp)
        : fKinematics(cp.fKinematics), fTimeStep(cp.fTimeStep), fLoadFactor(cp.fLoadFactor),
          fExternalOnly(cp.fExternalOnly), fBig(cp.fBig), fNFailed(0) {}

    /** @brief Destructor */
    virtual ~TPZMatPoroElastoPlasticUPBase() = default;

    /**
     * @brief Sets the time step \f$\Delta t\f$ of the current step (0: undrained step, no flow)
     * @param dt time step
     */
    void SetTimeStep(REAL dt) { fTimeStep = dt; }

    /** @brief Time step \f$\Delta t\f$ of the current step (0: undrained step, no flow) */
    REAL TimeStep() const { return fTimeStep; }

    /**
     * @brief Sets the load factor \f$\lambda\f$ of the boundary tractions of type ENeumannU
     * @param lambda load factor
     */
    void SetLoadFactor(REAL lambda) { fLoadFactor = lambda; }

    /** @brief Load factor \f$\lambda\f$ of the boundary tractions of type ENeumannU */
    REAL LoadFactor() const { return fLoadFactor; }

    /**
     * @brief When true, Contribute assembles only the external forces \f$f_b+\lambda f_t\f$ (body forces of
     * the material and tractions of the boundary conditions), used for the normalization of the residual
     * @param flag true to assemble only the external forces
     */
    void SetAssembleExternalForcesOnly(bool flag) { fExternalOnly = flag; }

    /** @brief True if Contribute assembles only the external forces (see SetAssembleExternalForcesOnly) */
    bool AssembleExternalForcesOnly() const { return fExternalOnly; }

    /** @brief Number of integration points whose local projection failed since the last reset */
    int NFailedProjections() const { return fNFailed.load(); }

    /** @brief Sets the counter of failed local projections to zero */
    void ResetFailedProjections() { fNFailed = 0; }

    /**
     * @brief Sets the penalty number of the Dirichlet conditions (used when their equations are not eliminated)
     * @param big penalty number
     */
    void SetBigNumber(REAL big) { fBig = big; }

    /** @brief Penalty number of the Dirichlet conditions (used when their equations are not eliminated) */
    REAL BigNumber() const { return fBig; }

    /** @brief Kinematic model */
    EKinematics Kinematics() const { return fKinematics; }

    /** @brief Spatial dimension of the displacement field (2 or 3) */
    int DimensionU() const { return fKinematics == EThreeDimensional ? 3 : 2; }

    /**
     * @brief True if the boundary condition type prescribes displacement components
     * @param bctype boundary condition type (EBCType)
     */
    static bool IsDirichletU(int bctype) { return bctype == EDirichletU || bctype == EDirichletUDirectional; }

    /**
     * @brief True if the boundary condition type prescribes the pore pressure
     * @param bctype boundary condition type (EBCType)
     */
    static bool IsDirichletP(int bctype) { return bctype == EDirichletP; }

    /** @brief Material id of the domain material (the TPZMaterial id) */
    virtual int MaterialId() const = 0;

protected:
    /** @brief Kinematic model */
    EKinematics fKinematics = EPlaneStrain;
    /** @brief Time step of the current step */
    REAL fTimeStep = 0.;
    /** @brief Load factor of the tractions of type ENeumannU */
    REAL fLoadFactor = 1.;
    /** @brief When true, only the external forces are assembled */
    bool fExternalOnly = false;
    /** @brief Penalty number of the Dirichlet conditions */
    REAL fBig = 1.e12;
    /** @brief Number of integration points whose local projection failed */
    std::atomic<int> fNFailed{0};
};

/**
 * @ingroup matcombinedspaces
 * @brief Coupled u-p material of Sect. 5 of the article (Biot consolidation, monolithic Newton).
 *
 * Unknowns: displacement \f$u\f$ (datavec[0], H1, quadratic) and pore pressure \f$p_w\f$ (datavec[1], H1,
 * linear), positive in compression. The total stress is \f$\sigma=\sigma'-\alpha_B p_w I\f$ (tension
 * positive). The material assembles the residuals of the backward-Euler step (26)
 * \f[ R_u = F_{int}(U) - QP - f_b - \lambda f_t, \qquad
 *     R_p = Q^T(U-U_n) + S(P-P_n) + \Delta t\,(HP - f_g), \f]
 * and the monolithic tangent (27)
 * \f[ \begin{bmatrix} K_T & -Q\\ Q^T & S+\Delta t H\end{bmatrix}, \qquad
 *     K_T=\int B^T\mathbb{D}B\,d\Omega, \f]
 * with \f$Q=\int\alpha_B B^T m N_p\f$, \f$S=\int M_B^{-1}N_p^TN_p\f$, \f$H=\int k\nabla N_p^T\nabla N_p\f$,
 * \f$f_g=\int k\nabla N_p^T\rho_w g\f$ and \f$f_b=\int N_u^Tb\f$. As usual in NeoPZ the element vector is
 * ef = -R and the element matrix is the tangent, so that the analysis solves ek du = ef.
 *
 * The strain-displacement operator has six rows in the Voigt order of TPZTensor (XX, XY, XZ, YY, YZ, ZZ)
 * with engineering shear strains for plane strain, axisymmetry and 3D, eq. (28); in axisymmetry
 * \f$d\Omega\f$ is multiplied by \f$2\pi r\f$.
 *
 * The mesh solution holds the TOTAL displacement and pore pressure. The memory of each integration point
 * (TMEM, by default TPZElastoPlasticMem) holds the state of the last converged step:
 *  - m_sigma: effective stress \f$\sigma'_n\f$;
 *  - m_elastoplastic_state.m_eps_t: total strain \f$\varepsilon_n\f$ (engineering shear components);
 *  - m_elastoplastic_state.m_hardening: preconsolidation pressure \f$p_{c,n}\f$;
 *  - m_elastoplastic_state.fmatprop[0]: specific volume \f$v_0\f$;
 *  - m_elastoplastic_state.m_m_type: 0 elastic, 1 subcritical plastic, 2 supercritical plastic;
 *  - m_elastoplastic_state.fpressure: pore pressure \f$p_{w,n}\f$ at the point.
 * The memory is updated only when TPZMatWithMem::fUpdateMem is set (after convergence of the step).
 * With the Mohr-Coulomb step TPZPlasticStepVoigt<TPZYCMohrCoulombPV2> the update is in total strain,
 * \f$\sigma' = \mathbb{D}^e(\varepsilon-\varepsilon^p)\f$ + plastic correction: m_sigma is an output only (an initial
 * effective stress set by InitializeMemory is turned into the eigenstrain m_eps_p), m_hardening is the
 * accumulated plastic multiplier, fmatprop holds optional point properties (c, phi, psi) and m_m_type is
 * 0 elastic, 1 main plane, 2/3 edges, -1 apex; the outputs PreconsolidationPressure, PlasticType and
 * SpecificVolume then report these raw values.
 *
 * @tparam T plastic step with the interface of TPZPlasticStepModifiedCamClay: ApplyStrainComputeSigma
 * receives the converged stress in @c sigma and returns the tangent with respect to engineering strains;
 * LastProjectionFailed() reports a failure of the local projection.
 * @tparam TMEM memory type (TPZElastoPlasticMem)
 */
template <class T, class TMEM = TPZElastoPlasticMem>
class TPZMatPoroElastoPlasticUP : public TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>, TPZMatWithMem<TMEM>>,
                                  public TPZMatPoroElastoPlasticUPBase {
    using TBase = TPZMatBase<STATE, TPZMatCombinedSpacesT<STATE>, TPZMatWithMem<TMEM>>;

public:

    /**
     * @brief Post-processing variables (names accepted by VariableIndex in parentheses)
     *
     * Displacement and pore pressure are interpolated from the solution (datavec). The other variables are
     * read from the memory item of the integration point, datavec[0].intGlobPtIndex, i.e. they hold the
     * state of the last converged step; they are defined only at the integration points (at any other
     * point, intGlobPtIndex < 0, they are zero, as in TPZMatElastoPlastic). They are meant to be projected
     * on a post-processing mesh with TPZPostProcAnalysis (or written at the points, see the examples of the
     * article). Signs: stresses and strains are positive in tension, as in the memory; p' and q follow
     * the soil mechanics convention of the article (p' > 0 in compression).
     */
    enum ESolutionVar {
        EDisplacement = 1,  ///< displacement vector ("Displacement")
        EPorePressure = 2,  ///< pore pressure ("PorePressure" or "Pressure")
        EDisplacementX = 3, ///< ("DisplacementX")
        EDisplacementY = 4, ///< ("DisplacementY")
        EDisplacementZ = 5, ///< ("DisplacementZ")
        EMeanEffectiveStress = 6,       ///< \f$p'=-\mathrm{tr}\,\sigma'/3\f$ ("MeanEffectiveStress")
        EDeviatoricStress = 7,          ///< \f$q=\sqrt{3J_2}\f$ of the effective stress ("DeviatoricStress")
        EEffectiveStressXX = 8,         ///< \f$\sigma'_{xx}\f$ ("EffectiveStressXX")
        EEffectiveStressYY = 9,         ///< \f$\sigma'_{yy}\f$ ("EffectiveStressYY")
        EEffectiveStressZZ = 10,        ///< \f$\sigma'_{zz}\f$, hoop stress in axisymmetry ("EffectiveStressZZ")
        EEffectiveStressXY = 11,        ///< \f$\sigma'_{xy}\f$ ("EffectiveStressXY")
        EEffectiveStressXZ = 12,        ///< \f$\sigma'_{xz}\f$ ("EffectiveStressXZ")
        EEffectiveStressYZ = 13,        ///< \f$\sigma'_{yz}\f$ ("EffectiveStressYZ")
        /// principal effective stresses \f$\sigma'_1\ge\sigma'_2\ge\sigma'_3\f$ (vector, "PrincipalEffectiveStress")
        EPrincipalEffectiveStress = 14,
        EPreconsolidationPressure = 15, ///< \f$p'_c\f$, m_elastoplastic_state.m_hardening ("PreconsolidationPressure")
        /// 0 elastic, 1 subcritical, 2 supercritical plastic response of the last step ("PlasticType")
        EPlasticType = 16,
        /// \f$\mathrm{tr}\,\varepsilon\f$ of the total strain (negative in compression, "VolumetricStrain")
        EVolumetricStrain = 17,
        ESpecificVolume = 18,           ///< specific volume \f$v_0\f$ of the porous law, fmatprop[0] ("SpecificVolume")
        /// total stress \f$\sigma_{xx}=\sigma'_{xx}-\alpha_Bp_w\f$, \f$p_w\f$ of the memory ("TotalStressXX")
        ETotalStressXX = 19,
        ETotalStressYY = 20,            ///< ("TotalStressYY")
        ETotalStressZZ = 21,            ///< ("TotalStressZZ")
        ETotalStressXY = 22,            ///< ("TotalStressXY")
        ETotalStressXZ = 23,            ///< ("TotalStressXZ")
        ETotalStressYZ = 24,            ///< ("TotalStressYZ")
        EEffectiveStress = 25,          ///< effective stress tensor, 9 components by rows ("EffectiveStress")
        /// total stress tensor \f$\sigma'-\alpha_Bp_wI\f$, 9 components by rows ("TotalStress")
        ETotalStress = 26
    };

    /** @brief Default constructor (plane strain, id 0) */
    TPZMatPoroElastoPlasticUP();

    /**
     * @brief Constructor
     * @param id material id
     * @param kinematics plane strain, axisymmetric or 3D
     */
    TPZMatPoroElastoPlasticUP(int id, EKinematics kinematics);

    /**
     * @brief Copy constructor (the memory is copied, as in TPZMatWithMem)
     * @param cp object to be copied
     */
    TPZMatPoroElastoPlasticUP(const TPZMatPoroElastoPlasticUP &cp);

    /** @brief Destructor */
    virtual ~TPZMatPoroElastoPlasticUP() = default;

    /** @name Set up */
    /** @{ */

    /**
     * @brief Sets the plastic model; it is also used to build the default memory item
     * @param model plastic model
     */
    void SetPlasticModel(const T &model);

    /** @brief Plastic model */
    T &PlasticModel() { return fPlasticity; }

    /** @brief Plastic model (const access) */
    const T &PlasticModel() const { return fPlasticity; }

    /**
     * @brief Biot coefficient and inverse of the Biot modulus
     * @param alpha Biot coefficient \f$\alpha_B\f$
     * @param invBiotModulus \f$1/M_B\f$ (0 for incompressible constituents; \f$n/K_f\f$ for incompressible grains)
     */
    void SetBiot(REAL alpha, REAL invBiotModulus) { fAlpha = alpha; fInvBiotModulus = invBiotModulus; }

    /**
     * @brief Sets the mobility k (hydraulic conductivity divided by the unit weight of water)
     * @param k mobility
     */
    void SetPermeability(REAL k) { fPermeability = k; }

    /**
     * @brief Sets the body force of the saturated soil b (force per unit volume)
     * @param b body force vector
     */
    void SetBodyForce(const TPZVec<REAL> &b);

    /**
     * @brief Sets the weight of the fluid per unit volume, \f$\rho_w g\f$ (vector)
     * @param rhowg fluid weight vector
     */
    void SetFluidWeight(const TPZVec<REAL> &rhowg);

    /**
     * @brief Order of the integration rule passed to the Gauss rules (3: 2x2 or 2x2x2 points (reduced),
     * 4: 3x3 or 3x3x3 points (full)); 0 uses the NeoPZ default
     *
     * The order defines the number of memory items of each element, so it must be set before the
     * multiphysics space is built (TPZMultiphysicsCompMesh::BuildMultiphysicsSpaceWithMemory).
     * @param order order of the integration rule
     */
    void SetIntegrationOrder(int order) {
        if (order != fIntegrationOrder && this->GetMemory() && this->GetMemory()->NElements() > 0) {
            std::cout << __PRETTY_FUNCTION__ << ": the integration order cannot change after the memory "
                      << "of the integration points was created" << std::endl;
            DebugStop();
        }
        fIntegrationOrder = order;
    }

    /** @brief Order of the integration rule (0: NeoPZ default) */
    int IntegrationOrder() const { return fIntegrationOrder; }

    /** @} */

    /** @brief Biot coefficient \f$\alpha_B\f$ */
    REAL Alpha() const { return fAlpha; }

    /** @brief Inverse of the Biot modulus \f$1/M_B\f$ */
    REAL InvBiotModulus() const { return fInvBiotModulus; }

    /** @brief Mobility k */
    REAL Permeability() const { return fPermeability; }

    /** @brief Material id of the domain material (the TPZMaterial id) */
    int MaterialId() const override { return this->Id(); }

    /** @name Access to the integration points */
    /** @{ */

    /**
     * @brief Calls f for every integration point of the elements of this material, with the element,
     * the index of the point, its physical coordinates, its parametric coordinates, the weight times
     * the determinant of the Jacobian (without the 2 pi r factor) and the memory item.
     * The integration rule is the same used by the multiphysics element in the assembly. Only the
     * multiphysics elements found directly in the mesh are visited (not the elements inside condensed
     * elements or submeshes).
     * @param mesh computational mesh
     * @param f function called at each integration point
     */
    void ForEachIntegrationPoint(TPZCompMesh *mesh,
                                 const std::function<void(TPZCompEl *cel, int ip, const TPZVec<REAL> &x,
                                                          const TPZVec<REAL> &qsi, REAL weight, TMEM &mem)> &f);

    /**
     * @brief Initializes the memory of every integration point with init(x, mem), x physical coordinates.
     * The default memory item (built by SetPlasticModel) is copied first.
     * @param mesh computational mesh
     * @param init function that sets the memory item from the physical coordinates of the point
     */
    void InitializeMemory(TPZCompMesh *mesh, const std::function<void(const TPZVec<REAL> &x, TMEM &mem)> &init);
    /** @} */

    /** @name TPZMaterial interface */
    /** @{ */
    /** @brief Spatial dimension of the displacement field */
    int Dimension() const override { return DimensionU(); }

    /** @brief Number of state variables (the dimension of the displacement) */
    int NStateVariables() const override { return DimensionU(); }

    /** @brief Order of the integration rule (see SetIntegrationOrder) */
    int IntegrationRuleOrder(const TPZVec<int> &elPMaxOrder) const override;

    /** @brief Fills the data requirements of the domain element */
    void FillDataRequirements(TPZVec<TPZMaterialDataT<STATE>> &datavec) const override;

    /** @brief Fills the data requirements of the boundary elements */
    void FillBoundaryConditionDataRequirements(int type, TPZVec<TPZMaterialDataT<STATE>> &datavec) const override;

    /** @brief Contribution of the domain to the element matrix (tangent) and vector (-residual) */
    void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek,
                    TPZFMatrix<STATE> &ef) override;

    /** @brief Contribution of the domain to the element vector (-residual) only */
    void Contribute(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ef) override;

    /** @brief Contribution of a boundary condition to the element matrix and vector */
    void ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ek,
                      TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc) override;

    /** @brief Contribution of a boundary condition to the element vector only */
    void ContributeBC(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> &ef,
                      TPZBndCondT<STATE> &bc) override;

    /**
     * @brief Index of a post-processing variable (see ESolutionVar)
     * @param name name of the variable
     * @return index of the variable
     */
    int VariableIndex(const std::string &name) const override;

    /**
     * @brief Number of components of a post-processing variable: 3 for vectors, 9 for tensors, 1 otherwise
     * @param var variable index
     * @return number of components
     */
    int NSolutionVariables(int var) const override;

    /**
     * @brief Value of a post-processing variable (see ESolutionVar); the variables of the integration
     * points are read from the memory item datavec[0].intGlobPtIndex and are zero if it is negative
     * @param datavec data of the displacement and pressure spaces
     * @param var variable index
     * @param[out] sol value of the variable
     */
    void Solution(const TPZVec<TPZMaterialDataT<STATE>> &datavec, int var, TPZVec<STATE> &sol) override;

    /** @brief Creates a copy of this material */
    TPZMaterial *NewMaterial() const override;

    /** @brief Name of the material */
    std::string Name() const override { return "TPZMatPoroElastoPlasticUP"; }

    /** @brief Prints the material data */
    void Print(std::ostream &out = std::cout) const override;

    /** @brief Class identifier */
    int ClassId() const override;

    /** @brief Writes the material to a stream */
    void Write(TPZStream &buf, int withclassid) const override;

    /** @brief Reads the material from a stream */
    void Read(TPZStream &buf, void *context) override;
    /** @} */

    /**
     * @brief Six-row strain-displacement operator (28) at a point, engineering shear strains
     * @param phi shape functions of the displacement (n x 1)
     * @param gradphi global gradients of the shape functions (dim x n)
     * @param x physical coordinates (radius x[0] in axisymmetry)
     * @param[out] B 6 x (dim n) matrix
     */
    void ComputeB(const TPZFMatrix<REAL> &phi, const TPZFMatrix<REAL> &gradphi, const TPZVec<REAL> &x,
                  TPZFMatrix<REAL> &B) const;

protected:
    /**
     * @brief Contribution with or without the tangent
     * @param datavec data of the displacement and pressure spaces
     * @param weight integration weight
     * @param ek element matrix, or null to assemble only the vector
     * @param ef element vector
     */
    void ContributeInternal(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> *ek,
                            TPZFMatrix<STATE> &ef);

    /**
     * @brief Boundary contribution with or without the tangent
     * @param datavec data of the displacement and pressure spaces
     * @param weight integration weight
     * @param ek element matrix, or null to assemble only the vector
     * @param ef element vector
     * @param bc boundary condition
     */
    void ContributeBCInternal(const TPZVec<TPZMaterialDataT<STATE>> &datavec, REAL weight, TPZFMatrix<STATE> *ek,
                              TPZFMatrix<STATE> &ef, TPZBndCondT<STATE> &bc);

    /**
     * @brief Global gradients (dim x n) of shape functions given in the axes of the element
     * @param data material data of the space
     * @param[out] grad global gradients
     */
    void GlobalGradients(const TPZMaterialDataT<STATE> &data, TPZFMatrix<REAL> &grad) const;

    /** @brief Plastic model used to build the stress update at each point */
    T fPlasticity;
    /** @brief Biot coefficient */
    REAL fAlpha = 1.;
    /** @brief Inverse of the Biot modulus */
    REAL fInvBiotModulus = 0.;
    /** @brief Mobility k */
    REAL fPermeability = 0.;
    /** @brief Body force of the saturated soil */
    TPZManVector<REAL, 3> fBodyForce;
    /** @brief Weight of the fluid per unit volume */
    TPZManVector<REAL, 3> fFluidWeight;
    /** @brief Order of the integration rule (0: NeoPZ default) */
    int fIntegrationOrder = 0;
};

#endif
