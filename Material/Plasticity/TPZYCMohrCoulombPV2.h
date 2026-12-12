/**
 * @file TPZYCMohrCoulombPV2.h
 * @brief Mohr-Coulomb yield criterion in principal stresses, with the closed-form return mapping onto the main plane,
 * the corners and the apex (associated flow, psi = phi).
 */

/*
 *  FEMPZ
 *
 *  Created by Nathan Shauer on 5/4/13.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */

#ifndef TPZYCMOHRCOULOMBPV2_H
#define TPZYCMOHRCOULOMBPV2_H

#include "pzlog.h"
#include "TPZTensor.h"
#include "pzvec_extras.h"
#include "TPZPlasticState.h"
#include "TPZElasticResponse.h"
#include "TPZPlasticCriterion.h"

#ifdef PZ_LOG
static TPZLogger loggerMohrCoulombPV2("pz.plasticity.mohrcoulombpv");
#endif

/**
 * @brief Mohr-Coulomb yield criterion in principal stresses (sector s1 >= s2 >= s3) with the closed-form return mapping
 * of the paper (associated flow only, psi = phi).
 */
class TPZYCMohrCoulombPV2 : public TPZPlasticCriterion {
public:

    /** @brief Number of yield planes */
    enum {
        NYield = 3
    };

private:

    /** @brief Friction angle phi (radians) */
    REAL fPhi;
    /** @brief Dilation angle psi (radians) */
    REAL fPsi;
    /** @brief Cohesion c */
    REAL fc;
    /** @brief Elastic response used by the return mapping */
    TPZElasticResponse fER;

protected:
    /** @brief Hardening variable (stored and copied, not otherwise used by this criterion) */
    REAL fEpsPlasticBar;

public:



    /** @brief Default constructor: phi = psi = c = 0 */
    TPZYCMohrCoulombPV2();

    /**
     * @brief Constructor from the strength parameters and the elastic response
     * @param Phi friction angle
     * @param Psi dilation angle
     * @param c cohesion
     * @param ER elastic response
     */
    TPZYCMohrCoulombPV2(REAL Phi, REAL Psi, REAL c, TPZElasticResponse &ER);

    /** @brief Copy constructor */
    TPZYCMohrCoulombPV2(const TPZYCMohrCoulombPV2 &cp);

    /**
     * @brief Sets the strength parameters and the elastic response
     * @param Phi friction angle
     * @param Psi dilation angle
     * @param c cohesion
     * @param ER elastic response
     */
    void SetUp(REAL Phi, REAL Psi, REAL c, TPZElasticResponse &ER) {
        fPhi = Phi;
        fPsi = Psi;
        fc = c;
        fER = ER;
    }

    /**
     * @brief Sets the elastic response
     * @param ER elastic response
     */
    void SetElasticResponse(const TPZElasticResponse &ER) { fER = ER; }

    /** @brief Cohesion c */
    STATE Cohesion() const { return fc; }
    /** @brief Friction angle phi */
    STATE Phi() const { return fPhi; }
    /** @brief Assignment operator */
    TPZYCMohrCoulombPV2 & operator=(const TPZYCMohrCoulombPV2 &cp);

    /** @brief Unique class identifier */
    virtual int ClassId() const override;

    /** @brief Reads the object from a stream */
    void Read(TPZStream& buf, void* context) override;

    /** @brief Writes the object to a stream */
    void Write(TPZStream& buf, int withclassid) const override;
    /**
     * @brief Planes Phi1(s1,s3), Phi2(s2,s3), Phi6(s1,s2) of the ordered sector s1>=s2>=s3 (paper Eq. 44, 45, 49)
     * @param sigma principal stresses
     * @param kprev hardening variable of the previous state
     * @param yield values of the three yield planes
     */
    virtual void YieldFunction(const TPZVec<STATE> &sigma, STATE kprev, TPZVec<STATE> &yield) const override;

    /** @brief Number of yield planes (3) */
    virtual int GetNYield() const override;

    /**
     * @brief Point properties fmatprop = {c, phi, ...} (if present) replace the parameters of this object (psi = phi)
     * @param state plastic state carrying the point properties
     */
    virtual void SetLocalMatState ( TPZPlasticState<REAL> & state )override;

    /**
     * @brief Point properties of this object as a plastic state, fmatprop = {c, phi, psi}
     * @return plastic state with the properties
     */
    virtual TPZPlasticState<REAL> GetLocalMatState (  )override;

    /**
     * @brief Strength reduction of the current parameters: c/F, atan(tan(phi)/F), atan(tan(psi)/F).
     * Callers apply it to a fresh copy of the criterion, so it never compounds.
     * @param state plastic state (not used)
     * @param factor reduction factor F (must be positive)
     */
    virtual void ChangeLocalMatParameters( TPZPlasticState<REAL> & state ,REAL factor)override;


    /** @brief Prints phi, psi and c */
    virtual void Print(std::ostream &out) const override {
        out << "TPZYCMohrCoulombPV2\nPhi: " << fPhi << "\nPsi: " << fPsi << "\nc: " << fc << std::endl;
    }

    /**
     * @brief Flow direction (not implemented: stops the program)
     * @param stresstensor stress tensor
     * @return null tensor
     */
    TPZTensor<STATE> ComputeN(const TPZTensor<STATE> stresstensor)const;

    /**
     * @brief Derivative of the flow direction with respect to the stress (not implemented: stops the program)
     * @param sigma stress tensor
     * @return empty matrix
     */
    TPZFMatrix<STATE> GetNdSigma(const TPZTensor<STATE>& sigma) const;

    /**
     * @brief Tensor version of the projection (not implemented: stops the program; use the principal-value version)
     * @param sigmatr trial stress tensor
     * @param sigmaproj projected stress tensor
     * @param ER elastic response
     * @param havarn hardening variable of the previous state
     * @param havarn1 hardening variable of the new state
     * @param m_type type of the projection
     * @return 0
     */
    STATE ProjectSigma(const TPZTensor<STATE> & sigmatr,  TPZTensor<STATE> & sigmaproj, TPZElasticResponse &ER,STATE &havarn,STATE &havarn1, int & m_type);

    /**
     * @brief Return mapping in principal stresses: elastic (m_type 0, paper Eq. 56), main plane (1), right corner (2,
     * beta = 0), left corner (3, beta = pi/3) or tensile apex (-1); requires psi = phi
     * @param sigtr trial principal stresses
     * @param alphan hardening variable of the previous state
     * @param dlambda plastic multipliers
     * @param sigpr projected principal stresses
     * @param epstr trial principal elastic strains (set by the corner and apex projections)
     * @param Grad3x3 derivative of the projected stresses with respect to the trial stresses
     * @param alphan1 hardening variable of the new state
     * @param m_type type of the projection
     * @return 0 when the point is elastic, otherwise the result of the projection that was accepted
     */
    STATE ProjectSigma(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1,int & m_type);

    /** @brief Derivative of the yield stress with respect to the hardening variable (zero: no hardening) */
    STATE DSigmaYDepsbar(STATE hardeningvar)  const { return  0;  }



    /**
     * @brief Return mapping onto the main plane
     * @param sigtr trial principal stresses
     * @param alphan hardening variable of the previous state
     * @param dlambda plastic multipliers
     * @param sigpr projected principal stresses
     * @param epstr trial principal elastic strains
     * @param Grad3x3 derivative of the projected stresses with respect to the trial stresses
     * @param alphan1 hardening variable of the new state
     * @return true if the projection is admissible
     */
    bool ComputeLambdaSigmaMainPlane(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1);

    /**
     * @brief Return mapping onto the left corner (beta = pi/3)
     * @param sigtr trial principal stresses
     * @param alphan hardening variable of the previous state
     * @param dlambda plastic multipliers
     * @param sigpr projected principal stresses
     * @param epstr trial principal elastic strains
     * @param Grad3x3 derivative of the projected stresses with respect to the trial stresses
     * @param alphan1 hardening variable of the new state
     * @return true if the projection is admissible
     */
    bool ComputeLambdaSigmaLeft(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1);

    /**
     * @brief Return mapping onto the right corner (beta = 0)
     * @param sigtr trial principal stresses
     * @param alphan hardening variable of the previous state
     * @param dlambda plastic multipliers
     * @param sigpr projected principal stresses
     * @param epstr trial principal elastic strains
     * @param Grad3x3 derivative of the projected stresses with respect to the trial stresses
     * @param alphan1 hardening variable of the new state
     * @return true if the projection is admissible
     */
    bool ComputeLambdaSigmaRigth(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1);

    /**
     * @brief Return mapping onto the tensile apex, sigma_i = c cot(phi); the tangent is the null operator (paper Sect. 4.4)
     * @param sigtr trial principal stresses
     * @param alphan hardening variable of the previous state
     * @param dlambda plastic multipliers
     * @param sigpr projected principal stresses
     * @param epstr trial principal elastic strains
     * @param Grad3x3 derivative of the projected stresses with respect to the trial stresses
     * @param alphan1 hardening variable of the new state
     * @return true if the projection is admissible
     */
    bool ReturnMapApex(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1);


};


#endif //TPZYCMOHRCOULOMBPV_H
