/**
 * @file TPZYCMohrCoulombPV2.cpp
 * @brief Implementation of TPZYCMohrCoulombPV2 (see TPZYCMohrCoulombPV2.h).
 */
#include "TPZYCMohrCoulombPV2.h"

TPZYCMohrCoulombPV2::TPZYCMohrCoulombPV2() : fPhi(0.), fPsi(0.), fc(0.), fER(), fEpsPlasticBar(0.) {

}

TPZYCMohrCoulombPV2::TPZYCMohrCoulombPV2(REAL Phi, REAL Psi, REAL c, TPZElasticResponse &ER) : fPhi(Phi), fPsi(Psi), fc(c), fER(ER), fEpsPlasticBar(0.) {

}

TPZYCMohrCoulombPV2::TPZYCMohrCoulombPV2(const TPZYCMohrCoulombPV2 &cp)
{
    TPZYCMohrCoulombPV2::operator=(cp);
}

TPZYCMohrCoulombPV2 & TPZYCMohrCoulombPV2::operator=(const TPZYCMohrCoulombPV2 &cp) {
    fPhi = cp.fPhi;
    fPsi = cp.fPsi;
    fc = cp.fc;
    fEpsPlasticBar = cp.fEpsPlasticBar;
    fER = cp.fER;
    return *this;
}



int TPZYCMohrCoulombPV2::ClassId() const{
    return Hash("TPZYCMohrCoulombPV2");
}

void TPZYCMohrCoulombPV2::Read(TPZStream& buf, void* context) { //ok
    buf.Read(&fPhi);
    buf.Read(&fPsi);
    buf.Read(&fc);
    buf.Read(&fEpsPlasticBar);
    fER.Read(buf, context);
}

void TPZYCMohrCoulombPV2::Write(TPZStream& buf, int withclassid) const { //ok
    buf.Write(&fPhi);
    buf.Write(&fPsi);
    buf.Write(&fc);
    buf.Write(&fEpsPlasticBar);
    fER.Write(buf, withclassid);
}
void TPZYCMohrCoulombPV2::YieldFunction(const TPZVec<STATE> &sigma, STATE kprev, TPZVec<STATE> &yield) const
{
    const STATE sinphi = sin(fPhi), ccos = 2. * fc * cos(fPhi);
    yield.Resize(3);
    yield[0] = (sigma[0] - sigma[2]) + (sigma[0] + sigma[2]) * sinphi - ccos;
    yield[1] = (sigma[1] - sigma[2]) + (sigma[1] + sigma[2]) * sinphi - ccos;
    yield[2] = (sigma[0] - sigma[1]) + (sigma[0] + sigma[1]) * sinphi - ccos;
}

int TPZYCMohrCoulombPV2::GetNYield() const
{
    return 3;
}

void TPZYCMohrCoulombPV2::SetLocalMatState ( TPZPlasticState<REAL> & state )
{
    if (state.fmatprop.size() < 2) return;
    fc = state.fmatprop[0];
    fPhi = state.fmatprop[1];
    fPsi = state.fmatprop[1]; // associative method (psi = phi)
}

TPZPlasticState<REAL>  TPZYCMohrCoulombPV2::GetLocalMatState (  )
{
    TPZPlasticState<REAL> state;
    state.fmatprop = {fc, fPhi, fPsi};
    return state;
}

void  TPZYCMohrCoulombPV2::ChangeLocalMatParameters( TPZPlasticState<REAL> & state ,REAL factor)
{
    if (factor <= 0.) DebugStop();
    fc /= factor;
    fPhi = atan(tan(fPhi) / factor);
    fPsi = atan(tan(fPsi) / factor);
}

TPZTensor<STATE> TPZYCMohrCoulombPV2::ComputeN(const TPZTensor<STATE> stresstensor)const
{
    DebugStop(); // not implemented
    return TPZTensor<STATE>();
}

TPZFMatrix<STATE> TPZYCMohrCoulombPV2::GetNdSigma(const TPZTensor<STATE>& sigma) const
{
    DebugStop(); // not implemented
    return TPZFMatrix<STATE>();
}

bool TPZYCMohrCoulombPV2::ComputeLambdaSigmaMainPlane(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1)
{
    STATE G = fER.G();
    STATE K = fER.K();
    STATE s1=sigtr[0],s2=sigtr[1],s3=sigtr[2];
    STATE phi=fPhi;
    STATE c=fc;

    STATE cosphi=cos(phi);
    STATE sinphi=sin(phi);
    dlambda.Resize(1);
    dlambda[0]=(0.75*(s1 - 1.*s3 - 2.*c*cosphi + (s1 + s3)*sinphi))/(3.*G + (G + 3.*K)*pow(sinphi,2));

    sigpr={(2.*c*cosphi*(3.*G + (G + 3.*K)*sinphi) + (-1. + sinphi)*(-3.*G*(s1 + s3) + (G + 3.*K)*(s1 - 1.*s3)*sinphi))/(6.*G + 2.*(G + 3.*K)*pow(sinphi,2)),
        (6.*G*s2 + (2.*G - 3.*K)*(s1 - 1.*s3 - 2.*c*cosphi)*sinphi + (-3.*K*(s1 - 2.*s2 + s3) + 2.*G*(s1 + s2 + s3))*pow(sinphi,2))/
        (6.*G + 2.*(G + 3.*K)*pow(sinphi,2)),(2.*c*cosphi*(-3.*G + (G + 3.*K)*sinphi) - 1.*(1. + sinphi)*(-3.*G*(s1 + s3) + (G + 3.*K)*(s1 - 1.*s3)*sinphi))/
        (6.*G + 2.*(G + 3.*K)*pow(sinphi,2))};

    Grad3x3.Resize(3,3);
    Grad3x3(0,0)=((-1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(6.*G + 2.*(G + 3.*K)*pow(sinphi,2));
    Grad3x3(0,1)=0.;
    Grad3x3(0,2)=1/((-2.*sinphi)/(-1. + sinphi) + (6.*G)/(3.*G + (G + 3.*K)*sinphi));

    Grad3x3(1,0)=((2.*G - 3.*K)*sinphi*(1. + sinphi))/(6.*G + 2.*(G + 3.*K)*pow(sinphi,2));
    Grad3x3(1,1)=1.;
    Grad3x3(1,2)=((2.*G - 3.*K)*(-1. + sinphi)*sinphi)/(6.*G + 2.*(G + 3.*K)*pow(sinphi,2));

    Grad3x3(2,0)=1/(-2. + 2./(1. + sinphi) - (6.*G)/(-3.*G + (G + 3.*K)*sinphi));
    Grad3x3(2,1)=0.;
    Grad3x3(2,2)=((1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(6.*G + 2.*(G + 3.*K)*pow(sinphi,2));

    epstr={-0.16666666666666666*(-2*s1 + s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 - 2*s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 + s2 - 2*s3)/G + (s1 + s2 + s3)/(9.*K)};

    alphan1=alphan+ dlambda[0] * 2. * cosphi;
    STATE sp1=sigpr[0];
    STATE sp2=sigpr[1];
    STATE sp3=sigpr[2];

    if((sp1 > sp2 || IsZero(sp1 - sp2)) && (sp2 > sp3 || IsZero(sp2 - sp3))){
        return true;
    }else{
        return false;
    }
}


bool TPZYCMohrCoulombPV2::ComputeLambdaSigmaLeft(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1)
{
    STATE G = fER.G();
    STATE K = fER.K();
    STATE s1=sigtr[0],s2=sigtr[1],s3=sigtr[2];
    STATE phi=fPhi;
    STATE c=fc;

    STATE cosphi=cos(phi);
    STATE sinphi=sin(phi);
    dlambda.Resize(2);
    dlambda[0]=0.25*((s1 - 1.*s2)/(G + G*sinphi) + (3.*(s1 + s2 - 2.*s3 - 4.*c*cosphi + (s1 + s2 + 2.*s3)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)));

    dlambda[1]=0.25*((-1.*s1 + s2)/(G + G*sinphi) + (3.*(s1 + s2 - 2.*s3 - 4.*c*cosphi + (s1 + s2 + 2.*s3)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)));

    sigpr={(2.*c*cosphi*(3.*G - 1.*(G - 6.*K)*sinphi) + (-1. + sinphi)*(-3.*G*(s1 + s2 + s3) + (3.*K*(s1 + s2 - 2.*s3) + G*(s1 + s2 + s3))*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)),(2.*c*cosphi*(3.*G - 1.*(G - 6.*K)*sinphi) +
        (-1. + sinphi)*(-3.*G*(s1 + s2 + s3) + (3.*K*(s1 + s2 - 2.*s3) + G*(s1 + s2 + s3))*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)),(4.*c*G*cosphi*(-3. + sinphi) - 1.*(1. + sinphi)*(-3.*G*(s1 + s2 + s3) + (3.*K*(s1 + s2 - 2.*s3) + G*(s1 + s2 + s3))*sinphi) + 6.*c*K*sin(2.*phi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2))};


    Grad3x3(0,0)=((-1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(0,1)=((-1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(0,2)=((-1. + sinphi)*(-3.*G + (G - 6.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    Grad3x3(1,0)=((-1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(1,1)=((-1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(1,2)=((-1. + sinphi)*(-3.*G + (G - 6.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    Grad3x3(2,0)=(-1.*(1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(2,1)=(-1.*(1. + sinphi)*(-3.*G + (G + 3.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(2,2)=(-1.*(1. + sinphi)*(-3.*G + (G - 6.*K)*sinphi))/(9.*G - 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    epstr={-0.16666666666666666*(-2*s1 + s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 - 2*s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 + s2 - 2*s3)/G + (s1 + s2 + s3)/(9.*K)};
    alphan1 = alphan+(dlambda[0] + dlambda[1]) * 2. * cosphi;

    STATE sp1=sigpr[0];
    STATE sp2=sigpr[1];
    STATE sp3=sigpr[2];

    if((sp1 > sp2 || IsZero(sp1 - sp2)) && (sp2 > sp3 || IsZero(sp2 - sp3))){
        return true;
    }else{
        return false;
    }

}

bool TPZYCMohrCoulombPV2::ComputeLambdaSigmaRigth(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1)
{
    STATE G = fER.G();
    STATE K = fER.K();
    STATE s1=sigtr[0],s2=sigtr[1],s3=sigtr[2];
    STATE phi=fPhi;
    STATE c=fc;

    STATE cosphi=cos(phi);
    STATE sinphi=sin(phi);
    dlambda.Resize(2);
    dlambda[0]=0.25*((s2 - 1.*s3)/(G - 1.*G*sinphi) + (3.*(2.*s1 - 1.*s2 - 1.*s3 - 4.*c*cosphi + (2.*s1 + s2 + s3)*sinphi))/
    (9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)));

    dlambda[1]=0.25*((s2 - 1.*s3)/(G*(-1. + sinphi)) + (3.*(2.*s1 - 1.*s2 - 1.*s3 - 4.*c*cosphi + (2.*s1 + s2 + s3)*sinphi))/
    (9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)));

    sigpr={(4.*c*G*cosphi*(3. + sinphi) - 1.*(-1. + sinphi)*(3.*G*(s1 + s2 + s3) + (3.*K*(-2.*s1 + s2 + s3) + G*(s1 + s2 + s3))*sinphi) + 6.*c*K*sin(2.*phi))/
        (9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)),(-2.*c*G*cosphi*(3. + sinphi) +
        (1. + sinphi)*(3.*G*(s1 + s2 + s3) + (3.*K*(-2.*s1 + s2 + s3) + G*(s1 + s2 + s3))*sinphi) + 6.*c*K*sin(2.*phi))/
        (9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2)),(-2.*c*G*cosphi*(3. + sinphi) +
        (1. + sinphi)*(3.*G*(s1 + s2 + s3) + (3.*K*(-2.*s1 + s2 + s3) + G*(s1 + s2 + s3))*sinphi) + 6.*c*K*sin(2.*phi))/
        (9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2))};


    Grad3x3(0,0)=(-1.*(-1. + sinphi)*(3.*G + (G - 6.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(0,1)=(-1.*(-1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(0,2)=(-1.*(-1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    Grad3x3(1,0)=((1. + sinphi)*(3.*G + (G - 6.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(1,1)=((1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(1,2)=((1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    Grad3x3(2,0)=((1. + sinphi)*(3.*G + (G - 6.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(2,1)=((1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));
    Grad3x3(2,2)=((1. + sinphi)*(3.*G + (G + 3.*K)*sinphi))/(9.*G + 6.*G*sinphi + (G + 12.*K)*pow(sinphi,2));

    epstr={-0.16666666666666666*(-2*s1 + s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 - 2*s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 + s2 - 2*s3)/G + (s1 + s2 + s3)/(9.*K)};
    alphan1 = alphan+(dlambda[0] + dlambda[1]) * 2. * cosphi;

    STATE sp1=sigpr[0];
    STATE sp2=sigpr[1];
    STATE sp3=sigpr[2];

    if((sp1 > sp2 || IsZero(sp1 - sp2)) && (sp2 > sp3 || IsZero(sp2 - sp3))){
        return true;
    }else{
        return false;
    }

}

bool TPZYCMohrCoulombPV2::ReturnMapApex(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1)
{
    STATE c=fc;
    STATE phi=fPhi;
    STATE cotphi=1/tan(phi);
    STATE s1=sigtr[0],s2=sigtr[1],s3=sigtr[2];
    sigpr={c*cotphi,c*cotphi,c*cotphi};

    STATE G = fER.G();

    STATE K = fER.K();

    Grad3x3.Zero(); // paper Sect. 4.4: the apex tangent is the null operator

    epstr={-0.16666666666666666*(-2*s1 + s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 - 2*s2 + s3)/G + (s1 + s2 + s3)/(9.*K),-0.16666666666666666*(s1 + s2 - 2*s3)/G + (s1 + s2 + s3)/(9.*K)};
    alphan1=alphan;

    return true;
}


STATE TPZYCMohrCoulombPV2::ProjectSigma(const TPZTensor<STATE> & sigmatr,  TPZTensor<STATE> & sigmaproj, TPZElasticResponse &ER,STATE &havarn,STATE &havarn1,int & m_type)
{
    DebugStop(); // not implemented: use the principal-value version
    return 0.;
}
STATE TPZYCMohrCoulombPV2::ProjectSigma(TPZManVector<STATE,3> &sigtr,STATE &alphan,TPZManVector<STATE,2> &dlambda,TPZManVector<STATE,3> &sigpr,TPZManVector<STATE,3> &epstr,TPZFNMatrix<9> &Grad3x3,STATE &alphan1,int & m_type)
{
    STATE c=fc;
    STATE phi=fPhi;
    STATE sinphi=sin(phi);
    STATE cosphi=cos(phi);


    if (fabs(fPsi - fPhi) > 1.e-12) DebugStop(); // the closed-form projection is associative (psi = phi)
    STATE phimain=(sigtr[0]-sigtr[2])+(sigtr[0]+sigtr[2])*sin(phi)-2.* c* cos(phi);
    if(phimain<=0) // elastic, paper Eq. (56)
    {
        sigpr=sigtr;
        alphan1=alphan;
        m_type=0;
        return 0.;
    }


    m_type=1; // main plane
    bool check=ComputeLambdaSigmaMainPlane(sigtr,alphan,dlambda,sigpr,epstr,Grad3x3,alphan1);

    if(check)
    {
        return check;
    }
    STATE valcheck= (1-sinphi)*sigtr[0]-2. * sigtr[1]+(1+sinphi)*sigtr[2];

    if(valcheck>0)
    {
        //std::cout<< "Rigth"<<std::endl;
        check=ComputeLambdaSigmaRigth(sigtr,alphan,dlambda,sigpr,epstr,Grad3x3,alphan1);
        if(check)
        {
            m_type=2; // right corner (beta = 0)
            return check;
        }

    }else{

        check=ComputeLambdaSigmaLeft(sigtr,alphan,dlambda,sigpr,epstr,Grad3x3,alphan1);
        if(check)
        {
            m_type=3; // left corner (beta = pi/3)
            return check;
        }
    }
    m_type=-1; // apex (tensile), as in TPZYCMohrCoulombPV
    check= ReturnMapApex(sigtr,alphan,dlambda,sigpr,epstr,Grad3x3,alphan1);
    return check;

}



































