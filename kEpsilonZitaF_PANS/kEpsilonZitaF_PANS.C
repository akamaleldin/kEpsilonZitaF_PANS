/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Abdelrahman Kamaleldin, MSc
    abdelrahman.hussein3@studio.unibo.it
    Based on the kEpsilon model of OpenFOAM
    (OpenFOAM Foundation and OpenCFD Ltd.)
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

\*---------------------------------------------------------------------------*/

#include "kEpsilonZitaF_PANS.H"
#include "fvOptions.H"
#include "bound.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
void kEpsilonZitaF_PANS<BasicTurbulenceModel>::correctNut()
{
    this->nut_ = Cmu_*zitaU_*sqr(kU_)/epsilonU_;
    this->nut_.correctBoundaryConditions();
    fv::options::New(this->mesh_).correct(this->nut_);

    BasicTurbulenceModel::correctNut();
}


// T = max(kU/epsilon, CT*sqrt(nu/epsilon))
template<class BasicTurbulenceModel>
tmp<volScalarField> kEpsilonZitaF_PANS<BasicTurbulenceModel>::Ts() const
{
    return
        max
        (
            kU_/epsilon_,
            CT_*sqrt
            (
                max
                (
                    this->nu(),
                    dimensionedScalar(this->nu()().dimensions(), Zero)
                )/epsilon_
            )
        );
}


// L = CL*max(kU^(3/2)/epsilon, Ceta*(nu^3/epsilon)^(1/4))
template<class BasicTurbulenceModel>
tmp<volScalarField> kEpsilonZitaF_PANS<BasicTurbulenceModel>::Ls() const
{
    return
        CL_*max
        (
            pow(kU_, 1.5)/epsilon_,
            Ceta_*pow025
            (
                pow3
                (
                    max
                    (
                        this->nu(),
                        dimensionedScalar(this->nu()().dimensions(), Zero)
                    )
                )/epsilon_
            )
        );
}


// Variable fk = (Delta/Lambda)^(2/3)
// with Lambda = (kU + kSSV)^(3/2)/epsilon and Delta = V_cell^(1/3)
// (local cell size). Clipped to [0.1, 1.0].
// When solve_fK is false, fk = fKConst everywhere.
template<class BasicTurbulenceModel>
void kEpsilonZitaF_PANS<BasicTurbulenceModel>::updatefK()
{
    if (!solve_fK_)
    {
        fK_ = fKConst_.value();
        return;
    }

    const scalar epsMin = SMALL;
    const scalar fKfloor = 0.1;
    const scalar fKceiling = 1.0;

    forAll(fK_, i)
    {
        const scalar kUVal = kU_[i];
        const scalar kSSVVal = kSSV_[i];
        const scalar epsVal = max(epsilon_[i], epsMin);

        const scalar kTotal = kUVal + kSSVVal;

        // Local cell size
        const scalar delta = pow(this->mesh_.V()[i], 1.0/3.0);

        scalar fKlocal = pow(delta * epsVal / pow(kTotal, 3.0/2.0), 2.0/3.0);

        fKlocal = min(max(fKlocal, fKfloor), fKceiling);
        fK_[i] = fKlocal;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
kEpsilonZitaF_PANS<BasicTurbulenceModel>::kEpsilonZitaF_PANS
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const transportModel& transport,
    const word& propertiesName,
    const word& type
)
:
    eddyViscosity<RASModel<BasicTurbulenceModel>>
    (
        type,
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        transport,
        propertiesName
    ),

    includeNu_
    (
        Switch::getOrAddToDict("includeNu", this->coeffDict_, true)
    ),
    solve_fK_
    (
        Switch::getOrAddToDict("solve_fK", this->coeffDict_, false)
    ),
    Cmu_
    (
        dimensionedScalar::getOrAddToDict("Cmu", this->coeffDict_, 0.22)
    ),
    Ceps1a_
    (
        dimensionedScalar::getOrAddToDict("Ceps1a", this->coeffDict_, 1.4)
    ),
    Ceps1b_
    (
        dimensionedScalar::getOrAddToDict("Ceps1b", this->coeffDict_, 1.0)
    ),
    Ceps1c_
    (
        dimensionedScalar::getOrAddToDict("Ceps1c", this->coeffDict_, 0.045)
    ),
    Ceps2_
    (
        dimensionedScalar::getOrAddToDict("Ceps2", this->coeffDict_, 1.9)
    ),
    Cf1_
    (
        dimensionedScalar::getOrAddToDict("Cf1", this->coeffDict_, 0.4)
    ),
    Cf2_
    (
        dimensionedScalar::getOrAddToDict("Cf2", this->coeffDict_, 0.65)
    ),
    CL_
    (
        dimensionedScalar::getOrAddToDict("CL", this->coeffDict_, 0.36)
    ),
    Ceta_
    (
        dimensionedScalar::getOrAddToDict("Ceta", this->coeffDict_, 85.0)
    ),
    CT_
    (
        dimensionedScalar::getOrAddToDict("CT", this->coeffDict_, 6.0)
    ),
    fEpsilon_
    (
        dimensionedScalar::getOrAddToDict("fEpsilon", this->coeffDict_, 1.0)
    ),
    fKConst_
    (
        dimensionedScalar::getOrAddToDict("fKConst", this->coeffDict_, 1.0)
    ),
    sigmaK_
    (
        dimensionedScalar::getOrAddToDict("sigmaK", this->coeffDict_, 1.0)
    ),
    sigmaEps_
    (
        dimensionedScalar::getOrAddToDict("sigmaEps", this->coeffDict_, 1.3)
    ),
    sigmazitaU_
    (
        dimensionedScalar::getOrAddToDict("sigmazitaU", this->coeffDict_, 1.0)
    ),

    kU_
    (
        IOobject
        (
            IOobject::groupName("kU", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_
    ),
    k_
    (
        IOobject
        (
            IOobject::groupName("k", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar(sqr(dimLength)/sqr(dimTime), Zero)
    ),
    kSSV_
    (
        IOobject
        (
            IOobject::groupName("kSSV", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_
    ),
    epsilonU_
    (
        IOobject
        (
            IOobject::groupName("epsilonU", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_
    ),
    epsilon_
    (
        IOobject
        (
            IOobject::groupName("epsilon", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar(sqr(dimLength)/pow3(dimTime), Zero)
    ),
    zitaU_
    (
        IOobject
        (
            IOobject::groupName("zitaU", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_
    ),
    fU_
    (
        IOobject
        (
            IOobject::groupName("fU", alphaRhoPhi.group()),
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_
    ),
    TU_
    (
        IOobject
        (
            "TU",
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar(dimTime, Zero)
    ),
    LU_
    (
        IOobject
        (
            "LU",
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar(dimLength, Zero)
    ),
    fK_
    (
        IOobject
        (
            "fK",
            this->runTime_.timeName(),
            this->mesh_,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        this->mesh_,
        dimensionedScalar
        (
            dimless,
            this->coeffDict_.template getOrDefault<scalar>("fKConst", 1.0)
        )
    ),

    zitaUMin_(dimensionedScalar("zitaUMin", zitaU_.dimensions(), SMALL)),
    zitaUMax_(dimensionedScalar("zitaUMax", zitaU_.dimensions(), 2.0)),
    fUMin_(dimensionedScalar("fUMin", fU_.dimensions(), Zero)),
    TUMin_(dimensionedScalar("TUMin", dimTime, 1e-6)),
    L2Min_(dimensionedScalar("L2Min", sqr(dimLength), 1e-8))
{
    bound(kU_, this->kMin_);
    bound(kSSV_, this->kMin_);
    bound(epsilonU_, this->epsilonMin_);

    // Initialise epsilon from epsilonU so that Ts() and Ls() have a valid
    // value in the first iteration (same relation as at the end of correct())
    epsilon_ = epsilonU_/fEpsilon_;
    bound(epsilon_, this->epsilonMin_);

    bound(zitaU_, zitaUMin_);
    bound(fU_, fUMin_);

    if (type == typeName)
    {
        this->printCoeffs(type);
    }

    if
    (
        mag(sigmaK_.value()) < VSMALL
     || mag(sigmaEps_.value()) < VSMALL
     || mag(sigmazitaU_.value()) < VSMALL
    )
    {
        FatalErrorInFunction
            << "Non-zero values are required for the model constants:" << nl
            << "sigmaK = " << sigmaK_ << nl
            << "sigmaEps = " << sigmaEps_ << nl
            << "sigmazitaU = " << sigmazitaU_ << nl
            << exit(FatalError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool kEpsilonZitaF_PANS<BasicTurbulenceModel>::read()
{
    if (eddyViscosity<RASModel<BasicTurbulenceModel>>::read())
    {
        includeNu_.readIfPresent("includeNu", this->coeffDict());
        solve_fK_.readIfPresent("solve_fK", this->coeffDict());
        Cmu_.readIfPresent(this->coeffDict());
        Ceps1a_.readIfPresent(this->coeffDict());
        Ceps1b_.readIfPresent(this->coeffDict());
        Ceps1c_.readIfPresent(this->coeffDict());
        Ceps2_.readIfPresent(this->coeffDict());
        Cf1_.readIfPresent(this->coeffDict());
        Cf2_.readIfPresent(this->coeffDict());
        CL_.readIfPresent(this->coeffDict());
        Ceta_.readIfPresent(this->coeffDict());
        CT_.readIfPresent(this->coeffDict());
        fEpsilon_.readIfPresent(this->coeffDict());
        fKConst_.readIfPresent(this->coeffDict());
        sigmaK_.readIfPresent(this->coeffDict());
        sigmaEps_.readIfPresent(this->coeffDict());
        sigmazitaU_.readIfPresent(this->coeffDict());

        return true;
    }

    return false;
}


template<class BasicTurbulenceModel>
void kEpsilonZitaF_PANS<BasicTurbulenceModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    const alphaField& alpha = this->alpha_;
    const rhoField& rho = this->rho_;
    const surfaceScalarField& alphaRhoPhi = this->alphaRhoPhi_;
    const volVectorField& U = this->U_;
    volScalarField& nut = this->nut_;
    fv::options& fvOptions(fv::options::New(this->mesh_));

    eddyViscosity<RASModel<BasicTurbulenceModel>>::correct();

    tmp<volSymmTensorField> tS(symm(fvc::grad(U)));
    volScalarField Gu(this->GName(), nut*(2.0*(dev(tS()) && tS())));

    Gu = max(Gu, dimensionedScalar(Gu.dimensions(), Zero));

    // Production limiter: Gu <= 10*epsilonU
    Gu = min(Gu, 10.0*epsilonU_);

    tS.clear();

    TU_ = Ts();
    bound(TU_, TUMin_);

    LU_ = Ls();

    const volScalarField L2(type() + "L2", sqr(LU_) + L2Min_);

    const volScalarField::Internal Ceps1
    (
        "Ceps1",
        Ceps1a_*(Ceps1b_ + Ceps1c_*sqrt(1.0/zitaU_()))
    );

    const volScalarField::Internal Ceps2_Star
    (
        "Ceps2_Star",
        Ceps1 + (fK_() / fEpsilon_) *(Ceps2_ - Ceps1)
    );

    epsilonU_.boundaryFieldRef().updateCoeffs();
    epsilonU_.boundaryFieldRef().template evaluateCoupled<coupledFvPatch>();

    // Unresolved dissipation rate
    tmp<fvScalarMatrix> epsUEqn
    (
        fvm::ddt(alpha, rho, epsilonU_)
      + fvm::div(alphaRhoPhi, epsilonU_)
      - fvm::laplacian(alpha*rho*DepsilonUEff(), epsilonU_)
      ==
        alpha()*rho()*Ceps1*Gu()*epsilonU_()/kU_()
      - fvm::Sp(alpha()*rho()*Ceps2_Star*epsilonU_()/kU_(), epsilonU_)
      + fvOptions(alpha, rho, epsilonU_)
    );

    epsUEqn.ref().relax();
    fvOptions.constrain(epsUEqn.ref());
    epsUEqn.ref().boundaryManipulate(epsilonU_.boundaryFieldRef());
    solve(epsUEqn);
    fvOptions.correct(epsilonU_);
    bound(epsilonU_, this->epsilonMin_);


    // Unresolved kinetic energy
    tmp<fvScalarMatrix> kUEqn
    (
        fvm::ddt(alpha, rho, kU_)
      + fvm::div(alphaRhoPhi, kU_)
      - fvm::laplacian(alpha*rho*DkUEff(), kU_)
      ==
        alpha()*rho()*Gu()
      - fvm::Sp(alpha()*rho()*epsilonU_()/kU_(), kU_)
      + fvOptions(alpha, rho, kU_)
    );

    kUEqn.ref().relax();
    fvOptions.constrain(kUEqn.ref());
    solve(kUEqn);
    fvOptions.correct(kU_);
    bound(kU_, this->kMin_);


    // Resolved kinetic energy
    // Solved for variable fk, and for fixed fk with fKConst != 1.
    // Skipped only for fixed fk = 1 (RANS limit).
    const bool solveKSSV =
        solve_fK_ || mag(fKConst_.value() - 1.0) > SMALL;

    if (solveKSSV)
    {
        tmp<fvScalarMatrix> kSSVEqn
        (
            fvm::ddt(alpha, rho, kSSV_)
          + fvm::div(alphaRhoPhi, kSSV_)
          - fvm::laplacian(alpha*rho*DkSSVEff(), kSSV_)
         ==
            alpha()*rho()*(1.0 - fK_())*Gu()/fK_()      // production: explicit
          - fvm::Sp((alpha()*rho()*(1.0 - fK_())/fK_())*epsilonU_()/kSSV_(), kSSV_)    // destruction: implicit
          + fvOptions(alpha, rho, kSSV_)
        );

        kSSVEqn.ref().relax();
        fvOptions.constrain(kSSVEqn.ref());
        solve(kSSVEqn);
        fvOptions.correct(kSSV_);
        bound(kSSV_, this->kMin_);
    }


    // Elliptic relaxation
    tmp<fvScalarMatrix> fUEqn
    (
      - fvm::laplacian(fU_)
      ==
      - fvm::Sp(1.0/L2(), fU_)
      - ((Cf1_ + Cf2_*Gu()/epsilonU_())
        *(zitaU_() - 2.0/3.0)/TU_())/L2()
    );

    fUEqn.ref().relax();
    solve(fUEqn);
    bound(fU_, fUMin_);


    // Wall-normal velocity scale
    tmp<fvScalarMatrix> zitaUEqn
    (
        fvm::ddt(alpha, rho, zitaU_)
      + fvm::div(alphaRhoPhi, zitaU_)
      - fvm::laplacian(alpha*rho*DzitaUEff(), zitaU_)
      ==
        alpha()*rho()*fU_()
      + alpha()*rho()*((1.0 - fK_())*epsilonU_()/kU_())*zitaU_()
      - fvm::SuSp(alpha()*rho()*(Gu()/kU_()), zitaU_)
      + fvOptions(alpha, rho, zitaU_)
    );

    zitaUEqn.ref().relax();
    fvOptions.constrain(zitaUEqn.ref());
    solve(zitaUEqn);
    fvOptions.correct(zitaU_);
    bound(zitaU_, zitaUMin_);
    zitaU_ = min(zitaU_, zitaUMax_);  // max clipping


    // Output only
    k_ = kU_ + kSSV_;

    epsilon_ = epsilonU_/fEpsilon_;

    updatefK();

    correctNut();
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// ************************************************************************* //
