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

Class
    Foam::RASModels::kEpsilonZitaF_PANS

Group
    grpRASTurbulence

Description
    PANS k-epsilon-zeta-f turbulence model with a spatially variable
    resolution parameter fk.

    Transported fields: unresolved kinetic energy kU, unresolved dissipation
    epsilonU, wall-normal velocity scale zitaU, elliptic relaxation fU, and
    the resolved kinetic energy kSSV, which has its own transport equation.

    solve_fK selects how fk is set:
      - solve_fK true (variable fk): fk is computed every time step as
            fk = (Delta/Lambda)^(2/3),  clipped to [0.1, 1.0]
        with Delta = V_cell^(1/3) (local cell size) and
        Lambda = (kU + kSSV)^(3/2)/epsilon.
      - solve_fK false (fixed fk): fk = fKConst everywhere.

    The kSSV equation is solved in every case except fixed fk with
    fKConst = 1 (RANS limit), where it has no effect on the solution.

Usage
    \verbatim
    RAS
    {
        model           kEpsilonZitaF_PANS;
        turbulence      on;

        kEpsilonZitaF_PANSCoeffs
        {
            includeNu   true;
            solve_fK    false;
            fKConst     1.0;
            fEpsilon    1.0;
            Cmu         0.22;
            Ceps1a      1.4;
            Ceps1b      1.0;
            Ceps1c      0.045;
            Ceps2       1.9;
            Cf1         0.4;
            Cf2         0.65;
            CL          0.36;
            Ceta        85.0;
            CT          6.0;
            sigmaK      1.0;
            sigmaEps    1.3;
            sigmazitaU  1.0;
        }
    }
    \endverbatim

SourceFiles
    kEpsilonZitaF_PANS.C

\*---------------------------------------------------------------------------*/

#ifndef kEpsilonZitaF_PANS_H
#define kEpsilonZitaF_PANS_H

#include "RASModel.H"
#include "eddyViscosity.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace RASModels
{

/*---------------------------------------------------------------------------*\
                      Class kEpsilonZitaF_PANS Declaration
\*---------------------------------------------------------------------------*/

template<class BasicTurbulenceModel>
class kEpsilonZitaF_PANS
:
    public eddyViscosity<RASModel<BasicTurbulenceModel>>
{
    // Private Member Functions

        //- No copy construct
        kEpsilonZitaF_PANS(const kEpsilonZitaF_PANS&) = delete;

        //- No copy assignment
        void operator=(const kEpsilonZitaF_PANS&) = delete;


protected:

    // Protected Data

        // Switches

            //- Include molecular viscosity in the zitaU diffusivity
            Switch includeNu_;

            //- Variable fk (true) or fixed fk = fKConst everywhere (false)
            Switch solve_fK_;


        // Model coefficients

            dimensionedScalar Cmu_;
            dimensionedScalar Ceps1a_;
            dimensionedScalar Ceps1b_;
            dimensionedScalar Ceps1c_;
            dimensionedScalar Ceps2_;
            dimensionedScalar Cf1_;
            dimensionedScalar Cf2_;
            dimensionedScalar CL_;
            dimensionedScalar Ceta_;
            dimensionedScalar CT_;
            dimensionedScalar fEpsilon_;
            dimensionedScalar fKConst_;
            dimensionedScalar sigmaK_;
            dimensionedScalar sigmaEps_;
            dimensionedScalar sigmazitaU_;


        // Fields

            //- Unresolved turbulent kinetic energy [m2/s2]
            volScalarField kU_;

            //- Total turbulent kinetic energy kU + kSSV [m2/s2]
            //  Output only: not used in any equation
            volScalarField k_;

            //- Resolved turbulent kinetic energy, from its own
            //  transport equation [m2/s2]. Not solved when solve_fK is
            //  false and fKConst = 1.
            volScalarField kSSV_;

            //- Unresolved turbulent kinetic energy dissipation rate [m2/s3]
            volScalarField epsilonU_;

            //- Dissipation rate epsilonU/fEpsilon [m2/s3]
            //  Not read from file: initialised from epsilonU and updated
            //  at the end of every correct()
            volScalarField epsilon_;

            //- Normalised wall-normal fluctuating velocity scale [-]
            volScalarField zitaU_;

            //- Elliptic relaxation factor [1/s]
            volScalarField fU_;

            //- Turbulent time scale [s]
            volScalarField TU_;

            //- Turbulent length scale [m]
            volScalarField LU_;

            //- PANS resolution parameter [-]
            volScalarField fK_;


        // Bounding values

            dimensionedScalar zitaUMin_;
            dimensionedScalar zitaUMax_;
            dimensionedScalar fUMin_;
            dimensionedScalar TUMin_;
            dimensionedScalar L2Min_;


    // Protected Member Functions

        //- Update nut with the latest available kU, zitaU and epsilonU
        virtual void correctNut();

        //- Return the turbulent time scale, T
        tmp<volScalarField> Ts() const;

        //- Return the turbulent length scale, L
        tmp<volScalarField> Ls() const;

        //- Compute/update the fK field (PANS resolution parameter)
        void updatefK();


public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;


    //- Runtime type information
    TypeName("kEpsilonZitaF_PANS");


    // Constructors

        //- Construct from components
        kEpsilonZitaF_PANS
        (
            const alphaField& alpha,
            const rhoField& rho,
            const volVectorField& U,
            const surfaceScalarField& alphaRhoPhi,
            const surfaceScalarField& phi,
            const transportModel& transport,
            const word& propertiesName = turbulenceModel::propertiesName,
            const word& type = typeName
        );


    //- Destructor
    virtual ~kEpsilonZitaF_PANS() = default;


    // Member Functions

        //- Re-read model coefficients if they have changed
        virtual bool read();

        //- Return the effective diffusivity for kU
        tmp<volScalarField> DkUEff() const
        {
            return tmp<volScalarField>
            (
                new volScalarField
                (
                    "DkUEff",
                    this->nut_/(fK_*fK_*sigmaK_/fEpsilon_) + this->nu()
                )
            );
        }

        //- Return the effective diffusivity for kSSV
        tmp<volScalarField> DkSSVEff() const
        {
            return tmp<volScalarField>
            (
                new volScalarField
                (
                    "DkSSVEff",
                    this->nut_/(sigmaK_) + this->nu()
                )
            );
        }

        //- Return the effective diffusivity for epsilonU
        tmp<volScalarField> DepsilonUEff() const
        {
            return tmp<volScalarField>
            (
                new volScalarField
                (
                    "DepsilonUEff",
                    this->nut_/(fK_*fK_*sigmaEps_/fEpsilon_) + this->nu()
                )
            );
        }

        //- Return the effective diffusivity for zitaU
        tmp<volScalarField> DzitaUEff() const
        {
            auto tfld =
                tmp<volScalarField>::New
                (
                    "DzitaUEff",
                    this->nut_/(fK_*fK_*sigmazitaU_/fEpsilon_)
                );

            if (includeNu_)
            {
                tfld.ref() += this->nu();
            }

            return tfld;
        }

        //- Return the unresolved turbulent kinetic energy
        virtual tmp<volScalarField> kU() const
        {
            return kU_;
        }

        //- Return the kinetic energy used by the eddy-viscosity stress.
        //  Returns kU because the unresolved Reynolds stress in PANS is
        //  R = (2/3)*kU*I - 2*nu_u*S.
        virtual tmp<volScalarField> k() const
        {
            return kU_;
        }

        //- Return the unresolved dissipation rate
        virtual tmp<volScalarField> epsilonU() const
        {
            return epsilonU_;
        }

        //- Return the dissipation rate seen by the rest of OpenFOAM
        //  (wall functions, function objects). Returns epsilonU, consistent
        //  with k() returning kU.
        virtual tmp<volScalarField> epsilon() const
        {
            return epsilonU_;
        }

        //- Return the normalised wall-normal fluctuating velocity scale
        virtual tmp<volScalarField> zitaU() const
        {
            return zitaU_;
        }

        //- Return the elliptic relaxation factor
        virtual tmp<volScalarField> fU() const
        {
            return fU_;
        }

        //- Solve the transport equations and correct the turbulent viscosity
        virtual void correct();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace RASModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#ifdef NoRepository
    #include "kEpsilonZitaF_PANS.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
