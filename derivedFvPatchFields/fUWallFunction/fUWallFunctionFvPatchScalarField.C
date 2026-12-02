/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2019 OpenFOAM Foundation
    Copyright (C) 2017-2024 OpenCFD Ltd.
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

#include "fUWallFunctionFvPatchScalarField.H"
#include "nutWallFunctionFvPatchScalarField.H"
#include "turbulenceModel.H"
#include "fvMatrix.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

Foam::scalar Foam::fUWallFunctionFvPatchScalarField::tolerance_ = 1e-5;

// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

void Foam::fUWallFunctionFvPatchScalarField::setMaster()
{
    if (master_ != -1)
    {
        return;
    }

    const auto& fU =
        static_cast<const volScalarField&>(this->internalField());

    const volScalarField::Boundary& bf = fU.boundaryField();

    label master = -1;
    forAll(bf, patchi)
    {
        if (isA<fUWallFunctionFvPatchScalarField>(bf[patchi]))
        {
            fUWallFunctionFvPatchScalarField& epf = fUPatch(patchi);

            if (master == -1)
            {
                master = patchi;
            }

            epf.master() = master;
        }
    }
}


void Foam::fUWallFunctionFvPatchScalarField::createAveragingWeights()
{
    const auto& fU =
        static_cast<const volScalarField&>(this->internalField());

    const volScalarField::Boundary& bf = fU.boundaryField();

    const fvMesh& mesh = fU.mesh();

    if (initialised_ && !mesh.changing())
    {
        return;
    }

    volScalarField weights
    (
        IOobject
        (
            "weights",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    );

    DynamicList<label> fUPatches(bf.size());
    forAll(bf, patchi)
    {
        if (isA<fUWallFunctionFvPatchScalarField>(bf[patchi]))
        {
            fUPatches.append(patchi);

            const labelUList& faceCells = bf[patchi].patch().faceCells();
            for (const auto& faceCell : faceCells)
            {
                ++weights[faceCell];
            }
        }
    }

    cornerWeights_.setSize(bf.size());

    for (const auto& patchi : fUPatches)
    {
        const fvPatchScalarField& wf = weights.boundaryField()[patchi];
        cornerWeights_[patchi] = 1.0/wf.patchInternalField();
    }

    //G_.setSize(internalField().size(), Zero);
    fU_.setSize(internalField().size(), Zero);

    initialised_ = true;
}


Foam::fUWallFunctionFvPatchScalarField&
Foam::fUWallFunctionFvPatchScalarField::fUPatch
(
    const label patchi
)
{
    const auto& fU =
        static_cast<const volScalarField&>(this->internalField());

    const volScalarField::Boundary& bf = fU.boundaryField();

    const auto& epf =
        refCast<const fUWallFunctionFvPatchScalarField>(bf[patchi]);

    return const_cast<fUWallFunctionFvPatchScalarField&>(epf);
}


void Foam::fUWallFunctionFvPatchScalarField::calculateTurbulenceFields
(
    const turbulenceModel& turbulence,
    //scalarField& G0,
    scalarField& fU0
)
{
    // Accumulate all of the G and fU contributions
    forAll(cornerWeights_, patchi)
    {
        if (!cornerWeights_[patchi].empty())
        {
            fUWallFunctionFvPatchScalarField& epf = fUPatch(patchi);

            const List<scalar>& w = cornerWeights_[patchi];

            epf.calculate(turbulence, w, epf.patch(), fU0);
        }
    }

    // Apply zero-gradient condition for fU
    forAll(cornerWeights_, patchi)
    {
        if (!cornerWeights_[patchi].empty())
        {
            fUWallFunctionFvPatchScalarField& epf = fUPatch(patchi);

            epf == scalarField(fU0, epf.patch().faceCells());
        }
    }
}


void Foam::fUWallFunctionFvPatchScalarField::calculate
(
    const turbulenceModel& turbModel,
	const List<scalar>& cornerWeights,
    const fvPatch& patch,
    //scalarField& G0,
    scalarField& fU0
)
{
    const label patchi = patch.index();

    const scalar Cmu25 = pow025(wallCoeffs_.Cmu());
    const scalar yPlusLam = wallCoeffs_.yPlusLam();

    const scalarField& y = turbModel.y()[patchi];

    const labelUList& faceCells = patch.faceCells();

    const tmp<scalarField> tnuw = turbModel.nu(patchi);
    const scalarField& nuw = tnuw();

    const tmp<volScalarField> tk = turbModel.k();
    const volScalarField& k = tk();
	
	const volScalarField& zitaU = db().lookupObject<volScalarField>("zitaU");
	const volScalarField& fU = db().lookupObject<volScalarField>("fU");
	

    // Calculate y-plus
    const auto yPlus = [&](const label facei) -> scalar
    {
        return
        (
            Cmu25*y[facei]*sqrt(k[faceCells[facei]])/nuw[facei]
        );
    };

    
	/*forAll(faceCells, facei)
	{
		const label celli = faceCells[facei];
		const scalar yPlusFace = yPlus(facei);
		scalar w = cornerWeights[facei];
		
		if (yPlusFace > yPlusLam)
		{
			fU0[celli] = w*Cmu75*pow(k[celli], 1.5)/(kappa*y[facei]);
		}
		else
		{
			fU0[celli] =-2.0*zitaU[celli]*nuw[facei]/sqr(y[facei]);
		}
	}*/
	
	
	
	// Contribution from the viscous sublayer
    const auto fUVis = [&](const label facei) -> scalar
    {
        return
        (
            -2.0*zitaU[faceCells[facei]]*nuw[facei]/sqr(y[facei])
        );
    };

    // Contribution from the inertial sublayer
    const auto fULog = [&](const label facei) -> scalar
    {
        return
        (
            fU[faceCells[facei]]
        );
    };

    switch (blender_)
    {
        case blenderType::STEPWISE:
        {
            forAll(faceCells, facei)
            {
                if (lowReCorrection_ && yPlus(facei) < yPlusLam)
                {
                    fU0[faceCells[facei]] +=
                        cornerWeights[facei]
                      * fUVis(facei);
                }
                else
                {
                    fU0[faceCells[facei]] +=
                        cornerWeights[facei]
                      * fULog(facei);
                }
            }
            break;
        }

        case blenderType::BINOMIAL:
        {
            forAll(faceCells, facei)
            {
                // (ME:Eqs. 15-16)
                fU0[faceCells[facei]] +=
                    cornerWeights[facei]
                  * pow
                    (
                        pow(fUVis(facei), n_) + pow(fULog(facei), n_),
                        scalar(1)/n_
                    );
            }
            break;
        }

        case blenderType::MAX:
        {
            forAll(faceCells, facei)
            {
                // (PH:Eq. 27)
                fU0[faceCells[facei]] +=
                    cornerWeights[facei]
                  * max(fUVis(facei), fULog(facei));
            }
            break;
        }

        case blenderType::EXPONENTIAL:
        {
            forAll(faceCells, facei)
            {
                // (PH:p. 193)
                const scalar yPlusFace = yPlus(facei);
                const scalar Gamma =
                    0.001*pow4(yPlusFace)/(scalar(1) + yPlusFace);
                const scalar invGamma = scalar(1)/(Gamma + ROOTVSMALL);

                fU0[faceCells[facei]] +=
                    cornerWeights[facei]
                  * (
                        fUVis(facei)*exp(-Gamma)
                      + fULog(facei)*exp(-invGamma)
                    );
            }
            break;
        }

        case blenderType::TANH:
        {
            forAll(faceCells, facei)
            {
                // (KAS:Eqs. 33-34)
                const scalar fUVisFace = fUVis(facei);
                const scalar fULogFace = fULog(facei);
                const scalar b1 = fUVisFace + fULogFace;
                const scalar b2 =
                    pow
                    (
                        pow(fUVisFace, 1.2) + pow(fULogFace, 1.2),
                        1.0/1.2
                    );
                const scalar phiTanh = tanh(pow4(0.1*yPlus(facei)));

                fU0[faceCells[facei]] +=
                    cornerWeights[facei]
                  * (phiTanh*b1 + (1 - phiTanh)*b2);
            }
            break;
        }
    }
	
	
    /*const fvPatchVectorField& Uw = turbModel.U().boundaryField()[patchi];
    const scalarField magGradUw(mag(Uw.snGrad()));

    const tmp<scalarField> tnutw = turbModel.nut(patchi);
    const scalarField& nutw = tnutw();

    forAll(faceCells, facei)
    {
        if (!lowReCorrection_ || (yPlus(facei) > yPlusLam))
        {
            G0[faceCells[facei]] +=
                cornerWeights[facei]
               *(nutw[facei] + nuw[facei])
               *magGradUw[facei]
               *Cmu25*sqrt(k[faceCells[facei]])
               /(kappa*y[facei]);
        }
    }*/
}


void Foam::fUWallFunctionFvPatchScalarField::writeLocalEntries
(
    Ostream& os
) const
{
    wallFunctionBlenders::writeEntries(os);
    os.writeEntryIfDifferent<bool>("lowReCorrection", false, lowReCorrection_);
    wallCoeffs_.writeEntries(os);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::fUWallFunctionFvPatchScalarField::
fUWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(p, iF),
    wallFunctionBlenders(),
    lowReCorrection_(false),
    initialised_(false),
    master_(-1),
    wallCoeffs_(),
    //G_(),
    fU_(),
    cornerWeights_()
{}


Foam::fUWallFunctionFvPatchScalarField::
fUWallFunctionFvPatchScalarField
(
    const fUWallFunctionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchField<scalar>(ptf, p, iF, mapper),
    wallFunctionBlenders(ptf),
    lowReCorrection_(ptf.lowReCorrection_),
    initialised_(false),
    master_(-1),
    wallCoeffs_(ptf.wallCoeffs_),
    //G_(),
    fU_(),
    cornerWeights_()
{}


Foam::fUWallFunctionFvPatchScalarField::
fUWallFunctionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<scalar>(p, iF, dict),
    wallFunctionBlenders(dict, blenderType::STEPWISE, scalar(2)),
    lowReCorrection_(dict.getOrDefault("lowReCorrection", false)),
    initialised_(false),
    master_(-1),
    wallCoeffs_(dict),
    //G_(),
    fU_(),
    cornerWeights_()
{
    // Apply zero-gradient condition on start-up
    this->extrapolateInternal();
}


Foam::fUWallFunctionFvPatchScalarField::
fUWallFunctionFvPatchScalarField
(
    const fUWallFunctionFvPatchScalarField& ewfpsf
)
:
    fixedValueFvPatchField<scalar>(ewfpsf),
    wallFunctionBlenders(ewfpsf),
    lowReCorrection_(ewfpsf.lowReCorrection_),
    initialised_(false),
    master_(-1),
    wallCoeffs_(ewfpsf.wallCoeffs_),
    //G_(),
    fU_(),
    cornerWeights_()
{}


Foam::fUWallFunctionFvPatchScalarField::
fUWallFunctionFvPatchScalarField
(
    const fUWallFunctionFvPatchScalarField& ewfpsf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchField<scalar>(ewfpsf, iF),
    wallFunctionBlenders(ewfpsf),
    lowReCorrection_(ewfpsf.lowReCorrection_),
    initialised_(false),
    master_(-1),
    wallCoeffs_(ewfpsf.wallCoeffs_),
    //G_(),
    fU_(),
    cornerWeights_()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

/*Foam::scalarField& Foam::fUWallFunctionFvPatchScalarField::G
(
    bool init
)
{
    if (patch().index() == master_)
    {
        if (init)
        {
            G_ = 0.0;
        }

        return G_;
    }

    return fUPatch(master_).G();
}*/


Foam::scalarField& Foam::fUWallFunctionFvPatchScalarField::fU
(
    bool init
)
{
    if (patch().index() == master_)
    {
        if (init)
        {
            fU_ = 0.0;
        }

        return fU_;
    }

    return fUPatch(master_).fU(init);
}


void Foam::fUWallFunctionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const auto& turbModel = db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            internalField().group()
        )
    );

    setMaster();

    if (patch().index() == master_)
    {
        createAveragingWeights();
        calculateTurbulenceFields(turbModel, fU(true));
    }

    //const scalarField& G0 = this->G();
    const scalarField& fU0 = this->fU();

    typedef DimensionedField<scalar, volMesh> FieldType;

    //FieldType& G = db().lookupObjectRef<FieldType>(turbModel.GName());

    FieldType& fU = const_cast<FieldType&>(internalField());

    forAll(*this, facei)
    {
        const label celli = patch().faceCells()[facei];

        //G[celli] = G0[celli];
        fU[celli] = fU0[celli];
    }

    fvPatchField<scalar>::updateCoeffs();
}


void Foam::fUWallFunctionFvPatchScalarField::updateWeightedCoeffs
(
    const scalarField& weights
)
{
    if (updated())
    {
        return;
    }

    const auto& turbModel = db().lookupObject<turbulenceModel>
    (
        IOobject::groupName
        (
            turbulenceModel::propertiesName,
            internalField().group()
        )
    );

    setMaster();

    if (patch().index() == master_)
    {
        createAveragingWeights();
        calculateTurbulenceFields(turbModel, fU(true));
    }

    //const scalarField& G0 = this->G();
    const scalarField& fU0 = this->fU();

    typedef DimensionedField<scalar, volMesh> FieldType;

    //FieldType& G = db().lookupObjectRef<FieldType>(turbModel.GName());

    FieldType& fU = const_cast<FieldType&>(internalField());

    scalarField& fUf = *this;

    // Only set the values if the weights are > tolerance
    forAll(weights, facei)
    {
        const scalar w = weights[facei];

        if (w > tolerance_)
        {
            const label celli = patch().faceCells()[facei];

            //G[celli] = (1.0 - w)*G[celli] + w*G0[celli];
            fU[celli] = (1.0 - w)*fU[celli] + w*fU0[celli];
            fUf[facei] = fU[celli];
        }
    }

    fvPatchField<scalar>::updateCoeffs();
}


void Foam::fUWallFunctionFvPatchScalarField::manipulateMatrix
(
    fvMatrix<scalar>& matrix
)
{
    if (manipulatedMatrix())
    {
        return;
    }

    matrix.setValues(patch().faceCells(), patchInternalField());

    fvPatchField<scalar>::manipulateMatrix(matrix);
}


void Foam::fUWallFunctionFvPatchScalarField::manipulateMatrix
(
    fvMatrix<scalar>& matrix,
    const Field<scalar>& weights
)
{
    if (manipulatedMatrix())
    {
        return;
    }

    DynamicList<label> constraintCells(weights.size());
    DynamicList<scalar> constraintValues(weights.size());
    const labelUList& faceCells = patch().faceCells();

    const DimensionedField<scalar, volMesh>& fld = internalField();

    forAll(weights, facei)
    {
        // Only set the values if the weights are > tolerance
        if (weights[facei] > tolerance_)
        {
            const label celli = faceCells[facei];

            constraintCells.append(celli);
            constraintValues.append(fld[celli]);
        }
    }

    if (debug)
    {
        Pout<< "Patch: " << patch().name()
            << ": number of constrained cells = " << constraintCells.size()
            << " out of " << patch().size()
            << endl;
    }

    matrix.setValues(constraintCells, constraintValues);

    fvPatchField<scalar>::manipulateMatrix(matrix);
}


void Foam::fUWallFunctionFvPatchScalarField::write
(
    Ostream& os
) const
{
    fvPatchField<scalar>::write(os);
    writeLocalEntries(os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        fUWallFunctionFvPatchScalarField
    );
}


// ************************************************************************* //
