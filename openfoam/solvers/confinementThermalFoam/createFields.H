Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell(p, simple.dict(), pRefCell, pRefValue);
mesh.setFluxRequired(p.name());


singlePhaseTransportModel laminarTransport(U, phi);

autoPtr<incompressible::turbulenceModel> turbulence
(
    incompressible::turbulenceModel::New(U, phi, laminarTransport)
);

#include "createMRF.H"
#include "createFvOptions.H"


// ==========================================================================
// Thermal fields. Everything above this line is stock simpleFoam.
// ==========================================================================

Info<< "Reading thermal properties from transportProperties\n" << endl;

IOdictionary thermalProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Molecular Prandtl number. The reference DNS (Modesti & Pirozzoli 2022) is
// at Pr = 1, so validation cases use Pr = 1.
dimensionedScalar Pr("Pr", dimless, thermalProperties);

// Turbulent Prandtl number, used only by the SGDH branch.
dimensionedScalar Prt("Prt", dimless, thermalProperties);

// Uniform volumetric heat source, [K/s]. Sets only the scale of T; it cancels
// out of the Nusselt number, so it is a numerical convenience, not a model
// parameter. Choose it so that T is O(1).
dimensionedScalar qVol
(
    "qVol",
    dimTemperature/dimTime,
    thermalProperties
);

// Anisotropic turbulent heat flux (GGDH). OFF by default so the default path
// is the simple gradient-diffusion form.
Switch useGGDH
(
    thermalProperties.getOrDefault<Switch>("useGGDH", false)
);

// GGDH coefficient. 0.22 is the standard Daly & Harlow (1970) value; it is
// NOT calibrated here and must not be tuned to improve agreement.
dimensionedScalar cTheta
(
    "cTheta",
    dimless,
    thermalProperties.getOrDefault<scalar>("cTheta", 0.22)
);

Info<< "    Pr = "  << Pr.value()
    << ", Prt = "   << Prt.value()
    << ", qVol = "  << qVol.value()
    << ", heat-flux model = " << (useGGDH ? "GGDH" : "SGDH");
if (useGGDH)
{
    Info<< ", cTheta = " << cTheta.value();
}
Info<< nl << endl;

Info<< "Reading field T\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

volScalarField alphat
(
    IOobject
    (
        "alphat",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar(dimViscosity, Zero),
    calculatedFvPatchScalarField::typeName
);
