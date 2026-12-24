/*---------------------------------------------------------------------------*\
Application
    confinementThermalFoam

Description
    simpleFoam with a passive temperature equation, for forced thermal
    convection in a periodic duct.

    WHY A SEPARATE SOLVER AND NOT A MODIFIED simpleFoam.
    The momentum and turbulence path here is byte-identical to stock
    simpleFoam: UEqn.H and pEqn.H are the unmodified OpenFOAM v2306 files and
    the turbulence model is loaded as a library exactly as before. The ONLY
    addition is TEqn.H, solved AFTER turbulence->correct() so that nut, R, k
    and epsilon are current.

    Because the fluid properties are constant and there is no buoyancy, T does
    not feed back into the momentum equation. The velocity and Reynolds-stress
    fields produced here must therefore reproduce the already-certified
    simpleFoam results to solver tolerance. That is not an assumption - it is
    the first verification step, and it isolates errors in this solver from
    errors in the thermal physics.

    CONFIGURATION. Uniform volumetric heating with isothermal walls, the
    thermal analogue of the duct's uniform pressure gradient with no-slip
    walls. It admits a steady state (the walls remove exactly what the volume
    generates) and yields an EXACT global balance,

        qVol * V = sum_walls alpha_lam * dT/dn * dA,

    which is used as a thermal certification gate in the same way the exact
    streamwise force balance certifies the momentum solution.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "simpleControl.H"
#include "fvOptions.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Steady-state solver for incompressible turbulent flow with forced"
        " thermal convection."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "initContinuityErrs.H"

    turbulence->validate();

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (simple.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity SIMPLE corrector
        {
            #include "UEqn.H"
            #include "pEqn.H"
        }

        laminarTransport.correct();
        turbulence->correct();

        // --- Temperature. Passive: solved after the turbulence correction so
        //     the diffusivity it uses is the current one.
        #include "TEqn.H"

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
