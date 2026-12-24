{
    // ---- turbulent thermal diffusivity ------------------------------------
    // SGDH (default): alpha_t = nu_t / Pr_t.
    //
    // This is ISOTROPIC, and therefore structurally incapable of producing a
    // turbulent heat flux misaligned with the mean temperature gradient. In a
    // duct corner the true flux is not aligned with grad(T), which is the
    // assumption the GGDH branch below relaxes. Both are provided so the
    // a priori screen (GGDH better than SGDH by only 0.2 deg in flux
    // direction) can be confirmed or overturned a posteriori.
    alphat = turbulence->nut()/Prt;
    alphat.correctBoundaryConditions();

    tmp<fvScalarMatrix> tTEqn;

    if (!useGGDH)
    {
        const volScalarField alphaEff
        (
            "alphaEff",
            turbulence->nu()/Pr + alphat
        );

        tTEqn = fvm::div(phi, T) - fvm::laplacian(alphaEff, T);
    }
    else
    {
        // GGDH (Daly & Harlow 1970):
        //     -<u_i' theta'> = c_theta (k/eps) R_ij dT/dx_j
        //
        // A TENSOR diffusivity - the same pattern the closure already uses for
        // Reynolds-stress diffusion (confinementRSM.C:529, Dtensor).
        //
        // The MOLECULAR part sits INSIDE the tensor rather than being added as
        // a separate isotropic laplacian. That matters at the wall: R_22 -> 0
        // there, so if the molecular part were outside, wall-normal transport
        // would be wrong precisely where molecular diffusion is the only
        // mechanism left. Same reasoning as the momentum diffusion term.
        const volSymmTensorField R(turbulence->R());
        const volScalarField     k(turbulence->k());
        const volScalarField   eps(turbulence->epsilon());

        const volScalarField tau
        (
            k/max(eps, dimensionedScalar(eps.dimensions(), SMALL))
        );

        const volSymmTensorField Dt
        (
            "Dt",
            (turbulence->nu()/Pr)*symmTensor::I + cTheta*tau*R
        );

        tTEqn = fvm::div(phi, T) - fvm::laplacian(Dt, T);
    }

    fvScalarMatrix& TEqn = tTEqn.ref();

    // Uniform volumetric heating. A steady state exists because the isothermal
    // walls remove exactly what the volume generates; that balance is the
    // thermal certification gate. qVol only sets the scale of T - it cancels
    // out of the Nusselt number - so its value is not a modelling choice.
    TEqn -= qVol;

    TEqn.relax();
    fvOptions.constrain(TEqn);
    TEqn.solve();
    fvOptions.correct(T);

    Info<< "T min/max = " << min(T).value() << ", " << max(T).value() << endl;
}
