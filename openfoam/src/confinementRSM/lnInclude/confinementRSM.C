/*---------------------------------------------------------------------------*\
  confinementRSM implementation.

  Builds against OpenFOAM v2306 (ESI). See the header for the standing physics
  rule: phi_ij,B is a BLOCKING term, never a wall-reflection term.
\*---------------------------------------------------------------------------*/

#include "confinementRSM.H"
#include "fvOptions.H"
#include "wallFvPatch.H"
#include "bound.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"

namespace Foam
{
namespace RASModels
{

namespace
{

//- zeroGradient everywhere except wall patches, which get fixedValue.
//
//  alphaEB used to be READ_IF_PRESENT with zeroGradient defaults, i.e. it was
//  correct only if the user remembered to write 0/alphaEB with fixedValue 0 on
//  every wall. Forget it and the elliptic-blending equation
//  alpha - div(L^2 grad alpha) = 1 loses its only Dirichlet condition, so
//  alpha == 1 everywhere: the dissipation tensor stays isotropic right down to
//  the wall and the homogeneous pressure-strain is never damped. Nothing warns;
//  the run simply converges to the wrong answer. Building the condition into
//  the field makes that misconfiguration impossible.
wordList wallDirichletTypes(const fvMesh& mesh)
{
    wordList t
    (
        mesh.boundary().size(),
        zeroGradientFvPatchScalarField::typeName
    );
    forAll(mesh.boundary(), patchi)
    {
        if (isA<wallFvPatch>(mesh.boundary()[patchi]))
        {
            t[patchi] = fixedValueFvPatchScalarField::typeName;
        }
    }
    return t;
}

} // End anonymous namespace

// * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
confinementRSM<BasicTurbulenceModel>::confinementRSM
(
    const alphaField& alpha, const rhoField& rho, const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi, const surfaceScalarField& phi,
    const transportModel& transport, const word& propertiesName, const word& type
)
:
    ReynoldsStress<RASModel<BasicTurbulenceModel>>
    (type, alpha, rho, U, alphaRhoPhi, phi, transport, propertiesName),

    // 'template' is required: coeffDict() is dependent on the template
    // parameter, so getOrDefault<word> would otherwise parse as a comparison.
    // EBRSM is the default base: the model is an EB-RSM whose (1 - f^3) weight
    // is replaced by the multi-wall power mean Lambda, so that is the base it
    // must reduce to. SSG and LRR remain available for the ablations.
    baseModel_(this->coeffDict().template getOrDefault<word>("baseModel", "EBRSM")),

    Clrr1_ (dimensioned<scalar>::lookupOrAddToDict("Clrr1",  this->coeffDict_, 1.8)),
    Clrr2_ (dimensioned<scalar>::lookupOrAddToDict("Clrr2",  this->coeffDict_, 0.6)),

    Cssg1_ (dimensioned<scalar>::lookupOrAddToDict("Cssg1",  this->coeffDict_, 3.4)),
    Cssg1s_(dimensioned<scalar>::lookupOrAddToDict("Cssg1s", this->coeffDict_, 1.8)),
    Cssg2_ (dimensioned<scalar>::lookupOrAddToDict("Cssg2",  this->coeffDict_, 4.2)),
    Cssg3_ (dimensioned<scalar>::lookupOrAddToDict("Cssg3",  this->coeffDict_, 0.8)),
    Cssg3s_(dimensioned<scalar>::lookupOrAddToDict("Cssg3s", this->coeffDict_, 1.3)),
    Cssg4_ (dimensioned<scalar>::lookupOrAddToDict("Cssg4",  this->coeffDict_, 1.25)),
    Cssg5_ (dimensioned<scalar>::lookupOrAddToDict("Cssg5",  this->coeffDict_, 0.4)),

    Ceps1_   (dimensioned<scalar>::lookupOrAddToDict("Ceps1",    this->coeffDict_, 1.44)),
    Ceps2_   (dimensioned<scalar>::lookupOrAddToDict("Ceps2",    this->coeffDict_, 1.83)),
    // sigmaEps, sigmaK, Cmu, A1 and Cstability are the EB-RSM values shipped in
    // OpenFOAM v2306 EBRSM.C. They are not free: the model's entire
    // justification is that it reduces to published EB-RSM at a single wall,
    // and it cannot do that while transporting R and epsilon differently.
    sigmaEps_(dimensioned<scalar>::lookupOrAddToDict("sigmaEps", this->coeffDict_, 1.15)),
    sigmaK_  (dimensioned<scalar>::lookupOrAddToDict("sigmaK",   this->coeffDict_, 1.0)),
    Cmu_     (dimensioned<scalar>::lookupOrAddToDict("Cmu",      this->coeffDict_, 0.21)),
    Ct_      (dimensioned<scalar>::lookupOrAddToDict("Ct",       this->coeffDict_, 6.0)),
    // Manceau (2015) IJHFF 51:195-220 Eq. C.13, as shipped in OpenFOAM v2306
    // EBRSM.C: Cl = 0.133, Ceta = 80. The 0.164 / 75 previously here are the
    // Durbin v2-f elliptic-relaxation values, not the EB-RSM ones, and they
    // make L about a quarter too large. Correcting them is not calibration -
    // the model's justification is that it reduces to published EB-RSM at a
    // single wall, which it cannot do with another model's length scale.
    CL_      (dimensioned<scalar>::lookupOrAddToDict("CL",       this->coeffDict_, 0.133)),
    Ceta_    (dimensioned<scalar>::lookupOrAddToDict("Ceta",     this->coeffDict_, 80.0)),
    A1_      (dimensioned<scalar>::lookupOrAddToDict("A1",       this->coeffDict_, 0.065)),
    // Cstability carries epsilon's dimensions (m^2/s^3), not none: it appears
    // as Cstability/k, which has to come out as 1/time. Same declaration as
    // EBRSM.C, which uses sqr(dimLength)/pow3(dimTime).
    Cstability_
    (
        dimensioned<scalar>::lookupOrAddToDict
        (
            "Cstability", this->coeffDict_, sqr(dimLength)/pow3(dimTime), 10.0
        )
    ),

    // ---- THE NEW PARAMETERS ------------------------------------------
    // Defaults intentionally match matlab/+model/constants.m so that the two
    // implementations can be compared term by term. Change them in ONE place
    // and mirror, or they will silently drift apart.
    CB_   (dimensioned<scalar>::lookupOrAddToDict("CB",    this->coeffDict_, 5.0)),
    pComp_(dimensioned<scalar>::lookupOrAddToDict("pComp", this->coeffDict_, 2.0)),
    nExp_ (dimensioned<scalar>::lookupOrAddToDict("nExp",  this->coeffDict_, 3.0)),

    k_
    (
        IOobject("k", this->runTime_.timeName(), this->mesh_,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        0.5*tr(this->R_)
    ),
    epsilon_
    (
        IOobject("epsilon", this->runTime_.timeName(), this->mesh_,
                 IOobject::MUST_READ, IOobject::AUTO_WRITE),
        this->mesh_
    ),
    // NO_READ, not READ_IF_PRESENT: alphaEB is re-solved from scratch every
    // outer iteration, so a stored field buys nothing but can smuggle in wrong
    // boundary conditions. See wallDirichletTypes above.
    alphaEB_
    (
        IOobject("alphaEB", this->runTime_.timeName(), this->mesh_,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        this->mesh_,
        dimensionedScalar("one", dimless, 1.0),
        wallDirichletTypes(this->mesh_)
    ),
    Lambda_
    (
        IOobject("Lambda", this->runTime_.timeName(), this->mesh_,
                 IOobject::NO_READ, IOobject::AUTO_WRITE),
        this->mesh_,
        dimensionedScalar("zero", dimless, 0.0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    if (baseModel_ != "LRR" && baseModel_ != "SSG" && baseModel_ != "EBRSM")
    {
        FatalErrorInFunction
            << "baseModel must be EBRSM, SSG or LRR, got " << baseModel_
            << exit(FatalError);
    }
    if (type == typeName)
    {
        this->printCoeffs(type);
    }
    // alphaEB = 0 on every wall, matching the Dirichlet types set above.
    {
        volScalarField::Boundary& bf = alphaEB_.boundaryFieldRef();
        forAll(bf, patchi)
        {
            if (isA<wallFvPatch>(this->mesh_.boundary()[patchi]))
            {
                bf[patchi] == scalar(0);
            }
        }
    }

    initWallGroups();
    Info<< "confinementRSM: base = " << baseModel_
        << ", CB = " << CB_.value()
        << ", pComp = " << pComp_.value()
        << ", nExp = " << nExp_.value() << nl
        << "  NOTE: phi_ij,B is a BLOCKING term, not a wall-reflection term."
        << nl;
}

// * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * * //

template<class BasicTurbulenceModel>
bool confinementRSM<BasicTurbulenceModel>::read()
{
    if (!ReynoldsStress<RASModel<BasicTurbulenceModel>>::read()) return false;
    Clrr1_.readIfPresent(this->coeffDict());
    Clrr2_.readIfPresent(this->coeffDict());
    CB_.readIfPresent(this->coeffDict());
    pComp_.readIfPresent(this->coeffDict());
    nExp_.readIfPresent(this->coeffDict());
    return true;
}

template<class BasicTurbulenceModel>
void confinementRSM<BasicTurbulenceModel>::correctNut()
{
    // nut = Cmu k tau with the Kolmogorov-bounded time scale, not Cmu k^2/eps.
    // Near the wall k/eps collapses while tau does not, so the unbounded form
    // drives nut to zero there and wrecks the conditioning of the momentum
    // deferred correction. Same as EB-RSM.
    this->nut_ = Cmu_*k_*Tscale();
    this->nut_.correctBoundaryConditions();
    fv::options::New(this->mesh_).correct(this->nut_);
}

template<class BasicTurbulenceModel>
tmp<volScalarField> confinementRSM<BasicTurbulenceModel>::Tscale() const
{
    return max(k_/epsilon_, Ct_*sqrt(this->nu()/epsilon_));
}

template<class BasicTurbulenceModel>
tmp<volScalarField> confinementRSM<BasicTurbulenceModel>::Lscale() const
{
    return CL_*max(pow(k_, 1.5)/epsilon_,
                   Ceta_*pow025(pow3(this->nu())/epsilon_));
}

template<class BasicTurbulenceModel>
void confinementRSM<BasicTurbulenceModel>::initWallGroups()
{
    wallGroups_.clear();

    if (this->coeffDict().found("wallGroups"))
    {
        this->coeffDict().readEntry("wallGroups", wallGroups_);
    }

    // Collect every wall patch actually present
    DynamicList<word> allWalls;
    forAll(this->mesh_.boundary(), patchi)
    {
        if (isA<wallFvPatch>(this->mesh_.boundary()[patchi]))
        {
            allWalls.append(this->mesh_.boundary()[patchi].name());
        }
    }

    if (wallGroups_.empty())
    {
        wallGroups_.setSize(1);
        wallGroups_[0] = allWalls;

        WarningInFunction
            << "No 'wallGroups' entry found, so ALL wall patches were put in a"
            << " single group." << nl
            << "    Lambda then has one term, the power mean is inert, and the"
            << " model degrades to a" << nl
            << "    single-wall closure. That is correct for a plane channel"
            << " and WRONG for a duct" << nl
            << "    corner, which is the point of this model. For a duct use"
            << " e.g." << nl
            << "        wallGroups ( ( bottomWall topWall ) ( leftWall rightWall ) );"
            << nl;
    }

    Info<< "confinementRSM: " << wallGroups_.size() << " wall group(s):" << nl;
    forAll(wallGroups_, w)
    {
        Info<< "    group " << w << " : " << wallGroups_[w] << nl;
    }

    // One blending field per group, Dirichlet on that group's patches only.
    alphaW_.setSize(wallGroups_.size());
    forAll(wallGroups_, w)
    {
        wordList bcTypes
        (
            this->mesh_.boundary().size(),
            zeroGradientFvPatchScalarField::typeName
        );
        forAll(this->mesh_.boundary(), patchi)
        {
            const word& pn = this->mesh_.boundary()[patchi].name();
            if (findIndex(wallGroups_[w], pn) != -1)
            {
                bcTypes[patchi] = fixedValueFvPatchScalarField::typeName;
            }
        }

        alphaW_.set
        (
            w,
            new volScalarField
            (
                IOobject
                (
                    "alphaEB" + Foam::name(w),
                    this->runTime_.timeName(),
                    this->mesh_,
                    IOobject::NO_READ,
                    IOobject::AUTO_WRITE
                ),
                this->mesh_,
                dimensionedScalar("one", dimless, 1.0),
                bcTypes
            )
        );

        // enforce alpha_w = 0 on the group's walls
        volScalarField::Boundary& bf = alphaW_[w].boundaryFieldRef();
        forAll(bf, patchi)
        {
            if (bcTypes[patchi] == fixedValueFvPatchScalarField::typeName)
            {
                bf[patchi] == scalar(0);
            }
        }
    }
}


template<class BasicTurbulenceModel>
void confinementRSM<BasicTurbulenceModel>::solveAlphaField
(
    volScalarField& a,
    const wordList&
)
{
    // alpha - L^2 laplacian(alpha) = 1, written in the form the elliptic
    // relaxation equation actually takes:
    //     alpha/L^2 - laplacian(alpha) = 1/L^2.
    //
    // NOT alpha - div(L^2 grad(alpha)) = 1. Those two are the same only where
    // L is constant; they differ by grad(L^2).grad(alpha), and L varies by
    // orders of magnitude across the buffer layer, which is precisely where
    // the blending function does its work. The divergence form was measurably
    // wrong: against OpenFOAM's own EB-RSM on the same duct mesh, it gave
    // alpha = 0.425 at y+ = 31 where EB-RSM gives f = 0.839, so the weight on
    // the homogeneous pressure-strain, alpha^3, was 0.077 against 0.590 -
    // nearly eight times too small. That starved the wall-normal stress
    // (R22/k = 0.022 against a DNS value of 0.18), which killed the shear
    // stress, which killed production, and the turbulence decayed away.
    // Manceau (2015) Eq. C.8, as implemented in
    // src/TurbulenceModels/turbulenceModels/RAS/EBRSM/EBRSM.C.
    //
    // The Dirichlet patches were fixed when the field was constructed, so only
    // the interior needs solving here.
    const volScalarField invLsqr
    (
        scalar(1)/max(sqr(Lscale()), dimensionedScalar(dimArea, SMALL))
    );
    fvScalarMatrix aEqn
    (
        fvm::Sp(invLsqr, a) - fvm::laplacian(a) == invLsqr
    );
    aEqn.relax();
    aEqn.solve();
    a.clip(scalar(0), scalar(1));
    a.correctBoundaryConditions();
}


template<class BasicTurbulenceModel>
void confinementRSM<BasicTurbulenceModel>::solveAlpha()
{
    // The all-walls field, used by the elliptic-blended dissipation tensor.
    // Its wall boundary condition must be fixedValue 0 in 0/alphaEB.
    solveAlphaField(alphaEB_, wordList::null());

    // The per-group fields, which carry the blocking measures.
    forAll(alphaW_, w)
    {
        solveAlphaField(alphaW_[w], wallGroups_[w]);
    }
}

template<class BasicTurbulenceModel>
tmp<volScalarField>
confinementRSM<BasicTurbulenceModel>::blockingMeasure(const label w) const
{
    // ---------------------------------------------------------------------
    // lam_w = 1 - alpha_w^n,  clipped to [0,1].
    //
    // NOT (1 - alpha_w)^n. EB-RSM blends with Phi = (1-f^3) Phi^W + f^3 Phi^H,
    // so the weight carried by the near-wall term is (1 - alpha^3). Verified
    // against src/TurbulenceModels/turbulenceModels/RAS/EBRSM in v2306. At
    // alpha = 0.9 the two forms differ by a factor of 271, which is why the
    // earlier (1-alpha)^n switched the blocking term off everywhere except a
    // sliver at the wall and left Lambda with no leverage. The dissipation
    // tensor below already used (1 - alpha^3), so the model was internally
    // inconsistent. Kept identical to matlab/+model/blocking_measure.m
    // (CLAUDE.md RULE 4).
    // ---------------------------------------------------------------------
    const scalar n = nExp_.value();
    const volScalarField a(min(max(alphaW_[w], scalar(0)), scalar(1)));
    return tmp<volScalarField>
    (
        volScalarField::New
        (
            "lamW",
            min(max(scalar(1) - pow(a, n), scalar(0)), scalar(1))
        )
    );
}

template<class BasicTurbulenceModel>
tmp<volScalarField> confinementRSM<BasicTurbulenceModel>::confinementLambda() const
{
    // ---------------------------------------------------------------------
    // Lambda = ( sum_w lam_w^p )^(1/p) ,  lam_w = 1 - alpha_w^n
    //
    // The sum runs over WALL GROUPS, each with its own elliptic-blending
    // field. Route (a) of the two the header describes, matching
    // matlab/+solver1d2d/duct_rsm.m.
    //
    // Why this matters: with a single alpha the sum has one term and Lambda
    // reduces to lam, so the power mean is inert and the corner never sees
    // the super-additive amplification the whole model is built on. With two
    // perpendicular groups and both measures -> 1 at a corner, Lambda ->
    // 2^(1/p), which for the RDT-derived p = 0.8585 is 2.2420 - the value
    // that reproduces the Nagata et al. (2010) corner constant.
    // ---------------------------------------------------------------------
    const scalar p = pComp_.value();

    tmp<volScalarField> tSum
    (
        volScalarField::New
        (
            "LambdaSum",
            this->mesh_,
            dimensionedScalar(dimless, Zero),
            zeroGradientFvPatchScalarField::typeName
        )
    );
    volScalarField& sum = tSum.ref();

    forAll(alphaW_, w)
    {
        const volScalarField lamW(blockingMeasure(w));
        sum += pow(max(lamW, dimensionedScalar(dimless, SMALL)), p);
    }

    tmp<volScalarField> tLam
    (
        volScalarField::New("Lambda", pow(sum, scalar(1)/p))
    );
    tLam.ref().correctBoundaryConditions();
    return tLam;
}

template<class BasicTurbulenceModel>
tmp<volSymmTensorField> confinementRSM<BasicTurbulenceModel>::phiBlocking() const
{
    const volSymmTensorField& R = this->R_;
    const volScalarField Lam(confinementLambda());
    const volScalarField epsOk(epsilon_/max(k_, this->kMin_));
    const scalar p = pComp_.value();

    // ---- normalised per-wall weights --------------------------------------
    // The prefactor below is CB*Lambda, and Lambda ALREADY carries the total
    // strength of the multi-wall composition. Distributing it over the walls
    // therefore needs weights that sum to one; passing the raw lam_w (as this
    // did) multiplies by Lambda AND by sum(lam_w), i.e. counts the confinement
    // twice and makes the corner amplification quadratic instead of the
    // power-mean law the RDT anchor calibrates. Same normalisation as
    // matlab/+solver1d2d/duct_rsm.m.
    PtrList<volScalarField> wgt(alphaW_.size());
    {
        volScalarField wSum
        (
            IOobject("wSum", this->runTime_.timeName(), this->mesh_),
            this->mesh_,
            dimensionedScalar(dimless, Zero),
            zeroGradientFvPatchScalarField::typeName
        );
        forAll(alphaW_, w)
        {
            wgt.set(w, new volScalarField(pow(blockingMeasure(w), p)));
            wSum += wgt[w];
        }
        forAll(alphaW_, w)
        {
            wgt[w] /= max(wSum, dimensionedScalar(dimless, SMALL));
        }
    }

    tmp<volSymmTensorField> tPhiB
    (
        volSymmTensorField::New
        (
            "phiB",
            this->mesh_,
            dimensionedSymmTensor(epsilon_.dimensions(), Zero),
            zeroGradientFvPatchField<symmTensor>::typeName
        )
    );
    volSymmTensorField& phiB = tPhiB.ref();

    // Sum over wall groups. Each contributes its own direction and weight, so
    // near a corner both walls act and the redistribution is genuinely
    // multi-directional - that is what a single-alpha implementation cannot do.
    forAll(alphaW_, w)
    {
        // Wall-normal-free direction from grad(alpha_w): no precomputed
        // geometric normal, which is what CLAUDE.md RULE 1 requires and what
        // makes this well defined in a corner where there is no single normal.
        const volVectorField gradA(fvc::grad(alphaW_[w]));
        const volScalarField magGA
        (
            mag(gradA) + dimensionedScalar("small", gradA.dimensions(), SMALL)
        );
        const volVectorField nw(gradA/magGA);

        const volSymmTensorField nn(symm(nw*nw));
        const volScalarField     Rnn(nw & R & nw);

        // phi_ij,B += -CB * Lambda * wgt_w * (eps/k) *
        //             [ R_ik n_j n_k + R_jk n_i n_k
        //               - 0.5 R_kl n_k n_l ( n_i n_j + d_ij ) ]
        // Bracket traceless by construction: 2 R_nn - 0.5 R_nn (1 + 3) = 0.
        const volSymmTensorField bracket
        (
            twoSymm(R & (nw*nw)) - 0.5*Rnn*(nn + symmTensor::I)
        );

        phiB -= CB_*Lam*wgt[w]*epsOk*bracket;
    }

    return tPhiB;
}

template<class BasicTurbulenceModel>
tmp<volSymmTensorField>
confinementRSM<BasicTurbulenceModel>::Dtensor
(
    const volScalarField& tau,
    const dimensionedScalar& sigma
) const
{
    // Daly & Harlow (1970) generalised gradient diffusion, as EB-RSM uses it:
    //     D_ij = (Cmu/sigma) tau R_ij + nu delta_ij
    // The molecular part must be inside the tensor, not added as a separate
    // isotropic laplacian, or the wall-normal transport is wrong exactly where
    // R_22 -> 0 and molecular diffusion is all that is left.
    return tmp<volSymmTensorField>::New
    (
        "DR",
        (Cmu_/sigma)*tau*this->R_
      + this->nu()*dimensionedSymmTensor("I", dimless, symmTensor::I)
    );
}

template<class BasicTurbulenceModel>
tmp<volSymmTensorField>
confinementRSM<BasicTurbulenceModel>::phiHomogeneous(const volSymmTensorField& P) const
{
    const volSymmTensorField& R = this->R_;
    const volScalarField Pk(0.5*tr(P));

    if (baseModel_ == "LRR")
    {
        // Launder, Reece & Rodi (1975) IP form
        return tmp<volSymmTensorField>::New
        (
            "phiH",
            -Clrr1_*(epsilon_/max(k_, this->kMin_))
                *dev(R)                                       // slow (Rotta)
            -Clrr2_*dev(P)                                    // rapid (IP)
        );
    }

    // Speziale, Sarkar & Gatski (1991), quasi-linear
    const volSymmTensorField b(R/(2.0*max(k_, this->kMin_)) - symmTensor::I/3.0);
    const volTensorField gradU(fvc::grad(this->U_));
    const volSymmTensorField S(symm(gradU));
    const volScalarField     IIb(magSqr(b));

    // MEAN ROTATION, Om_ij = 0.5 (dU_i/dx_j - dU_j/dx_i).
    //
    // fvc::grad(U) is the HESSIAN form, G_ij = dU_j/dx_i - the transpose of
    // the Jacobian that the model equations are written in. So
    //     skew(G)_ij = 0.5 (dU_j/dx_i - dU_i/dx_j) = -Om_ij,
    // and using skew(gradU) directly, as this did, put the rotation term in
    // with the WRONG SIGN. EB-RSM sidesteps it by forming
    // W = gradU.T() - gradU = 2 Om and pairing it with g5 = 0.2, which is why
    // its coefficient looks like half of SSG's C5 = 0.4: the two are the same
    // term. Measured cost of the sign error: the R12 that this term feeds came
    // out nine times too small at y+ = 31, epsilon followed it down, the
    // blending length scale L ~ k^{3/2}/eps blew up, alpha stalled at 0.55
    // instead of 0.84, and Lambda = 1 - alpha^3 doubled - so the blocking sink
    // was applied at twice strength and emptied the core.
    const volTensorField Om(0.5*(gradU.T() - gradU));

    if (baseModel_ == "EBRSM")
    {
        // EB-RSM's homogeneous redistribution, Manceau (2015) Eq. C.3. This is
        // SSG's RAPID part with g5 = 0.2, and WITHOUT SSG's quadratic slow term
        // C2 dev(b.b). The slow g1/g1* part is not here: it is carried by the
        // implicit/explicit split in correct(), exactly as EB-RSM does it.
        //
        // This branch exists so the model reduces EXACTLY to published EB-RSM
        // at a single wall with CB = 5, which is its entire justification and
        // is checked by tests/test_ebrsm_reduction. The SSG and LRR branches
        // are kept for the ablations, where the base model is meant to differ.
        return tmp<volSymmTensorField>::New
        (
            "phiH",
            -(Cssg1_*epsilon_ + Cssg1s_*Pk)*b
            + (Cssg3_ - Cssg3s_*sqrt(max(IIb, dimensionedScalar(dimless, SMALL))))
                  *k_*S
            + Cssg4_*k_*dev(twoSymm(b & S))
            // EB-RSM writes this as g5 * twoSymm(B & W.T()) with g5 = 0.2 and
            // W = 2 Om, i.e. 0.4 * twoSymm(B & Om.T()) - identical to SSG's
            // C5 = 0.4 term. Written in terms of Om here so both branches use
            // one convention and the equivalence is visible.
            + 0.4*k_*twoSymm(b & Om.T())
        );
    }

    return tmp<volSymmTensorField>::New
    (
        "phiH",
        -(Cssg1_*epsilon_ + Cssg1s_*Pk)*b
        + Cssg2_*epsilon_*dev(innerSqr(b))
        + (Cssg3_ - Cssg3s_*sqrt(max(IIb, dimensionedScalar(dimless, SMALL))))
              *k_*S
        + Cssg4_*k_*dev(twoSymm(b & S))
        + Cssg5_*k_*twoSymm(b & Om.T())
    );
}

template<class BasicTurbulenceModel>
tmp<fvScalarMatrix> confinementRSM<BasicTurbulenceModel>::kSource() const
{
    return tmp<fvScalarMatrix>::New(k_, dimVolume*this->rho_.dimensions()*k_.dimensions()/dimTime);
}

template<class BasicTurbulenceModel>
tmp<fvScalarMatrix> confinementRSM<BasicTurbulenceModel>::epsilonSource() const
{
    return tmp<fvScalarMatrix>::New(epsilon_, dimVolume*this->rho_.dimensions()*epsilon_.dimensions()/dimTime);
}

template<class BasicTurbulenceModel>
void confinementRSM<BasicTurbulenceModel>::correct()
{
    if (!this->turbulence_) return;

    // this->alpha_ is the PHASE FRACTION from the base class, not the
    // elliptic-blending scalar (which is alphaEB_).
    const alphaField&    alphaF = this->alpha_;
    const rhoField&      rho    = this->rho_;
    volSymmTensorField&  R      = this->R_;
    fv::options&         fvOptions(fv::options::New(this->mesh_));

    ReynoldsStress<RASModel<BasicTurbulenceModel>>::correct();

    const volTensorField gradU(fvc::grad(this->U_));
    const volSymmTensorField P(-twoSymm(R & gradU));
    const volScalarField Pk(0.5*tr(P));

    k_ = 0.5*tr(R);
    k_.correctBoundaryConditions();

    // Register the turbulence production under the name the wall functions
    // look for, "<model>:G". epsilonWallFunction fetches it from the object
    // registry to build the near-wall epsilon, and aborts with
    // "failed lookup of confinementRSM:G" if it is absent. Same construction
    // as LRR.C and EBRSM.C in v2306.
    const volScalarField G(this->GName(), 0.5*mag(tr(P)));

    solveAlpha();
    Lambda_ = confinementLambda();
    Lambda_.correctBoundaryConditions();

    const volScalarField T(Tscale());

    // Buffer-layer dissipation stimulator, Ceps1' = Ceps1 (1 + A1 (1-a^3) G/eps).
    // Manceau (2015) Eq. C.15. Without it epsilon is too small in the buffer
    // layer, k overshoots there, and the length scale L ~ k^{3/2}/eps that sets
    // the blending function comes out wrong - which is exactly the quantity
    // this model's whole near-wall behaviour hangs on.
    const volScalarField a3blend(pow3(alphaEB_));
    const volScalarField Ceps1Prime
    (
        Ceps1_*(scalar(1) + A1_*(scalar(1) - a3blend)
                *G/max(epsilon_, this->epsilonMin_))
    );

    // ---- dissipation rate ------------------------------------------------
    {
        // Let the wall functions set the near-wall epsilon and its matrix
        // rows before the equation is assembled, then keep those rows through
        // the solve. Without updateCoeffs/boundaryManipulate the low-Re
        // condition eps_w = 2 nu k / y^2 is computed and then thrown away.
        epsilon_.boundaryFieldRef().updateCoeffs();
        epsilon_.boundaryFieldRef().template evaluateCoupled<coupledFvPatch>();

        fvScalarMatrix epsEqn
        (
            fvm::ddt(alphaF, rho, epsilon_)
          + fvm::div(this->alphaRhoPhi_, epsilon_)
          - fvm::laplacian(alphaF*rho*Dtensor(T, sigmaEps_), epsilon_)
            // Deferred correction: the same quantity is subtracted implicitly
            // and added back explicitly, so it vanishes at convergence and only
            // conditions the matrix. EB-RSM carries it because the epsilon
            // equation is stiff in the buffer layer.
          + fvm::Sp(alphaF*rho*Cstability_/max(k_, this->kMin_), epsilon_)
         ==
            Ceps1Prime*alphaF*rho*G/T
          - fvm::Sp(Ceps2_*alphaF*rho/T, epsilon_)
          + alphaF*rho*Cstability_*epsilon_/max(k_, this->kMin_)
          + epsilonSource()
        );
        epsEqn.relax();
        fvOptions.constrain(epsEqn);
        epsEqn.boundaryManipulate(epsilon_.boundaryFieldRef());
        epsEqn.solve();
        fvOptions.correct(epsilon_);
        bound(epsilon_, this->epsilonMin_);
    }

    // ---- Reynolds stresses ------------------------------------------------
    const volSymmTensorField phiH(phiHomogeneous(P));
    const volSymmTensorField phiB(phiBlocking());

    // Elliptic-blended dissipation tensor
    const volScalarField a3(pow3(alphaEB_));
    const volSymmTensorField epsIJ
    (
        (scalar(1) - a3)*epsilon_*R/max(k_, this->kMin_)
      + a3*(2.0/3.0)*epsilon_*symmTensor::I
    );

    // Elliptic-blended pressure-strain,  Phi = alpha^3 Phi^H + Phi^B.
    // Phi^H was previously added at full strength right down to the wall.
    // Its quasi-homogeneous slow term is calibrated for homogeneous turbulence
    // and is an order of magnitude larger than Phi^B there, so it swamped the
    // blocking contribution and Lambda could not move the solution. EB-RSM
    // damps the homogeneous part by exactly the same f^3 that appears in the
    // dissipation tensor two lines above; leaving one blended and the other
    // not is internally inconsistent. Matches duct_rsm.m line 177.
    const volSymmTensorField phiTot(a3*phiH + phiB);

    // ---- implicit coefficient for the sinks that are linear in R ----------
    // Every one of these terms is of the form -(coefficient) * R with the
    // coefficient proportional to epsilon/k, which near the wall is very
    // large. Treated explicitly they amplify instead of damping, and the run
    // does not survive it: with the whole right-hand side explicit, all six R
    // components jumped to an initial residual of 1 on the fifth SIMPLE
    // iteration and epsilon reached 1e21 on the sixth.
    //
    // This is a deferred correction: the same quantity is subtracted
    // implicitly and added back explicitly, so at convergence the two cancel
    // exactly and the solution is identical - only the matrix conditioning
    // changes. OpenFOAM's own LRR treats its Rotta term the same way, and it
    // reproduces the SpSlow/SpDiss/SpBlk split of
    // matlab/+solver1d2d/duct_rsm.m, which CLAUDE.md RULE 4 requires this to
    // stay in step with.
    const volScalarField epsOk(epsilon_/max(k_, this->kMin_));
    volScalarField Cslow
    (
        IOobject("Cslow", this->runTime_.timeName(), this->mesh_),
        this->mesh_,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    );
    if (baseModel_ == "LRR")
    {
        Cslow = Clrr1_;
    }
    else
    {
        Cslow =
            Cssg1_/2
          + Cssg1s_*max(Pk, dimensionedScalar(Pk.dimensions(), Zero))
            /max(epsilon_, this->epsilonMin_)/2;
    }
    const volScalarField SpR
    (
        a3*Cslow*epsOk            // homogeneous slow term, damped by alpha^3
      + (scalar(1) - a3)*epsOk    // near-wall dissipation
      + CB_*Lambda_*epsOk         // blocking: weights sum to one, so the total
                                  // linear coefficient is CB*Lambda
    );

    {
        fvSymmTensorMatrix REqn
        (
            fvm::ddt(alphaF, rho, R)
          + fvm::div(this->alphaRhoPhi_, R)
          - fvm::laplacian(alphaF*rho*Dtensor(T, sigmaK_), R)
          + fvm::Sp(alphaF*rho*SpR, R)
         ==
            alphaF*rho*P
          + alphaF*rho*phiTot
          - alphaF*rho*epsIJ
          + alphaF*rho*SpR*R
        );
        REqn.relax();
        fvOptions.constrain(REqn);
        REqn.solve();
        fvOptions.correct(R);
        // Same post-solve treatment LRR/SSG use in v2306. There is no
        // solveRe() in this release; the bounding lives in ReynoldsStress.
        this->boundNormalStress(R);
        this->correctWallShearStress(R);

        // k follows R, and must be bounded before it is used as a denominator
        // anywhere else. EB-RSM does the same at the end of its R solve.
        k_ = 0.5*tr(R);
        bound(k_, this->kMin_);
    }

    correctNut();
}

} // End namespace RASModels
} // End namespace Foam
