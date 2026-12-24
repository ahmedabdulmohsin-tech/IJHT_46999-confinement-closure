/*---------------------------------------------------------------------------*\
  confinementRSM

  Confinement-aware Reynolds-stress model: a base homogeneous pressure-strain
  closure (LRR-IP or SSG) plus a multi-wall BLOCKING term phi_ij,B weighted by
  a geometric confinement parameter Lambda.

  =========================== STANDING PHYSICS RULE =========================
  phi_ij,B IS A BLOCKING TERM. IT IS NOT A WALL-REFLECTION / ECHO TERM.

  The Gibson & Launder (1978) wall-reflection term assumes the surface part of
  the pressure fluctuation OPPOSES the volume part. Two independent analyses
  show that is wrong near the wall:
    Manceau, Wang & Laurence (2001)  J. Fluid Mech. 438:307-338
    Gerolymos, Senechal & Vallet (2013) J. Fluid Mech. 720:15-65
  Both find the two parts have the SAME sign and comparable magnitude.

  The mechanism modelled here is kinematic blocking: impermeability suppresses
  the wall-normal fluctuation and redistributes that energy into the
  wall-parallel components. Never flip the sign of blockingSource_ to make it
  "reflect".
  ===========================================================================

  Direction: obtained from grad(alpha) of the elliptic-blending scalar, so the
  closure is wall-normal-free in the sense of Gerolymos & Vallet (2001,
  AIAA J. 39:1833-1842). No precomputed wall-distance vector is used, which
  matters because in a duct corner there is no single wall normal.

  STATUS: NOT COMPILED OR TESTED. Written against the OpenFOAM (ESI) v2306
  ReynoldsStress<...> template API. Treat as a starting point for WP5, verify
  every term against src/TurbulenceModels/turbulenceModels/RAS/LRR and EBRSM
  in your installation, and check it against the MATLAB solver
  (matlab/+solver1d2d/channel_rsm.m) before believing any 3-D result.
\*---------------------------------------------------------------------------*/

#ifndef confinementRSM_H
#define confinementRSM_H

#include "RASModel.H"
#include "ReynoldsStress.H"

namespace Foam
{
namespace RASModels
{

template<class BasicTurbulenceModel>
class confinementRSM
:
    public ReynoldsStress<RASModel<BasicTurbulenceModel>>
{
protected:

    // Base pressure-strain selection: "LRR" or "SSG"
    word baseModel_;

    // ---- base model coefficients -------------------------------------
    dimensionedScalar Clrr1_;
    dimensionedScalar Clrr2_;

    dimensionedScalar Cssg1_;
    dimensionedScalar Cssg1s_;
    dimensionedScalar Cssg2_;
    dimensionedScalar Cssg3_;
    dimensionedScalar Cssg3s_;
    dimensionedScalar Cssg4_;
    dimensionedScalar Cssg5_;

    // ---- dissipation-rate equation -----------------------------------
    dimensionedScalar Ceps1_;
    dimensionedScalar Ceps2_;
    dimensionedScalar sigmaEps_;
    dimensionedScalar sigmaK_;
    dimensionedScalar Cmu_;
    dimensionedScalar Ct_;
    dimensionedScalar CL_;
    dimensionedScalar Ceta_;
    //- Buffer-layer dissipation stimulator, Ceps1' = Ceps1(1 + A1(1-a^3)G/eps)
    dimensionedScalar A1_;
    //- Deferred-correction coefficient on the epsilon equation
    dimensionedScalar Cstability_;

    // ---- confinement blocking term (THE NEW PARAMETERS) --------------
    dimensionedScalar CB_;      // amplitude
    dimensionedScalar pComp_;   // power-mean composition exponent
    dimensionedScalar nExp_;    // exponent on (1 - alpha)

    // ---- wall groups ---------------------------------------------------
    //  Each entry is a list of patch names that act as ONE blocking
    //  direction, e.g.
    //      wallGroups ( ( bottomWall topWall ) ( leftWall rightWall ) );
    //  for a duct. Lambda's power mean is defined over these groups, so with
    //  a single group the composition is inert and the model degrades to a
    //  single-wall closure - correct for a plane channel, wrong for a corner.
    //  If the entry is absent, every wall patch is put in one group and a
    //  warning is issued, because that silently disables the confinement
    //  mechanism this model exists for.
    List<wordList> wallGroups_;

    // ---- fields --------------------------------------------------------
    volScalarField k_;
    volScalarField epsilon_;
    //- Elliptic-blending scalar over ALL walls.
    //  NOT named alpha_: the ReynoldsStress base class already has an alpha_
    //  (the phase fraction), and shadowing it silently redirects every
    //  this->alpha_ in the transport equations to the blending scalar.
    volScalarField alphaEB_;
    volScalarField Lambda_;     // confinement parameter (written for figures)

    //- One elliptic-blending scalar per wall group. These are what carry the
    //  per-direction blocking measures lam_w = (1 - alpha_w)^n.
    PtrList<volScalarField> alphaW_;

    // ---- member functions ---------------------------------------------
    virtual void correctNut();
    virtual void solveAlpha();

    //- Read wallGroups from the dictionary, or fall back to one group
    void initWallGroups();

    //- Solve  alpha - div(L^2 grad alpha) = 1  with alpha = 0 on the given
    //  patches and zero gradient everywhere else
    void solveAlphaField(volScalarField& a, const wordList& dirichletPatches);

    //- Length scale L in the elliptic-blending equation
    tmp<volScalarField> Lscale() const;

    //- Turbulent time scale with the Kolmogorov bound
    tmp<volScalarField> Tscale() const;

    //- Homogeneous pressure-strain, LRR-IP or SSG
    tmp<volSymmTensorField> phiHomogeneous(const volSymmTensorField& P) const;

    //- Confinement-aware blocking contribution phi_ij,B
    tmp<volSymmTensorField> phiBlocking() const;

    //- Confinement parameter from the per-direction blocking measures
    tmp<volScalarField> confinementLambda() const;

    //- Per-wall blocking measure lam_w = 1 - alpha_w^n, clipped to [0,1].
    //  Single definition shared by confinementLambda() and phiBlocking() so
    //  the two cannot drift apart. Mirrors matlab/+model/blocking_measure.m.
    tmp<volScalarField> blockingMeasure(const label w) const;

    //- Daly & Harlow (1970) anisotropic turbulent diffusivity,
    //  D = (Cmu/sigma) tau R + nu I. The isotropic Cmu k T used before is not
    //  what EB-RSM transports R and epsilon with, and the model has to match
    //  it term by term to reduce to EB-RSM at a single wall.
    tmp<volSymmTensorField> Dtensor(const volScalarField& tau,
                                    const dimensionedScalar& sigma) const;

public:

    typedef typename BasicTurbulenceModel::alphaField alphaField;
    typedef typename BasicTurbulenceModel::rhoField rhoField;
    typedef typename BasicTurbulenceModel::transportModel transportModel;

    TypeName("confinementRSM");

    confinementRSM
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

    virtual ~confinementRSM() = default;

    virtual bool read();

    virtual tmp<volScalarField> k() const { return k_; }
    virtual tmp<volScalarField> epsilon() const { return epsilon_; }
    virtual tmp<volScalarField> Lambda() const { return Lambda_; }

    virtual tmp<fvScalarMatrix> kSource() const;
    virtual tmp<fvScalarMatrix> epsilonSource() const;

    virtual void correct();
};

} // End namespace RASModels
} // End namespace Foam

#ifdef NoRepository
    #include "confinementRSM.C"
#endif

#endif
