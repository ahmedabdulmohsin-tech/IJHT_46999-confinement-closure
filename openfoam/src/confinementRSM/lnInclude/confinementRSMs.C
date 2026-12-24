/*---------------------------------------------------------------------------*\
  Run-time instantiation of confinementRSM for incompressible flow.

  This follows the pattern OpenFOAM itself uses in
    src/TurbulenceModels/incompressible/turbulentTransportModels/
  which is where LRR, SSG and EBRSM are registered. Including
  "turbulentTransportModels.H" brings in the already-instantiated
  transportModelIncompressibleTurbulenceModel types and the makeRASModel
  macro, so none of it has to be re-declared here.

  The previous version included "incompressibleTransportModel.H" and declared
  the typedefs by hand. That header does not exist in v2306 (the incompressible
  transport model is singlePhaseTransportModel.H), and re-declaring the
  typedefs risks clashing with the ones the library already defines.
\*---------------------------------------------------------------------------*/

#include "turbulentTransportModels.H"
#include "confinementRSM.H"

makeRASModel(confinementRSM);

// ************************************************************************* //
