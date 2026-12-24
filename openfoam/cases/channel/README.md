# channel case template

Placeholders `@CB@ @PCOMP@ @NEXP@ @NU@ @PR@ @ENDTIME@ @WRITEINT@ @XPROBE@
@ZPROBE@ @DELTA@` are substituted by `foam.write_case`, which errors if any
token is left unresolved.

**Mesh and boundary conditions are not included.** Generate the mesh with
`blockMesh` and write `0/` yourself, or import from an existing OpenFOAM
tutorial. Shipping a half-specified mesh would be worse than shipping none.

`0/alphaEB` needs `fixedValue 0` on every wall patch — that boundary condition
is what makes the elliptic-blending equation do anything.

**Run this case first and compare against `solver1d2d.channel_rsm` at the same
`Retau`.** If they disagree, the C++ is wrong, not the model.
