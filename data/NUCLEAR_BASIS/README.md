# AGAVE nuclear basis library

This directory is independent from the electronic `BASIS` library.  It contains
only the certified PB4/PB5 protonic basis families used by the geometry-centred
`HYDROGEN` model.  PB6 and angular momentum `h` are intentionally unsupported.

Resolution order:

1. `AGAVE_NUCLEAR_BASIS` when explicitly set;
2. `data/NUCLEAR_BASIS/PB45_AGAVE` relative to the executable/current tree;
3. installed share-data paths compiled into the resolver.

The entries are uncontracted and are interpreted as real spherical Gaussian
shells.  The primitive integrator remains Cartesian; AGAVE transforms shell
blocks at the AO boundary.
