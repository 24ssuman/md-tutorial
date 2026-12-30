# Shared JavaScript assets

These scripts are loaded by the static lesson pages in `interactive/`.

- `core.js` provides shared navigation, page controls, plotting helpers, and the `MD.lab` interface used by interactive lessons.
- `physics.js` contains the course's shared molecular-dynamics potentials, integrators, and numerical helpers.
- `water.js` provides the shared water-model engine used by Modules 9 and 11, including electrostatics, rigid-water constraints, and analysis helpers.
- `mbpol.js` evaluates the physics part of MB-pol for Modules 12.1 to 12.4 (geometry-dependent charges, Thole damping, induced dipoles, dispersion, Born–Mayer repulsion, switching functions) from the published equations. It also holds MB-pol polynomial energies for a few scans, calculated with MBX (`../code/mbx_reference.py`); the polynomials themselves are not evaluated in the browser.

Keep reusable lesson code here; module-specific explanations and markup belong in the corresponding HTML page.
