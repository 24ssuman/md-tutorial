# Interactive course site

Static web pages for the whole tutorial; no build step. Serve this folder with any static web server (see the repository README).

- `index.html` — course home with the module list and progress.
- `01-intro.html` … `08-lj-fluid.html` — the eight core modules (Module 8 ends with a recreation of Rahman's 1964 argon simulation).
- `09-water-model.html`, `10-water-models.html`, `12-water-properties.html` — the water track: bonded terms and the SPC family, a survey of water models, and computing water properties against experiment.
- `11-mb-pol.html`, `11b-mbnrg-physics.html`, `11c-mbnrg-pips.html`, `11d-mbnrg-fitting.html`, `11e-mbpol-experiment.html`, `11f-mbx-ase.html` — the MB-pol track, Modules 12.1 to 12.6: MB-nrg models and MB-pol (key idea, physics part, PIPs and PIFS, training, comparison with experiment, MBX with ASE).
- File names keep an older numbering so that existing links work: Module 11 is `12-water-properties.html` and Modules 12.1 to 12.6 are the `11…` files. The number shown on the site is `num` in `assets/js/core.js`.
- `s1-choosing-cvs.html`, `s2-wham.html`, `s3-pme.html` — the three supplements (choosing collective variables, WHAM, and Particle Mesh Ewald in detail, which holds the PME algorithm and 2D grid lab moved out of Module 3).
- `assets/css/style.css` — design tokens, layout and component styles (light and dark).
- `assets/js/physics.js` — JavaScript ports of the potentials, integrators and WHAM solver, plus array helpers.
- `assets/js/core.js` — page shell (navigation, presentation mode, quizzes, tabs), Plotly wrapper and the `MD.lab` interactive-panel framework.
- `assets/js/water.js` — browser water engine (rigid SPC/SPC-E and flexible SPC/Fw, Ewald sum, SHAKE/RATTLE, thermostat, RDF, hydrogen bonds), used by Modules 9 and 11.
- `assets/js/mbpol.js` — physics part of MB-pol and stored polynomial scans, used by Modules 12.1 to 12.4.
- `assets/code/` — the Python (ASE) scripts behind the printed code cells of Modules 8, 9 and 11 and the MBX scripts behind the numbers of Modules 12.1 to 12.6, with their own README.
- `assets/favicon.svg` — site icon.

KaTeX, highlight.js and Plotly are loaded from public CDNs.
