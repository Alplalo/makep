# What comes from others

makep is under the [AGPL 3](LICENSE), or a later version. These parts come from other programs or follow them, and keep their own licence.

| Where | What | Licence |
|---|---|---|
| `core_37/vendor/3Dmol-min.js` | [3Dmol.js](https://github.com/3dmol/3Dmol.js) 2.4.2, as published. The reports carry it inside | BSD 3-Clause, in `core_37/vendor/3Dmol-LICENSE.txt` |
| `manual/formulas.json`, and the formulas in `manual/makep_manual.html` and `.pdf` | Drawn by [MathJax](https://github.com/mathjax/MathJax-src) 3.2.2, with the shapes of its fonts | Apache 2.0, in `manual/MathJax-LICENSE.txt` |
| `prog_jobs/lcpo.py` | Follows the LCPO surface of [cpptraj](https://github.com/Amber-MD/cpptraj) (`Action_Surf`), rewritten with numpy and scipy | GPL 3, in `LICENSES/GPL-3.0.txt` |
| `prog_jobs/lj1264.py` | Follows `add12_6_4` of [ParmEd](https://github.com/ParmEd/ParmEd) | From LGPL 2.1 or later, here under the GPL 3, in `LICENSES/GPL-3.0.txt` |
| `prog_jobs/propka_rapido.py` | Calls [PROPKA](https://github.com/jensengroup/propka) 3.5.1 with only the atoms that count. Four of its loops follow the ones of PROPKA | From LGPL 2.1, here under the GPL 3, in `LICENSES/GPL-3.0.txt` |

Amber, AmberTools, PROPKA, pdb2pqr, packmol-memgen, fpocket, xTB, GROMACS, Gaussian and ORCA are not here. makep calls the ones you have installed, each under its own licence.
