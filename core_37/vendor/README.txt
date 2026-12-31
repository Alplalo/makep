Code of others that makep report puts inside its HTML (the report works without network).

3Dmol-min.js
    3Dmol.js 2.4.2, the minified build, as published: no change.
    Origin:  npm package 3dmol@2.4.2, file build/3Dmol-min.js
             https://registry.npmjs.org/3dmol/-/3dmol-2.4.2.tgz
             https://github.com/3dmol/3Dmol.js
    sha256:  06b6d2fc7d418e8bef62a32cca44373ff21b2b787bd377613dd4039394a4e9ff
    License: BSD-3-Clause (3Dmol-LICENSE.txt: the LICENSE of the package and, after it, the notices of
             build/3Dmol-min.js.LICENSE.txt)
    Used by: core_37/tarjeta_interacciones.py (the 3D view of the representative frame of the interactions card)
    Cite:    Rego N., Koes D. 3Dmol.js: molecular visualization with WebGL. Bioinformatics 2015, 31, 1322-1324.

To update it: replace the file with the build of the new version, and this note (version, origin, sha256) and
VERSION_3DMOL and SHA256_3DMOL of tarjeta_interacciones.py with it. The three have to agree.
