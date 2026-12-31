# Copyright (C) 2025-2026 Albert Plazas López
# SPDX-License-Identifier: AGPL-3.0-or-later

"""
methods.txt de makep system build: un borrador de la preparación del sistema para la sección de métodos de un
artículo, con lo que se montó (system.json, review.json, los parámetros de makep) y las referencias de cada cosa.
Un párrafo por línea (para pegarlo en un editor) y las referencias numeradas al final. Describe qué se hizo, no por
qué: hay que leerlo y adaptarlo.
"""

import json
import os
import re
from types import SimpleNamespace

from utils import MODIFICADOS, MODIFICADOS_AMBER, leer_numeracion, sin_comentarios_namelist
import utils
from sistema_utils import (ADITIVOS, MOTIVO_ADITIVO, carpeta_parametros, espin_ion, pka_del_estado, review_del_build,
                           texto_estereo)

# Referencias: clave -> texto. Se numeran en el orden en que se citan
REFERENCIAS = {
    "ff19SB": "Tian C. et al. ff19SB: amino-acid-specific protein backbone parameters trained against quantum "
              "mechanics energy surfaces in solution. J. Chem. Theory Comput. 2020, 16, 528-552.",
    "ff14SB": "Maier J. A. et al. ff14SB: improving the accuracy of protein side chain and backbone parameters from "
              "ff99SB. J. Chem. Theory Comput. 2015, 11, 3696-3713.",
    "ff15ipq": "Debiec K. T. et al. Further along the road less traveled: AMBER ff15ipq, an original protein force field "
               "built on a self-consistent physical model. J. Chem. Theory Comput. 2016, 12, 3926-3947.",
    "opc": "Izadi S., Anandakrishnan R., Onufriev A. V. Building water models: a different approach. J. Phys. Chem. "
           "Lett. 2014, 5, 3863-3871.",
    "opc3": "Izadi S., Onufriev A. V. Accuracy limit of rigid 3-point water models. J. Chem. Phys. 2016, 145, 074501.",
    "tip3p": "Jorgensen W. L. et al. Comparison of simple potential functions for simulating liquid water. J. Chem. "
             "Phys. 1983, 79, 926-935.",
    "spce": "Berendsen H. J. C., Grigera J. R., Straatsma T. P. The missing term in effective pair potentials. J. Phys. "
            "Chem. 1987, 91, 6269-6271.",
    "spceb": "Takemura K., Kitao A. Water model tuning for improved reproduction of rotational diffusion and NMR "
             "spectral density. J. Phys. Chem. B 2012, 116, 6279-6287.",
    "tip4pew": "Horn H. W. et al. Development of an improved four-site water model for biomolecular simulations: "
               "TIP4P-Ew. J. Chem. Phys. 2004, 120, 9665-9678.",
    "fb": "Wang L.-P., Martinez T. J., Pande V. S. Building force fields: an automatic, systematic, and reproducible "
          "approach. J. Phys. Chem. Lett. 2014, 5, 1885-1891.",
    "jc": "Joung I. S., Cheatham T. E. Determination of alkali and halide monovalent ion parameters for use in "
          "explicitly solvated biomolecular simulations. J. Phys. Chem. B 2008, 112, 9020-9041.",
    "lm_opc": "Sengupta A. et al. Parameterization of monovalent ions for the OPC3, OPC, TIP3P-FB, and TIP4P-FB water "
              "models. J. Chem. Inf. Model. 2021, 61, 869-880.",
    "li2020": "Li Z., Song L. F., Li P., Merz K. M. Systematic parametrization of divalent metal ions for the OPC3, OPC, "
              "TIP3P-FB, and TIP4P-FB water models. J. Chem. Theory Comput. 2020, 16, 4429-4442.",
    "li2021": "Li Z., Song L. F., Li P., Merz K. M. Parametrization of trivalent and tetravalent metal ions for the OPC3, "
              "OPC, TIP3P-FB, and TIP4P-FB water models. J. Chem. Theory Comput. 2021, 17, 2342-2354.",
    "li2013": "Li P., Roberts B. P., Chakravorty D. K., Merz K. M. Rational design of particle mesh Ewald compatible "
              "Lennard-Jones parameters for +2 metal cations in explicit solvent. J. Chem. Theory Comput. 2013, 9, "
              "2733-2748.",
    "li2015a": "Li P., Song L. F., Merz K. M. Systematic parameterization of monovalent ions employing the nonbonded "
               "model. J. Chem. Theory Comput. 2015, 11, 1645-1657.",
    "li2014": "Li P., Merz K. M. Taking into account the ion-induced dipole interaction in the nonbonded model of "
              "ions. J. Chem. Theory Comput. 2014, 10, 289-297.",
    "li2015b": "Li P., Song L. F., Merz K. M. Parameterization of highly charged metal ions using the 12-6-4 LJ-type "
               "nonbonded model in explicit water. J. Phys. Chem. B 2015, 119, 883-895.",
    "gaff": "Wang J. et al. Development and testing of a general amber force field. J. Comput. Chem. 2004, 25, "
            "1157-1174.",
    "am1bcc2000": "Jakalian A., Bush B. L., Jack D. B., Bayly C. I. Fast, efficient generation of high-quality atomic "
                  "charges. AM1-BCC model: I. Method. J. Comput. Chem. 2000, 21, 132-146.",
    "am1bcc": "Jakalian A., Jack D. B., Bayly C. I. Fast, efficient generation of high-quality atomic charges. AM1-BCC "
              "model: II. Parameterization and validation. J. Comput. Chem. 2002, 23, 1623-1641.",
    "resp": "Bayly C. I. et al. A well-behaved electrostatic potential based method using charge restraints for "
            "deriving atomic charges: the RESP model. J. Phys. Chem. 1993, 97, 10269-10280.",
    "mk": "Besler B. H., Merz K. M., Kollman P. A. Atomic charges derived from semiempirical methods. J. Comput. Chem. "
          "1990, 11, 431-439.",
    "singh_kollman": "Singh U. C., Kollman P. A. An approach to computing electrostatic charges for molecules. J. Comput. "
                     "Chem. 1984, 5, 129-145.",
    "b3lyp": "Becke A. D. Density-functional thermochemistry. III. The role of exact exchange. J. Chem. Phys. 1993, 98, "
             "5648-5652.",
    "lyp": "Lee C., Yang W., Parr R. G. Development of the Colle-Salvetti correlation-energy formula into a functional of "
           "the electron density. Phys. Rev. B 1988, 37, 785-789.",
    "b3lyp_stephens": "Stephens P. J., Devlin F. J., Chabalowski C. F., Frisch M. J. Ab initio calculation of vibrational "
                      "absorption and circular dichroism spectra using density functional force fields. J. Phys. Chem. "
                      "1994, 98, 11623-11627.",
    "g16": "Frisch M. J. et al. Gaussian 16. Gaussian, Inc., Wallingford CT, 2016.",
    "orca": "Neese F. Software update: the ORCA program system, version 6.0. WIREs Comput. Mol. Sci. 2025, 15, e70019.",
    "rijcosx": "Neese F., Wennmohs F., Hansen A., Becker U. Efficient, approximate and parallel Hartree-Fock and hybrid "
               "DFT calculations. A 'chain-of-spheres' algorithm for the Hartree-Fock exchange. Chem. Phys. 2009, 356, "
               "98-109.",
    "mcpb": "Li P., Merz K. M. MCPB.py: a Python based metal center parameter builder. J. Chem. Inf. Model. 2016, 56, "
            "599-604.",
    "seminario": "Seminario J. M. Calculation of intramolecular force fields from second-derivative tensors. Int. J. "
                 "Quantum Chem. 1996, 60, 1271-1277.",
    "ezaff": "Yu Z., Li P., Merz K. M. Extended zinc AMBER force field (EZAFF). J. Chem. Theory Comput. 2018, 14, "
             "242-254.",
    "pdb2pqr": "Jurrus E. et al. Improvements to the APBS biomolecular solvation software suite. Protein Sci. 2018, 27, "
               "112-128.",
    "scipy": "Virtanen P. et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat. Methods "
             "2020, 17, 261-272.",
    "propka": "Olsson M. H. M. et al. PROPKA3: consistent treatment of internal and surface residues in empirical pKa "
              "predictions. J. Chem. Theory Comput. 2011, 7, 525-537.",
    "lipid21": "Dickson C. J., Walker R. C., Gould I. R. Lipid21: complex lipid membrane simulations with AMBER. J. "
               "Chem. Theory Comput. 2022, 18, 1726-1736.",
    "memgen": "Schott-Verdugo S., Gohlke H. PACKMOL-Memgen: a simple-to-use, generalized workflow for membrane-protein-"
              "lipid-bilayer system building. J. Chem. Inf. Model. 2019, 59, 2522-2528.",
    "sltcap": "Schmit J. D., Kariyawasam N. L., Needham V., Smith P. E. SLTCAP: a simple method for calculating the "
              "number of ions needed for MD simulation. J. Chem. Theory Comput. 2018, 14, 1823-1827.",
    "packmol": "Martinez L., Andrade R., Birgin E. G., Martinez J. M. PACKMOL: a package for building initial "
               "configurations for molecular dynamics simulations. J. Comput. Chem. 2009, 30, 2157-2164.",
    "opm": "Lomize M. A. et al. OPM database and PPM web server: resources for positioning of proteins in membranes. "
           "Nucleic Acids Res. 2012, 40, D370-D376.",
    "phosaa": "Homeyer N., Horn A. H. C., Lanig H., Sticht H. AMBER force-field parameters for phosphorylated amino "
              "acids in different protonation states: phosphoserine, phosphothreonine, phosphotyrosine, and "
              "phosphohistidine. J. Mol. Model. 2006, 12, 281-289.",
    "phosaa19": "Raguette L. E., Cuomo A. E., Belfon K. A. A., Tian C., Hazoglou V., Witek G., Telehany S. M., Wu Q., "
                "Simmerling C. phosaa14SB and phosaa19SB: Updated Amber force field parameters for phosphorylated "
                "amino acids. J. Chem. Theory Comput. 2024, doi:10.1021/acs.jctc.4c00732.",
    "hmr": "Hopkins C. W. et al. Long-time-step molecular dynamics through hydrogen mass repartitioning. J. Chem. "
           "Theory Comput. 2015, 11, 1864-1874.",
    "amber": "Case D. A. et al. AmberTools. J. Chem. Inf. Model. 2023, 63, 6183-6191.",
    "shake": "Ryckaert J.-P., Ciccotti G., Berendsen H. J. C. Numerical integration of the cartesian equations of motion "
             "of a system with constraints: molecular dynamics of n-alkanes. J. Comput. Phys. 1977, 23, 327-341.",
    "pme": "Darden T., York D., Pedersen L. Particle mesh Ewald: an N log(N) method for Ewald sums in large systems. J. "
           "Chem. Phys. 1993, 98, 10089-10092.",
    "langevin": "Loncharich R. J., Brooks B. R., Pastor R. W. Langevin dynamics of peptides: the frictional dependence of "
                "isomerization rates of N-acetylalanyl-N'-methylamide. Biopolymers 1992, 32, 523-535.",
    "berendsen": "Berendsen H. J. C., Postma J. P. M., van Gunsteren W. F., DiNola A., Haak J. R. Molecular dynamics with "
                 "coupling to an external bath. J. Chem. Phys. 1984, 81, 3684-3690.",
    "montecarlo": "Aqvist J., Wennerstrom P., Nervall M., Bjelic S., Brandsdal B. O. Molecular dynamics simulations of "
                  "water and biomolecules with a Monte Carlo constant pressure algorithm. Chem. Phys. Lett. 2004, 384, "
                  "288-294.",
    "pmemd_cuda": "Salomon-Ferrer R., Gotz A. W., Poole D., Le Grand S., Walker R. C. Routine microsecond molecular "
                  "dynamics simulations with AMBER on GPUs. 2. Explicit solvent particle mesh Ewald. J. Chem. Theory "
                  "Comput. 2013, 9, 3878-3888.",
    "gfn2": "Bannwarth C., Ehlert S., Grimme S. GFN2-xTB: an accurate and broadly parametrized self-consistent "
            "tight-binding quantum chemical method with multipole electrostatics and density-dependent dispersion "
            "contributions. J. Chem. Theory Comput. 2019, 15, 1652-1671.",
    # los análisis (texto_analisis)
    "amadei": "Amadei A., Linssen A. B. M., Berendsen H. J. C. Essential dynamics of proteins. Proteins 1993, 17, "
              "412-425.",
    "kabsch": "Kabsch W. A solution for the best rotation to relate two sets of vectors. Acta Crystallogr. A 1976, "
              "32, 922-923.",
    "kmeans": "Lloyd S. P. Least squares quantization in PCM. IEEE Trans. Inf. Theory 1982, 28, 129-137.",
    "kmeanspp": "Arthur D., Vassilvitskii S. k-means++: the advantages of careful seeding. Proc. 18th ACM-SIAM Symp. "
                "Discrete Algorithms 2007, 1027-1035.",
    "silhouette": "Rousseeuw P. J. Silhouettes: a graphical aid to the interpretation and validation of cluster "
                  "analysis. J. Comput. Appl. Math. 1987, 20, 53-65.",
    "welch": "Welch B. L. The generalization of Student's problem when several different population variances are "
             "involved. Biometrika 1947, 34, 28-35.",
    "cpptraj": "Roe D. R., Cheatham T. E. PTRAJ and CPPTRAJ: software for processing and analysis of molecular "
               "dynamics trajectory data. J. Chem. Theory Comput. 2013, 9, 3084-3095.",
    "chodera": "Chodera J. D. A simple method for automated equilibration detection in molecular simulations. J. Chem. "
               "Theory Comput. 2016, 12, 1799-1805.",
    "flyvbjerg": "Flyvbjerg H., Petersen H. G. Error estimates on averages of correlated data. J. Chem. Phys. 1989, "
                 "91, 461-466.",
    "lee2011": "Lee R. M., Conduit G. J., Nemec N., Lopez Rios P., Drummond N. D. Strategies for improving the "
               "efficiency of quantum Monte Carlo calculations. Phys. Rev. E 2011, 83, 066706.",
    "lcpo": "Weiser J., Shenkin P. S., Still W. C. Approximate atomic surfaces from linear combinations of pairwise "
            "overlaps (LCPO). J. Comput. Chem. 1999, 20, 217-230.",
    "mmpbsa": "Miller B. R., McGee T. D., Swails J. M., Homeyer N., Gohlke H., Roitberg A. E. MMPBSA.py: an efficient "
              "program for end-state free energy calculations. J. Chem. Theory Comput. 2012, 8, 3314-3321.",
    "hct": "Hawkins G. D., Cramer C. J., Truhlar D. G. Pairwise solute descreening of solute charges from a dielectric "
           "medium. Chem. Phys. Lett. 1995, 246, 122-129.",
    "obc": "Onufriev A., Bashford D., Case D. A. Exploring protein native states and large-scale conformational "
           "changes with a modified generalized Born model. Proteins 2004, 55, 383-394.",
    "gbn": "Mongan J., Simmerling C., McCammon J. A., Case D. A., Onufriev A. Generalized Born model with a simple, "
           "robust molecular volume correction. J. Chem. Theory Comput. 2007, 3, 156-169.",
    "gbn2": "Nguyen H., Roe D. R., Simmerling C. Improved generalized Born solvent model parameters for protein "
            "simulations. J. Chem. Theory Comput. 2013, 9, 2020-2034.",
    "dssp": "Kabsch W., Sander C. Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded "
            "and geometrical features. Biopolymers 1983, 22, 2577-2637.",
    "gromacs": "Abraham M. J. et al. GROMACS: high performance molecular simulations through multi-level parallelism "
               "from laptops to supercomputers. SoftwareX 2015, 1-2, 19-25.",
    "mcdonald": "McDonald I. K., Thornton J. M. Satisfying hydrogen bonding potential in proteins. J. Mol. Biol. "
                "1994, 238, 777-793.",
    "barlow": "Barlow D. J., Thornton J. M. Ion-pairs in proteins. J. Mol. Biol. 1983, 168, 867-885.",
    "gallivan": "Gallivan J. P., Dougherty D. A. Cation-pi interactions in structural biology. Proc. Natl. Acad. "
                "Sci. USA 1999, 96, 9459-9464.",
    "auffinger": "Auffinger P., Hays F. A., Westhof E., Ho P. S. Halogen bonds in biological molecules. Proc. Natl. "
                 "Acad. Sci. USA 2004, 101, 16789-16794.",
    "debiec": "Debiec K. T., Gronenborn A. M., Chong L. T. Evaluating the strength of salt bridges: a comparison of "
              "current biomolecular force fields. J. Phys. Chem. B 2014, 118, 6561-6569.",
    "mdpocket": "Schmidtke P., Bidon-Chanal A., Luque F. J., Barril X. MDpocket: open-source cavity detection and "
                "characterization on molecular dynamics trajectories. Bioinformatics 2011, 27, 3276-3285.",
    "pykvfinder": "Guerra J. V. S., Ribeiro-Filho H. V., Jara G. E., Bortot L. O., Pereira J. G. C., Lopes-de-Oliveira "
                  "P. S. pyKVFinder: an efficient and integrable Python package for biomolecular cavity detection and "
                  "characterization in data science. BMC Bioinformatics 2021, 22, 607.",
    "bondi": "Bondi A. van der Waals volumes and radii. J. Phys. Chem. 1964, 68, 441-451.",
    "shrake": "Shrake A., Rupley J. A. Environment and exposure to solvent of protein atoms. Lysozyme and insulin. "
              "J. Mol. Biol. 1973, 79, 351-371.",
    "kyte": "Kyte J., Doolittle R. F. A simple method for displaying the hydropathic character of a protein. J. Mol. "
            "Biol. 1982, 157, 105-132.",
    "bretherton": "Bretherton C. S., Widmann M., Dymnikov V. P., Wallace J. M., Bladé I. The effective number of "
                  "spatial degrees of freedom of a time-varying field. J. Climate 1999, 12, 1990-2009.",
    "young": "Young T., Abel R., Kim B., Berne B. J., Friesner R. A. Motifs for molecular recognition exploiting "
             "hydrophobic enclosure in protein-ligand binding. Proc. Natl. Acad. Sci. USA 2007, 104, 808-813.",
    "impey": "Impey R. W., Madden P. A., McDonald I. R. Hydration and mobility of ions in solution. J. Phys. Chem. "
             "1983, 87, 5071-5083.",
    "rowland": "Rowland R. S., Taylor R. Intermolecular nonbonded contact distances in organic crystal structures: "
               "comparison with distances expected from van der Waals radii. J. Phys. Chem. 1996, 100, 7384-7391.",
}
# De dónde salen los parámetros de cada ion (el comentario de su línea en el frcmod de Amber, system.json
# "parametros_iones") -> la referencia. Uno que no esté aquí se cita con ese texto
CITAS_IONES = [(r"Sengupta et al\.,? JCIM, 2021", "lm_opc"), (r"Li et al\.,? JCTC, 2020, 16, 4429", "li2020"),
               (r"Li et al\.,? JCTC, 2021, 17, 2342", "li2021"), (r"Li et al\.,? JCTC, 2013, 9, 2733", "li2013"),
               (r"Li et al\.,? JCTC, 2015, 11, 1645", "li2015a"), (r"Li et al\.,? JPCB, 2015, 119, 883", "li2015b"),
               (r"Li and Merz,? JCTC, 2014, 10, 289", "li2014"), (r"Joung & Cheatham", "jc")]
CAMPO = {"ff19SB": "ff19SB", "ff14SB": "ff14SB", "ff14SBonlysc": "ff14SB", "ff15ipq": "ff15ipq"}
AGUA = {"opc": ("OPC", "opc", "lm_opc"), "opc3": ("OPC3", "opc3", "lm_opc"), "tip3p": ("TIP3P", "tip3p", "jc"),
        "spce": ("SPC/E", "spce", "jc"), "spceb": ("SPC/Eb", "spceb", "jc"), "tip4pew": ("TIP4P-Ew", "tip4pew", "jc"), "fb3": ("TIP3P-FB", "fb", "lm_opc"),
        "fb4": ("TIP4P-FB", "fb", "lm_opc")}
METODO_PDB = {"X-RAY DIFFRACTION": "X-ray", "ELECTRON MICROSCOPY": "cryo-EM", "SOLUTION NMR": "NMR",
              "SOLID-STATE NMR": "solid-state NMR", "NEUTRON DIFFRACTION": "neutron diffraction"}


class _Citas:
    """Numera las referencias en el orden en que se citan: cita('ff19SB') -> ' [1]'"""

    def __init__(self):
        self.orden = []

    def __call__(self, *claves):
        for k in claves:
            if k not in self.orden:
                self.orden.append(k)
        return " [" + ", ".join(str(self.orden.index(k) + 1) for k in claves) + "]"

    def referencias(self):
        """Las líneas de la lista de referencias ('[1] Tian C. et al. ...'): una clave que no está en REFERENCIAS es
        el texto de la cita"""
        return [f"[{i}] {REFERENCIAS.get(k, k)}" for i, k in enumerate(self.orden, start=1)]


def _n(x):
    return f"{x:,}" if isinstance(x, int) else str(x)


def _y(lista):
    lista = list(lista)
    return lista[0] if len(lista) == 1 else ", ".join(lista[:-1]) + " and " + lista[-1]


def _version(v, programa=""):
    """' (version 3.7.1)' o '' (sin versión apuntada: un build de antes)"""
    return f" ({programa}version {v})" if v else ""


def lista_claves(claves, maximo=40):
    """'A:94, A:96 and B:12' (como mucho maximo: 'A:94, ... and 12 more')"""
    claves = list(claves)
    if len(claves) > maximo:
        return ", ".join(claves[:maximo]) + f" and {len(claves) - maximo} more"
    return _y(claves)


def clave_ion(texto):
    """'Li et al., JCTC, 2020, 16, 4429' -> 'li2020' (o el texto si no es uno de CITAS_IONES)"""
    return next((k for patron, k in CITAS_IONES if re.search(patron, texto)), texto)


# El núcleo de los clusters (sistema_utils.CLUSTERS) para escribir su carga: [4Fe-4S]2+
NUCLEO = {"SF4": "[4Fe-4S]", "FES": "[2Fe-2S]", "F3S": "[3Fe-4S]"}


def nombre_carga(resn, q):
    """'[4Fe-4S]2+', 'Zn2+', 'Cu+'. De un ion, el elemento sin las cifras del código del PDB (FE2, CU1, 3CO, PT4: antes
    'Fe22+', 'Cu1+')"""
    signo = "+" if q > 0 else "-" if q < 0 else ""
    numero = "" if abs(q) == 1 else f"{abs(q):g}"
    el = re.sub(r"\d", "", resn or "") or resn
    base = NUCLEO.get(resn) or (el[0] + el[1:].lower() if el else "?")
    return f"{base}{numero}{signo}"


def leer_json(ruta):
    """El JSON de ruta, o {} (utils.leer_json)"""
    return utils.leer_json(ruta, {})


def texto_iones(parametros, defecto, cita):
    """', with the ion parameters for this water model (Na+ and Cl- [5], Mg2+ [6])': los de cada ion, de dónde los
    tomó tleap (system.json "parametros_iones"). Un build de antes sin ellos: la referencia del agua (defecto)"""
    if not parametros:
        return f", with the ion parameters for this water model{cita(defecto)}" if defecto else ""
    grupos = {}
    for tipo, de in sorted(parametros.items(), key=lambda x: ("-" in x[0], x[0])):  # los cationes primero
        conjunto = re.match(r"([\w-]+) set\b", de)  # 'CM set: Li et al., ...' (citas_iones, desde el 24/10/2026)
        grupos.setdefault((clave_ion(de), conjunto.group(1) if conjunto else None), []).append(tipo)
    return ", with the ion parameters for this water model (" + ", ".join(
        f"{_y(tipos)}{f' ({c} set)' if c else ''}{cita(k)}" for (k, c), tipos in grupos.items()) + ")"


def texto_empiricos(st, cita):
    """'The 6 angle force constants of the site with a negative Seminario average were set to ...' de un sitio con
    angulos_empiricos en site.json (metales.angulos_empiricos), '' si ninguno"""
    cambios = st.get("angulos_empiricos") or []
    if not cambios:
        return ""
    neg = sum(1 for c in cambios if c["por_que"] == "negative")
    bajo = len(cambios) - neg
    texto = _y(([f"the {neg} angle force constant{'s' if neg > 1 else ''} of the site with a negative Seminario "
                 "average"] if neg else []) + ([f"the {bajo} below the empirical value"] if bajo else []))
    return (texto[0].upper() + texto[1:] + f" {'were' if len(cambios) > 1 else 'was'} set to the empirical values of "
            f"MCPB.py{cita('ezaff')} (35 kcal/mol/rad² with the metal at the vertex, 70 with S and 50 with N or O at "
            "the vertex).")


def etiqueta_espin_sitio(rec, multiplicidad):
    """'(low spin)' si la multiplicidad está por debajo de la de alto espín de sus metales, '(high spin)' si es esa y
    alguno tiene otro estado (d4-d8), '' si solo hay uno (Cu2+). Antes por listas de elementos: un Fe3+ con
    multiplicity=2 (la nitrilo hidratasa de Fe) salía "high spin"."""
    alto, dos = 0, False
    for t in rec.get("sitios", []):
        a, d = espin_ion(re.sub(r"\d", "", t["resn"]), t.get("carga") or 0)  # 3CO, FE2, PT4 -> su elemento
        alto, dos = alto + a, dos or d
    if not multiplicidad:
        return ""
    if multiplicidad - 1 < alto:
        return "(low spin)"
    return "(high spin)" if dos else ""


def _texto_inicio(tx):
    """La configuración, el review del build y las citas"""
    carpeta, salida = tx.carpeta, tx.salida
    c = salida["configuracion"]
    g = c["general"]
    # el review del PDB del build (por su sha256), y lo que dice de la protonación solo si system.conf es suyo
    revision, de_conf = review_del_build(carpeta, salida.get("pdb") or g.get("pdb"))
    fte = revision.get("fuente") or {}
    cita = _Citas()
    parrafos = []
    tx.c, tx.cita, tx.de_conf, tx.fte, tx.g, tx.parrafos, tx.revision = c, cita, de_conf, fte, g, parrafos, revision


def texto_uniprot(carpeta, accesos):
    """'UniProt P01116 (entry version 271, 2026-11-04)' de las entradas que bajó el portal a 00_source/uniprot/ (su
    entryAudit: la entrada cambia con las anotaciones, y con ella los extremos y los sitios que usa el review). Sin el
    fichero, solo el acceso"""
    raiz = os.path.dirname(carpeta_parametros(carpeta))
    partes = []
    for acceso in accesos:
        try:
            with open(os.path.join(raiz, "00_source", "uniprot", f"{acceso}.json")) as f:
                audit = json.load(f).get("entryAudit") or {}
        except (OSError, ValueError, AttributeError):
            audit = {}
        v, fecha = audit.get("entryVersion"), audit.get("lastAnnotationUpdateDate")
        partes.append(acceso + (f" (entry version {v}" + (f", {fecha}" if fecha else "") + ")" if v else ""))
    return "UniProt " + _y(partes) if partes else ""


def _texto_estructura(tx):
    """El párrafo de la estructura: de dónde sale, lo que se cambió, lo que no entra y las aguas del cristal"""
    c, cita, fte, g, salida = tx.c, tx.cita, tx.fte, tx.g, tx.salida
    # la estructura y lo que se cambió
    p = []
    codigo = fte.get("codigo")
    trasplante = salida.get("trasplante") or {}
    uniprot = fte.get("uniprot") or []
    if fte.get("modelo"):
        programa = " ".join(x for x in (fte.get("modelo_programa"), fte.get("modelo_version")) if x)
        p.append(f"The starting structure was a predicted model ({trasplante.get('modelo') or g['pdb']}"
                 + (f", {programa}" if programa else "")
                 + (f", {texto_uniprot(tx.carpeta, uniprot)}" if uniprot else "") + ")")
    elif codigo:
        metodo = METODO_PDB.get((fte.get("metodo") or "").upper(), (fte.get("metodo") or "").lower())
        res = fte.get("resolucion")
        res = f", {res:g} Å" if isinstance(res, (int, float)) else ""
        if fte.get("modelos"):  # un conjunto de RMN: qué modelo y por qué, y en qué muestra
            p.append(f"The starting structure was {texto_nmr(fte, g, codigo, metodo)}")
        else:
            p.append(f"The starting structure was the PDB entry {codigo}" + (f" ({metodo}{res})" if metodo else ""))
    else:
        p.append(f"The starting structure was {g['pdb']}")
    if g.get("chains", "all") != "all":
        p[-1] += f", chain{'s' if ',' in g['chains'] else ''} {g['chains']}"
    p[-1] += "."
    if uniprot and not fte.get("modelo"):  # la versión de la entrada (la del modelo predicho va en su paréntesis)
        p.append(f"Where each protein starts and ends and its annotated sites were taken from "
                 f"{texto_uniprot(tx.carpeta, uniprot)}.")
    propias = [x for x in trasplante.get("copias") or [] if codigo and x["plantilla"].upper() == codigo.upper()]
    if propias:  # --transplant oligomer=<esta entrada>:<n>: el ensamblaje con la simetría del cristal (5VWV:2)
        nuevas = [x["cadena"] for x in propias]
        p.append(f"Chain{'s' if len(nuevas) > 1 else ''} {_y(nuevas)}, "
                 + ("copies" if len(nuevas) > 1 else "a copy") + " of chain"
                 + ("s " if len({x['de'] for x in propias}) > 1 else " ")
                 + _y(list(dict.fromkeys(x["de"] for x in propias)))
                 + f" with their crystal waters, {'were' if len(nuevas) > 1 else 'was'} generated with the crystal "
                 f"symmetry of the entry to build its biological assembly {propias[0].get('ensamblaje') or ''}"
                 .rstrip() + ".")
    for x in trasplante.get("copias") or []:
        if x in propias:
            continue
        de = f"the PDB entry {x['plantilla']}" if re.fullmatch(r"[0-9][A-Z0-9]{3}", x["plantilla"]) else x["plantilla"]
        p.append(f"Chain {x['cadena']}, the other copy of the oligomer, was built as a copy of chain {x['de']} placed "
                 f"as in the biological assembly of {de} (chain {x['de']} superposed on it with a CA RMSD of "
                 f"{x['rmsd_cadena']:.2f} Å).")
    colocados = trasplante.get("colocados") or []
    for plantilla in dict.fromkeys(x["plantilla"] for x in colocados):
        suyos = [x for x in colocados if x["plantilla"] == plantilla]
        rmsd = max(x["rmsd"] for x in suyos)
        laterales = [f"{y['resn']} {y['clave']}" for x in suyos for y in x.get("laterales") or []]
        de = f"the PDB entry {plantilla}" if re.fullmatch(r"[0-9][A-Z0-9]{3}", plantilla) else plantilla
        cuenta = {}
        for x in suyos:
            cuenta[x["resn"]] = cuenta.get(x["resn"], 0) + 1
        nombres = [r if n == 1 else f"{n} copies of {r}" for r, n in cuenta.items()]
        p.append(f"{_y(nombres)}, absent from it, {'were' if len(suyos) > 1 else 'was'} placed "
                 f"from {de} by superposing the backbone of {'their' if len(suyos) > 1 else 'its'}"
                 f" binding-site residues onto the model (RMSD {rmsd:.2f} Å)"
                 + (f", and the side chain{'s' if len(laterales) > 1 else ''} of {_y(laterales)} "
                    f"{'were' if len(laterales) > 1 else 'was'} taken from that structure" if laterales else "") + ".")
    cambios = salida.get("cambios") or {}
    if cambios.get("quitados"):
        n = cambios["quitados"]
        p.append(f"{n} residue{'s were' if n > 1 else ' was'} removed ({g.get('remove')}).")
    if cambios.get("mutaciones"):
        # las de ingeniería del constructo (review.json) se revierten al tipo silvestre; las demás se introducen
        # (antes: "reverted or introduced" para todas)
        de_ingenieria = set(fte.get("mutaciones") or [])
        revertidas = [m.split() for m in cambios["mutaciones"] if m.split()[0] in de_ingenieria]
        # los aminoácidos modificados sin parámetros de Amber (KCX, CSO...), montados como su padre
        como_padre = [m.split() for m in cambios["mutaciones"]
                      if m.split()[0] not in de_ingenieria and m.split()[1] in MODIFICADOS]
        nuevas = [m for m in cambios["mutaciones"] if m.split()[0] not in de_ingenieria
                  and m.split()[1] not in MODIFICADOS]
        if como_padre:
            n = len(como_padre)
            p.append(f"The modified amino acid{'s' if n > 1 else ''} "
                     + _y([f"{x[1]} {x[0]}" for x in como_padre]) + f" {'were' if n > 1 else 'was'} built as "
                     f"{'their' if n > 1 else 'its'} parent amino acid{'s' if n > 1 else ''} ("
                     + ", ".join(sorted({x[-1] for x in como_padre})) + "), without the modification (no Amber "
                     "parameters).")
        if revertidas:
            n = len(revertidas)
            p.append(f"The engineered mutation{'s' if n > 1 else ''} of the structure {'were' if n > 1 else 'was'} "
                     f"reverted to the wild type by rebuilding the side chain{'s' if n > 1 else ''} with tleap: "
                     + _y([f"{x[0]} ({x[1]} in the structure) to {x[-1]}" for x in revertidas]) + ".")
        if nuevas:
            n = len(nuevas)
            p.append(f"The mutation{'s' if n > 1 else ''} {_y(nuevas)} {'were' if n > 1 else 'was'} introduced by "
                     f"rebuilding the side chain{'s' if n > 1 else ''} with tleap.")
    mods = salida.get("modificados") or []
    if mods:
        fosfo = [m for m in mods if MODIFICADOS_AMBER.get(m.split()[0], (None,))[0] == "phosaa"]
        otros = [m for m in mods if m not in fosfo]
        if fosfo:
            carga = {m.split()[0] for m in fosfo}
            estados = ([f"{'/'.join(sorted(carga & {'SEP', 'TPO', 'PTR'}))} dianionic"] if carga & {"SEP", "TPO", "PTR"}
                       else []) + ([f"{'/'.join(sorted(carga & {'S1P', 'T1P', 'Y1P'}))} monoanionic"]
                                   if carga & {"S1P", "T1P", "Y1P"} else [])
            p.append(f"The phosphorylated amino acid{'s' if len(fosfo) > 1 else ''} {_y(fosfo)} ({', '.join(estados)}) "
                     f"used the parameters of Homeyer et al.{cita('phosaa')} with the side-chain dihedrals of "
                     f"phosaa19SB / phosaa14SB{cita('phosaa19')} (AmberTools).")
        if otros:
            p.append(f"The modified amino acid{'s' if len(otros) > 1 else ''} {_y(otros)} used the Amber "
                     "libraries.")
    fuera = [r for r, v in (c.get("ligands") or {}).items() if v == "no"]
    aditivos = [r for r in fuera if r in ADITIVOS and r not in MOTIVO_ADITIVO]
    if aditivos:
        p.append(f"The crystallization additive{'s' if len(aditivos) > 1 else ''} {_y(aditivos)} "
                 f"{'were' if len(aditivos) > 1 else 'was'} removed.")
    for r in fuera:
        if r in MOTIVO_ADITIVO:
            p.append(f"{r}, {MOTIVO_ADITIVO[r]}, was removed.")
            aditivos.append(r)
    otros_fuera = [r for r in fuera if r not in aditivos]
    if otros_fuera:
        p.append(f"The ligand{'s' if len(otros_fuera) > 1 else ''} {_y(otros_fuera)} of the structure "
                 f"{'were' if len(otros_fuera) > 1 else 'was'} not included.")
    iones_xtal = salida.get("iones_cristal")
    if iones_xtal:
        p.append(f"The crystal ion{'s' if len(iones_xtal) > 1 else ''} {lista_claves(iones_xtal)} "
                 f"{'were' if len(iones_xtal) > 1 else 'was'} kept (nonbonded model).")
        como_2 = salida.get("iones_como_2") or []
        if como_2:
            p.append(f"{_y(como_2)} {'were' if len(como_2) > 1 else 'was'} built as the 2+ ion (Amber has no "
                     "Lennard-Jones parameters for the 3+ ion).")
    elif iones_xtal is not None and g.get("crystal_ions") == "no":
        p.append("Crystal ions were removed.")
    if cambios.get("caps"):
        # con caps = termini van todos los extremos, también los de la proteína (antes se decía que solo los que no)
        todos = "termini" in [x.strip() for x in str(g.get("caps") or "").split(",")]
        p.append(("Every chain end was capped" if todos else "Chain ends that are not ends of the protein were capped")
                 + f" with neutral acetyl (ACE) or N-methylamide (NME) groups: {_y(cambios['caps'])}.")
    # las cadenas laterales que faltaban (sin las de las mutaciones, que ya se dicen)
    mutados = {m.split()[0] for m in cambios.get("mutaciones") or []}
    rehechos = [f"{x['resn']} {x['clave']}" for x in salida.get("reconstruidos_tleap") or [] if x["clave"] not in mutados]
    if rehechos:
        n = len(rehechos)
        p.append(f"The side chain atoms missing in the structure {'were' if n > 1 else 'was'} added with the tleap "
                 f"templates ({n} residue{'s' if n > 1 else ''}: "
                 + (", ".join(rehechos[:12]) + f" and {n - 12} more" if n > 12 else _y(rehechos))
                 + ") and relaxed from the first minimization step.")
    # aguas del cristal (system.json de antes: sin "aguas_cristal") y las que coordinan un metal (metal_waters)
    aguas = salida.get("aguas_cristal") or {}
    metal = aguas.get("metal") or []
    unen = list(dict.fromkeys(m.strip() for x in metal for m in x.partition(" (")[2].rstrip(")").split(",")))
    de_metal = (f"the {len(metal)}" if len(metal) > 1 else "the one") + f" coordinating {_y(unen)}" if metal else ""
    cw = g.get("crystal_waters", "no")
    if aguas and not aguas.get("pdb"):
        pass  # la estructura no tenía (un modelo): nada que decir
    elif cw == "no":
        p.append("Crystal waters were removed" + (f", except {de_metal}, which {'were' if len(metal) > 1 else 'was'} "
                                                  "kept." if metal else "."))
    elif cw == "all":
        p.append("Crystal waters were kept.")
    elif cw == "buried":
        # Una sola cifra, la de las que se montan: las enterradas que también coordinan un metal se contaban dos veces
        # (4DST: "buried (7) ... as were the 4 coordinating" con 9 en el build)
        n = aguas.get("montadas")
        p.append("Crystal waters buried in the protein, with at most 5% of their surface accessible to the solvent"
                 + (f", and {de_metal}" if metal else "") + f", were kept{f' ({n} in all)' if n else ''}, and the "
                 "rest were removed.")
    else:
        p.append(f"Crystal waters within {cw} Å of the ligands" + (" or metal ions" if aguas else "") + " were kept"
                 + (f", {de_metal} among them." if metal else "."))
    tx.cambios, tx.p = cambios, p


def _texto_protonacion(tx):
    """La protonación (pH, programa, estados, lo puesto a mano, sobre el modelo) y los enlaces"""
    c, cambios, carpeta, cita, de_conf, g, p = tx.c, tx.cambios, tx.carpeta, tx.cita, tx.de_conf, tx.g, tx.p
    parrafos, revision, salida = tx.parrafos, tx.revision, tx.salida
    ph = revision.get("ph")
    vr = revision.get("versiones") or {}
    if de_conf and revision.get("protonacion") in ("pdb2pqr", "propka"):
        prog = (f"PDB2PQR{_version(vr.get('pdb2pqr'))} and PROPKA3{_version(vr.get('propka'))}"
                + cita("pdb2pqr", "propka") if revision["protonacion"] == "pdb2pqr"
                else f"PROPKA3{_version(vr.get('propka'))}" + cita("propka"))
        # el estado sale del pKa sin los ligandos (PROPKA con ellos solo marca los que cambiarían): un revisor lo
        # pregunta, y antes no se decía
        # con la regla del pKa con ligandos (review.json "regla_pka"): el bolsillo de un ligando, con ellos
        # con --protonation propka todos los estados salen de PROPKA con los ligandos (protonar): sin esa frase
        solo_propka = revision["protonacion"] == "propka"
        # los que toman con la regla otro estado que el de sin ligandos (review.json "por_ligandos_cambian"), si se
        # montaron así (no los cambiados después a mano)
        cambian = [f"{k} {e[0]} instead of {e[1]}" for k, e in sorted(
            (revision.get("por_ligandos_cambian") or {}).items())
            if k not in {d["clave"] for d in salida.get("decisiones") or [] if d["seccion"] == "protonation"}]
        p.append(f"Protonation states at pH {ph or 7:g} were assigned from {prog} predictions on the protein "
                 + ("with its ligands" if solo_propka else "without its ligands")
                 + (" (for the residues within 5 Å of a ligand that was built and not next to a bonded metal site, "
                    "from the PROPKA3 pKa with the ligands" + (": " + _y(cambian) if cambian else "") + ")"
                    if revision.get("regla_pka") == "ligandos_bolsillo" and not solo_propka else "")
                 + (", the same in all copies of the protein with the same surroundings (from their mean pKa)"
                    if revision.get("copias_igualadas") else "") + ".")
        if revision.get("tautomeros"):
            p[-1] += (" The tautomer of each neutral histidine was the one whose N-H and free N made the best hydrogen "
                      "bonds with the protein, the ligands and the crystal waters (HIE when none decided)")
            giros = cambios.get("giros") or []
            his = [x for x in giros if x.split()[-1] in ("HIS", "HID", "HIE", "HIP")]
            # un ASH/GLH en [flips]: no es un giro, es en qué O de su carboxilo va el H (antes contaba como una amida)
            carboxilos = [x for x in giros if x.split()[-1] in ("ASP", "ASH", "GLU", "GLH")]
            amidas = [x for x in giros if x not in his and x not in carboxilos]
            if his or amidas:
                p[-1] += (", and " + " and ".join(t for t in (
                    f"{len(his)} histidine ring{'s' if len(his) > 1 else ''}" if his else "",
                    f"{len(amidas)} Asn/Gln amide group{'s' if len(amidas) > 1 else ''}" if amidas else "") if t)
                    + " were flipped by 180° to improve them")
            p[-1] += "."
            if carboxilos:
                p[-1] += (" The proton of " + _y([" ".join(x.split()[:-1]) for x in carboxilos]) + " (a protonated "
                          "Asp or Glu) was placed on the carboxyl oxygen that made the better hydrogen bonds.")
    # solo lo de las cadenas que se montan (system.conf puede traer las de todas)
    cadenas = None if g.get("chains", "all") == "all" else {x.strip() for x in g["chains"].split(",")}

    def montada(clave):
        return cadenas is None or clave.split(":")[0] in cadenas

    # los estados de lo que se montó (numbering.txt: los nombres de la topología). Los de [protonation] contaban
    # también los residuos que quita remove
    estados = {}
    try:
        destino = os.path.join(carpeta, salida["estado"]) if salida.get("estado") else carpeta
        montados = sorted((n, k, r) for n, (k, r) in leer_numeracion(os.path.join(destino, "numbering.txt")).items())
    except OSError:
        montados = None
    if montados is not None:
        for _, clave, e in montados:
            estados.setdefault(e, []).append(clave)
    else:
        for clave, e in (c.get("protonation") or {}).items():
            if montada(clave):
                estados.setdefault(e, []).append(clave)
    his = [f"{e} {lista_claves(estados[e])}" for e in ("HID", "HIE", "HIP") if estados.get(e)]
    otros = [f"{e} {lista_claves(estados[e])}" for e in ("ASH", "GLH", "LYN", "CYM", "TYM") if estados.get(e)]
    if his or otros:
        p.append("Histidines: " + ". ".join(his) + "." if his else "")
        if otros:
            p[-1] = (p[-1] + " " if p[-1] else "") + "Non-standard states: " + ". ".join(otros) + "."
    # lo que se cambió a mano de la propuesta del review (system.json "decisiones")
    a_mano = [d for d in salida.get("decisiones") or [] if d["seccion"] == "protonation" and montada(d["clave"])
              and d["montado"]]
    if a_mano:
        p.append("Set by hand instead of the prediction: " + _y(
            [f"{d['clave']} {d['montado']}" + (f" ({d['propuesta']} predicted)" if d["propuesta"] else "")
             for d in a_mano]) + ".")
    # montado con --as-is: la protonación del review era de otra selección (lo que se monta cambió después)
    sin_rehacer = salida.get("montaje_sin_recalcular") or []
    if sin_rehacer:
        p.append("The protonation states had been predicted for another selection than the one built ("
                 + ", ".join(sin_rehacer) + ") and were not predicted again on it.")
    # la protonación otra vez sobre lo que se montó (sistema_job.protonacion_modelo): lo que dio y que no se cambió
    pm = salida.get("protonacion_modelo") or {}
    if pm.get("hecho") and de_conf and revision.get("protonacion") in ("pdb2pqr", "propka"):
        otros_pm = pm.get("otro_estado") or []
        # los que no se montan con el estado del modelo y no paran el build: los puestos a mano (a_mano), los puestos
        # a mano en la base que un estado hereda cerca de lo que cambia (heredados_cerca) y una His de [mutations] sin
        # su estado (mutados_sin_estado) con otra carga. Sin ellos, "it gave the same charge states" detrás de "Set by
        # hand ... A:57 GLH" se leía como si la segunda predicción hubiera dado el GLH (7BW1)
        mano_pm = [x for x in (pm.get("a_mano") or []) + (pm.get("heredados_cerca") or [])
                   if x.get("montado") and x.get("pka") is not None]
        sin_estado = [x for x in pm.get("mutados_sin_estado") or []
                      if x.get("montado") and x.get("modelo") and (x["montado"] == "HIP") != (x["modelo"] == "HIP")]
        dichos = {d["clave"] for d in a_mano}  # los de "Set by hand instead of the prediction"
        no_dados = mano_pm + sin_estado

        def no_dado(x):
            return (f"{x['clave']} (" + (f"{x['modelo']}, " if x.get("modelo") else "")
                    + (pka_del_estado(x)[0] if x.get("pka") is not None else "a mutated His without a chosen state")
                    + ")")
        frase = "The prediction was repeated on the model as built (its chains, residues and mutations)"
        if otros_pm:
            frase += (" and gave the other charge state for " + _y(
                [f"{x['clave']} (built as {x['montado']}, {pka_del_estado(x)[0]})" for x in otros_pm])
                + ", which " + ("was" if len(otros_pm) == 1 else "were") + " kept as built.")
        else:
            frase += ": it gave the same charge states" + (" for the other residues" if no_dados else "") + "."
        if no_dados:
            todos_a_mano = all(x["clave"] in dichos for x in no_dados)
            frase += (" It did not give the state that was built for " + _y([no_dado(x) for x in no_dados])
                      + (f", which {'was' if len(no_dados) == 1 else 'were'} set by hand" if todos_a_mano else "")
                      + ".")
            # los demás puestos a mano: el modelo da su carga (antes "the one set by hand" con dos puestos a mano)
            resto = sorted(dichos - {x["clave"] for x in no_dados})
            if resto:
                frase += (f" For the other residue{'s' if len(resto) > 1 else ''} set by hand ({_y(resto)}) it gave "
                          "the charge state that was built.")
        p.append(frase)
        con_lig = [x for x in pm.get("con_ligandos") or [] if x.get("pka_ligandos") is not None]
        if con_lig:
            p.append("With the ligands that were built, PROPKA3 would give the other state to " + _y(
                [f"{x['clave']} {x['montado']} (pKa {x['pka']:.1f} without them, {x['pka_ligandos']:.1f} with them)"
                 for x in con_lig]) + ", kept as predicted without the ligands.")
    enlaces = {a: b for a, b in (c.get("bonds") or {}).items() if montada(a) and montada(b)}
    ss = [f"{a}-{b}" for a, b in enlaces.items() if a.endswith("@SG") and b.endswith("@SG")]
    covalentes = [f"{a}-{b}" for a, b in enlaces.items() if not (a.endswith("@SG") and b.endswith("@SG"))]
    if ss:
        p.append(f"{len(ss)} disulfide bond{'s were' if len(ss) > 1 else ' was'} built ({', '.join(ss)}).")
    if covalentes:
        p.append(f"{len(covalentes)} other covalent bond{'s were' if len(covalentes) > 1 else ' was'} built "
                 f"({', '.join(covalentes)}).")
    parrafos.append(" ".join(x for x in p if x))


def version_xtb(relax):
    """' (xtb 6.7.1)' de lo que apuntó el relax ("GFN2-xTB with the xtb program (xtb version 6.7.1 (...) ...)"), o ''"""
    m = re.search(r"version\s+(\d[\w.]*)", (relax or {}).get("metodo") or "")
    return f" (xtb {m.group(1)})" if m else ""


def texto_aguas_relax(aguas):
    """', the crystal water bound to them (A:263, with its hydrogens placed first)' de las aguas que entraron en el relax
    de xTB, en singular o en plural ('their' con dos o más), o """""
    if not aguas:
        return ""
    varias = len(aguas) > 1
    return (f", the crystal water{'s' if varias else ''} bound to them ({_y(aguas)}, with "
            f"{'their' if varias else 'its'} hydrogens placed first)")


def _texto_campo(tx):
    """El párrafo del campo de fuerzas, los ligandos (AM1-BCC, RESP, sus H) y los sitios de MCPB.py"""
    auto, c, cita, g, parrafos, salida = tx.auto, tx.c, tx.cita, tx.g, tx.parrafos, tx.salida
    sitios_mcpb, = tx.sitios_mcpb,
    # campo de fuerzas, ligandos y metales
    p = []
    ff = g.get("force_field", "ff19SB")
    agua = AGUA.get(g.get("water", "opc"), (g.get("water"), None, None))
    p.append(f"The protein was described with the Amber {ff} force field{cita(CAMPO.get(ff, 'ff19SB'))}"
             + (f" and water with the {agua[0]} model{cita(agua[1])}" if agua[1] else f" and water with {agua[0]}")
             + ".")
    lig_auto = auto or {}
    propios = [r for r, v in (c.get("ligands") or {}).items() if v == "yes" and r not in lig_auto
               and (c.get("parameters") or {}).get(r, "").strip().lower() not in ("", "mcpb", "missing")
               and r not in {t["resn"] for pl, _ in sitios_mcpb for t in pl["grupo"]["sitios"]}]
    bcc = [r for r, v in lig_auto.items() if v.get("metodo") == "bcc"]
    resp = [r for r, v in lig_auto.items() if v.get("metodo") == "resp"]
    gaff2 = g.get("gaff", "gaff2") == "gaff2"

    def tipos_gaff(rs):
        # GAFF2 no tiene artículo propio: la segunda versión de GAFF, distribuida con AmberTools. Su versión, la del
        # gaff2.dat del job (params.json desde el 24/10/2026), y los términos que faltan, de parmchk2 por analogía
        clave = "gaff2" if gaff2 else "gaff"
        de_params = [(lig_auto[r].get("versiones") or {}).get(clave) for r in rs]
        # la que cargó tleap; si no, la del job de params
        version = (salida.get("versiones") or {}).get(clave) or next((v for v in de_params if v), None)
        anillo = sum(len(lig_auto[r].get("torsiones_anillo") or []) for r in rs)
        resto = (", with the missing bonded terms from parmchk2 by analogy"
                 + (f" (and {anillo} torsion{'s' if anillo > 1 else ''} of bonds inside aromatic rings, that parmchk2 "
                    "took from chain bonds, set to the generic aromatic term of GAFF2)" if anillo else ""))
        if gaff2:
            return (f"GAFF2{_version(version)} atom types (the second version of GAFF{cita('gaff')}, distributed with "
                    f"AmberTools){resto}")
        return f"GAFF{_version(version)} atom types{cita('gaff')}{resto}"

    def cargas(rs):
        return ", ".join(f"{r} {lig_auto[r]['carga']:+d}".replace("+0", "0") for r in rs)

    # con sus propios H (un frame de una dinámica) o con H a pH ~7 desde el CCD
    propios_h = [r for r in bcc + resp if lig_auto[r].get("fuente") == "estructura"]
    ccd_h = [r for r in bcc + resp if r not in propios_h]
    if ccd_h:
        varios = len(ccd_h) > 1
        p.append(f"The ligand{'s' if varios else ''} {_y(ccd_h)} {'were' if varios else 'was'} taken from the "
                 f"structure with hydrogens added for pH ~7 (net charge{'s' if varios else ''} {cargas(ccd_h)}) "
                 f"and described with {tipos_gaff(ccd_h)}.")
    if propios_h:
        varios = len(propios_h) > 1
        p.append(f"The ligand{'s' if varios else ''} {_y(propios_h)} {'were' if varios else 'was'} taken from the "
                 f"structure with {'their' if varios else 'its'} own hydrogens (net charge{'s' if varios else ''} "
                 f"{cargas(propios_h)}, from {'their' if varios else 'its'} bonds) and described with "
                 f"{tipos_gaff(propios_h)}.")
    # un ligando con centros quirales con la otra configuración que en su CCD (system.json "estereo"): se monta como
    # está en la estructura, con el nombre del CCD (el enantiómero de una pose de docking)
    for x in salida.get("estereo") or []:
        p.append(f"The ligand {x['resn']} {x['clave']} was built as it is in the structure, with {texto_estereo(x)}.")
    # los ligandos unidos a un sitio de MCPB.py (la SAM de un radical SAM): sus cargas son las del ajuste RESP del sitio,
    # no las de AM1-BCC o RESP de makep system params (antes se decía que eran esas)
    en_sitio = [r for r in bcc + resp if any(e[2] == r and e[5] == "ligando" for pl, _ in sitios_mcpb
                                             for t in pl["grupo"]["sitios"] for e in t.get("enlaces", []))]
    bcc = [r for r in bcc if r not in en_sitio]
    resp = [r for r in resp if r not in en_sitio]
    if en_sitio:
        p.append(f"The charges of {_y(en_sitio)}, bound to a metal site, came from the RESP fit of the site (below).")
    if bcc:
        p.append(f"Atomic charges of {_y(bcc)}: AM1-BCC{cita('am1bcc2000', 'am1bcc')} with antechamber, from a single AM1 "
                 "calculation at the pose in the structure (hydrogens added, no gas-phase optimization).")
    if resp:
        opt = g.get("resp_opt", "hydrogens")
        geo = {"hydrogens": "after optimizing the hydrogens with B3LYP/6-31G* (heavy atoms at their crystal "
                            "positions)", "all": "after a B3LYP/6-31G* optimization",
               "none": "at the crystal geometry"}[opt]
        qm = next(((lig_auto[r].get("versiones") or {}).get("qm") for r in resp
                   if (lig_auto[r].get("versiones") or {}).get("qm")), None)
        p.append(f"Atomic charges of {_y(resp)}: two-stage RESP fit{cita('resp')} to the HF/6-31G* electrostatic "
                 f"potential (Merz-Kollman points{cita('singh_kollman', 'mk')}) {geo}{cita('b3lyp', 'lyp', 'b3lyp_stephens') if opt != 'none' else ''}, with "
                 f"{qm or 'Gaussian 16'}{cita('g16')}.")
    if propios:
        p.append(f"Parameters of {_y(propios)}: from the files given in {salida.get('conf', 'system.conf')} "
                 "(cite their source).")
    for pl, st in sitios_mcpb:
        sitios = [f"{t['resn']} {t['clave']}" for t in pl["grupo"]["sitios"]]
        rec = st.get("receta") or {}
        resn = {e[1]: e[2] for t in pl["grupo"]["sitios"] for e in t.get("enlaces", [])}
        unidos = [f"{e} {k}" for k, e in (rec.get("estados") or {}).items()] \
            + [f"{resn.get(k, '')} {k}".strip() for k in rec.get("residuos", []) if k not in (rec.get("estados") or {})]
        cluster = any(t["resn"] in NUCLEO for t in rec.get("sitios", []))
        opt = st.get("mcpb_opt", "hydrogens")
        relax = st.get("relax")
        if relax:
            raras = [d for d in relax.get("distancias", []) if abs(d["antes"] - d["despues"]) >= 0.05]
            # La causa solo si el PDB tenía distancias raras (lo que lleva al review a proponerlo): en 1CA2 el relax lo
            # pidió el usuario y methods.txt decía que fue por unas distancias que no había
            raro = any(t.get("raras") for t in pl["grupo"]["sitios"])
            p.append(("Because the starting structure had unusual metal-ligand distances, the" if raro else "The")
                     + f" residues that bind the "
                     f"metals ({_y(relax.get('libres', []))})"
                     + texto_aguas_relax(relax.get("aguas"))
                     + f" and all hydrogens were first optimized with "
                     f"GFN2-xTB{cita('gfn2')}{version_xtb(relax)} in the large model of the site, with "
                     "everything else fixed"
                     + (" (" + ", ".join(f"{d['metal'].split()[0]}-{d['dador'].split()[0]} {d['dador'].split()[-1]} "
                                         f"{d['antes']:.2f} to {d['despues']:.2f} Å" for d in raras[:4]) + ")"
                        if raras else "")
                     + ". Both QM models and the system were built from that geometry.")
        oxidacion = _y([nombre_carga(t["resn"], t["carga"]) for t in rec.get("sitios", [])]) or "-"
        p.append(f"The metal site {_y(sitios)} (with {_y(unidos)}) was described with a bonded model built with "
                 f"MCPB.py{_version((st.get('versiones') or {}).get('mcpb'))}{cita('mcpb')}, as {oxidacion} "
                 f"with multiplicity {st.get('multiplicidad')} in the QM models"
                 + (" (closed shell)" if st.get("multiplicidad") == 1 else " (high spin, all the Fe spins parallel)"
                    if cluster else (" " + etiqueta_espin_sitio(rec, st.get("multiplicidad"))).rstrip())
                 + ". The bond and angle force constants involving the metals came from the Hessian of a "
                 f"small model ({st.get('modelo_pequeno')} atoms, {st.get('metodo', 'B3LYP/6-31G*')}{cita('b3lyp', 'lyp', 'b3lyp_stephens')}, "
                 + (f"hydrogens optimized with the heavy atoms at their {'relaxed' if relax else 'crystal'} "
                    "positions" if opt == "hydrogens" else "fully optimized")
                 + f") by the Seminario method{cita('seminario')}"
                 + (" (the equilibrium values of these metal terms are those of the "
                    f"{'relaxed' if relax else 'starting'} structure)"
                    if opt == "hydrogens" or rec.get("equilibrio") == "structure" else "")
                 + f", and the atomic charges of the site from a RESP "
                 f"fit{cita('resp')} to the Merz-Kollman electrostatic potential{cita('singh_kollman', 'mk')} of a "
                 "large model "
                 f"({st.get('modelo_grande')} atoms) at the same level, with "
                 + (f"{(st.get('versiones') or {}).get('qm') or 'ORCA 6'}{cita('orca')} (the Gaussian definition of "
                    f"B3LYP, B3LYP/G, with the RIJCOSX approximation{cita('rijcosx')} and spherical d functions)."
                    if st.get("qm") == "orca" else
                    f"ORCA{cita('orca')} (B3LYP/G with the RIJCOSX approximation{cita('rijcosx')}) for the "
                    f"optimization of the small model and the large model, and Gaussian{cita('g16')} with the same "
                    "spherical d functions for the frequencies at the ORCA geometry"
                    + (f" ({st['versiones']['qm']})" if (st.get("versiones") or {}).get("qm") else "") + "."
                    if st.get("qm") == "mixed" else f"{(st.get('versiones') or {}).get('qm') or 'Gaussian 16'}"
                    f"{cita('g16')}."))
        if texto_empiricos(st, cita):
            p.append(texto_empiricos(st, cita))
        # mcpb_14 = exclude (metales.MODOS_14): los 1-4 entre átomos del sitio, fuera
        c14 = next((m.get("catorce") for m in salida.get("metales") or []
                    if m.get("sitio") == pl["grupo"]["nombre"]), None) or {}
        if c14.get("modo") == "exclude" and c14.get("pares"):
            p.append(f"The {c14['pares']} 1-4 interaction{'s' if c14['pares'] > 1 else ''} between atoms of the site "
                     f"(its metals and the atoms bonded to them) {'were' if c14['pares'] > 1 else 'was'} excluded: the "
                     "equilibrium values of the metal terms are those of the structure, and these interactions would "
                     "shift them.")
        lj = st.get("lj_metales") or {}  # de dónde salen sus Lennard-Jones (sitios desde el 24/10/2026)
        if lj:
            de = {}
            for tipo, comentario in lj.items():
                conjunto = re.match(r"(\w+) set for (\S+)", comentario)
                de.setdefault((clave_ion(comentario), conjunto.group(1) if conjunto else None),
                              []).append(conjunto.group(2) if conjunto else tipo)
            p.append("The Lennard-Jones parameters of the metal" + ("s" if len(lj) > 1 else "") + " were those of "
                     + _y(f"{_y(sorted(set(m)))}{f' ({c} set)' if c else ''}{cita(k)}" for (k, c), m in de.items())
                     + ".")
    parrafos.append(" ".join(p))
    tx.agua, = agua,


def _texto_caja(tx):
    """El párrafo de la caja, la membrana, los iones y el HMR"""
    agua, cita, g, parrafos, salida = tx.agua, tx.cita, tx.g, tx.parrafos, tx.salida
    # caja, iones y masa de los H
    p = []
    m = salida.get("membrana")
    if m:
        lip = ":".join(m["lipidos"]) + (f" ({':'.join(m['proporcion'])})" if m.get("proporcion")
                                        and len(m["lipidos"]) > 1 else "")  # no "a POPC (1) bilayer"
        # antes que Lipid21: en el orden en que salen en el texto (PACKMOL salía detrás de Lipid21)
        de_opm, de_memgen, de_packmol = cita("opm"), cita("memgen"), cita("packmol")
        # las de antes no dicen el campo de fuerzas de cada lípido: todos de Lipid21
        ff = m.get("campos") or {x: "lipid21" for x in m["lipidos"]}
        de21 = [x for x in m["lipidos"] if ff.get(x) == "lipid21"]
        ext = [x for x in m["lipidos"] if ff.get(x) == "lipid_ext"]
        if ext:
            params = ((f"Lipid21 parameters{cita('lipid21')} for {' and '.join(de21)} and " if de21 else
                       f"Lipid21 parameters{cita('lipid21')} with ")
                      + f"the Lipid_ext extension distributed with PACKMOL-Memgen (a beta parameter set built on "
                      f"Lipid17/Lipid21 and GLYCAM06) for {' and '.join(ext)}")
        else:
            params = f"Lipid21 parameters{cita('lipid21')}"
        o = (m.get("orientacion") or {}).get("elegida") or {}
        de = {"this structure": "", "same protein": ", another structure of the same protein",
              "same family": ", a homolog"}.get(o.get("fuente"), ", a homolog" if m.get("homologa") else "")
        sup = o.get("metricas") or {}
        p.append(f"The protein was oriented as in the OPM database{de_opm} (entry {(m.get('opm') or '').upper()}{de}"
                 + (f", superposed on {sup['pares']} C-alpha atoms with an RMSD of {sup['rmsd']:g} Å"
                    if sup.get("pares") and o.get("fuente") != "this structure" else "")
                 + f") and embedded in a {lip} bilayer with "
                 f"PACKMOL-Memgen{_version((salida.get('versiones') or {}).get('packmol-memgen'))}{de_memgen} "
                 f"(with PACKMOL{de_packmol}), "
                 f"with {params}.")
    caja = {"octahedron": "a truncated octahedral box", "box": "a rectangular box"}.get(g.get("box"), "a box")
    # las de la topología (las de antes de que addIonsRand cambiara algunas por iones, en un system.json de antes)
    n_aguas = salida.get("aguas_topologia") or salida.get("aguas_caja")
    aguas = f" ({_n(n_aguas)} water molecules)" if n_aguas else ""
    if not m:
        p.append(f"The system was solvated in {caja} with at least {g.get('buffer', '12')} Å of water between the "
                 f"solute and the box edges{aguas}.")
    elif m.get("caja"):
        p.append(f"The box was {' x '.join(f'{x:.0f}' for x in m['caja'])} Å{aguas}.")
    sal = float(g.get("salt", 0) or 0)
    iones = agua[2]
    v_amber = (salida.get("versiones") or {}).get("ambertools")
    neutro = salida.get("neutralizan")
    pares = f"{sal:g} M salt ({_n(salida.get('pares_sal'))} {g.get('cation', 'Na+')}/{g.get('anion', 'Cl-')} pairs)"
    sltcap = salida.get("iones_sal") or {}
    if neutro and sal > 0 and sltcap.get("metodo") == "sltcap":  # SLTCAP: los dos números, no "neutralizar y pares"
        q = -neutro["n"] if neutro["ion"] == g.get("cation", "Na+") else neutro["n"]
        # con membrana, la carga que se neutraliza es la del soluto y la de los lípidos (1AFO en POPE:POPOCL:POPI: -116,
        # que antes se llamaba "the solute charge")
        q_lip = (m or {}).get("carga_lipidos") or 0
        que = (f"The charge of the solute ({q - q_lip:+d}) and the lipids ({q_lip:+d})" if q_lip else
               f"The solute charge ({q:+d})")
        iones_texto = (f"{que} was neutralized and the salt set to {sal:g} M with "
                       f"SLTCAP{cita('sltcap')} ({_n(sltcap.get('cationes'))} {g.get('cation', 'Na+')} and "
                       f"{_n(sltcap.get('aniones'))} {g.get('anion', 'Cl-')})")
    elif neutro:
        iones_texto = (f"It was neutralized with {_n(neutro['n'])} {neutro['ion']} ion{'s' if neutro['n'] != 1 else ''}"
                       + (f" and {pares} was added" if sal > 0 else ""))
    elif "neutralizan" in salida:  # el soluto no tenía carga (antes: "It was neutralized with Na+/Cl- ions")
        iones_texto = ("The solute was neutral" + (f" and {pares} was added" if sal > 0 else " and no ions were added"))
    else:  # un system.json de antes, que no decía cuántos neutralizan
        iones_texto = (f"It was neutralized with {g.get('cation', 'Na+')}/{g.get('anion', 'Cl-')} ions"
                       + (f" and {sal:g} M salt was added ({_n(salida.get('pares_sal'))} ion pairs)" if sal > 0 else ""))
    sin_iones = "parametros_iones" in salida and not salida["parametros_iones"]  # ninguno en la topología
    texto_ion = "" if sin_iones else texto_iones(salida.get("parametros_iones"), iones, cita)
    if g.get("water") == "spceb":  # leaprc.water.spceb carga los iones de SPC/E
        texto_ion = texto_ion.replace("for this water model", "fitted for SPC/E")
    p.append(iones_texto + texto_ion
             + f": {_n(salida.get('atomos'))} atoms in total. The system was built with tleap of "
             f"AmberTools{' ' + str(v_amber) if v_amber else ''}{cita('amber')}"
             # la huella del código de makep (utils.huella_makep): qué copia del código lo hizo
             + (f", prepared with makep (code fingerprint {salida['versiones']['makep']})"
                if (salida.get("versiones") or {}).get("makep") else "") + ".")
    l4 = salida.get("lj1264") or {}  # [metals] X = nonbonded 1264 (lj1264.py)
    if l4.get("iones"):
        claves = [k for v in l4["iones"].values() for k in v.get("claves") or []]
        sust = l4.get("sustituidos") or {}
        p.append(f"The {_y(sorted({v['tipo'] for v in l4['iones'].values()}))} ion{'s' if len(claves) > 1 else ''} "
                 f"({lista_claves(claves)}, and any other of the same kind) used the 12-6-4 Lennard-Jones model"
                 f"{cita('li2014')}: the 12-6 parameters of its 12-6-4 set and a C4 term (the ion-induced dipole) with "
                 f"every atom type, from the C4 of the ion with the water and the polarizability of the other type "
                 "(lj_1264_pol.dat of AmberTools"
                 + (f", and for {_y(sorted(sust))} that of {_y(sust[t] for t in sorted(sust))}, the equivalent type "
                    "of parmchk2" if sust else "") + "), as add12_6_4 of ParmEd computes it.")
    if salida.get("hmr"):
        p.append(f"Hydrogen masses were repartitioned{cita('hmr')} (3.024 Da) for a 4 fs time step in production.")
    parrafos.append(" ".join(p))


def _texto_final(tx):
    """El texto: los párrafos y las referencias"""
    carpeta, cita, parrafos = tx.carpeta, tx.cita, tx.parrafos
    lin = ["# Draft of the system preparation for the methods section, written by makep system build from "
           f"{os.path.basename(carpeta.rstrip('/')) or '.'}/system.json and the parameter files. It says what was "
           "built, not why: read it, adapt it and add the simulation protocol.", ""]
    for x in parrafos:
        lin += [x, ""]
    lin.append("References")
    lin += cita.referencias()
    return "\n".join(lin) + "\n"


def texto(salida, carpeta, auto=None, sitios_mcpb=()):
    """
    El borrador: salida = lo que se escribe en system.json, carpeta = la del build (con review.json), auto = los
    ligandos que hizo makep {resn: plan con metodo y carga}, sitios_mcpb = [(plan, site.json)]
    """
    tx = SimpleNamespace(salida=salida, carpeta=carpeta, auto=auto, sitios_mcpb=sitios_mcpb)
    _texto_inicio(tx)
    _texto_estructura(tx)
    _texto_protonacion(tx)
    _texto_campo(tx)
    _texto_caja(tx)
    if salida.get("derivado"):  # un proyecto derivado de otro: lo primero, y lo demás es cómo se preparó el padre
        import derivacion  # aquí: solo para los derivados
        lig = salida["derivado"].get("ligando") or {}
        tx.parrafos[:0] = derivacion.lineas_metodos(salida["derivado"]) + [
            "The parent system had been prepared as described next, with its own ligand "
            f"({lig.get('viejo')}) where {lig.get('nuevo')} is now. The numbers of atoms, water molecules and ions "
            "below are those of the derived system."]
    return _texto_final(tx)


# ------------------------------------------------------------------------------------------- entradas de Amber
# El &cntrl y los comentarios de las entradas de Amber: los leen el build (derivados) y el protocolo del
# proyecto (core_37/metodos_proyecto.py)
RE_CNTRL = re.compile(r"&cntrl(.*?)(?:\n\s*/\s*(?:\n|$)|&end)", re.S | re.I)


def leer_cntrl(ruta):
    """{clave: valor} del &cntrl de una entrada de Amber (claves en minúscula, valores como texto sin comillas, sin
    los comentarios: utils.sin_comentarios_namelist) y el texto entero (con ellos: comentario() los lee), o ({}, '')"""
    try:
        with open(ruta, errors="replace") as f:
            texto = f.read()
    except OSError:
        return {}, ""
    m = RE_CNTRL.search(sin_comentarios_namelist(texto))
    if not m:
        return {}, texto
    return {k.lower(): v.strip("'\"") for k, v in re.findall(r"(\w+)\s*=\s*('[^']*'|\"[^\"]*\"|[^,\s]+)",
                                                                  m.group(1))}, texto


def comentario(texto, empieza):
    """Lo que va detrás de ': ' en la línea de comentario que empieza así (# Positional restraints (...): ...)"""
    for linea in texto.splitlines():
        if linea.startswith("#") and linea[1:].strip().startswith(empieza):
            return linea.split(": ", 1)[1].strip() if ": " in linea else ""
    return None


def texto_nmr(fte, g, codigo, metodo):
    """'model 6 of the 10 of the PDB entry 1IYT (NMR), the one closest to the average of the ensemble, solved in 80 %
    hexafluoroisopropanol (HFIP) at 300 K' de review.json["fuente"] y [general] de system.conf"""
    if fte.get("modelos_en_fichero") == 1:  # un _transplant.pdb: el modelo del conjunto del que salió
        usado = fte.get("modelo_nmr") or 1
    else:  # sin model = (un system.conf de antes), el build lee el primero
        usado = g.get("model") or 1
    texto = f"model {usado} of the {fte['modelos']} of the PDB entry {codigo}" + (f" ({metodo})" if metodo else "")
    if fte.get("modelo_nmr") is None:  # un review de antes: no decía cuál
        pass
    elif str(usado) != str(fte.get("modelo_nmr")):
        texto += ", chosen by hand"
    elif fte.get("como_modelo") == "representative":
        texto += ", the representative conformer of the entry"
    elif fte.get("como_modelo") == "closest":
        texto += ", the one closest to the average of the ensemble"
    nmr = fte.get("nmr") or {}
    partes = [f"in {nmr['muestra']}"] if nmr.get("muestra") else []
    cond = [f"{nmr['temperatura']:g} K"] if nmr.get("temperatura") is not None else []
    cond += [f"pH {nmr['ph']:g}"] if nmr.get("ph") is not None else []
    if cond:
        partes.append("at " + " and ".join(cond))
    return texto + (", solved " + " ".join(partes) if partes else "")
