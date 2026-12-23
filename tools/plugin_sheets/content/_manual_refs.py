"""Literature cited by the SASfit manual (doc/manual/*.tex, sasfit.bib) for functions whose sheet did not cite it
yet (2026-12-23). :func:`apply` inserts them before the closing reference to the SASfit paper."""

from __future__ import annotations

from ..model import Ref

MANUAL_REFS = {
    "ff_stackdiscs": [
        Ref('Kratky, O. & Porod, G. (1949). Diffuse small-angle scattering of x-rays in colloid systems. Journal of Colloid Science 4, 35–70.', doi='10.1016/0095-8522(49)90032-x'),
        Ref('Frielinghaus, H. & Pyckhout-Hintzen, W. (2017). Neutron Scattering on Different States of Polymer–Clay Compounds: From Solution to Dry States. Clay-Polymer Nanocomposites, 327–361.', doi='10.1016/b978-0-323-46153-5.00010-0'),
        Ref('Vaia, R. A. & Liu, W. (2002). X-ray powder diffraction of polymer/layered silicate nanocomposites: Model and practice. Journal of Polymer Science Part B: Polymer Physics 40, 1590–1600.', doi='10.1002/polb.10214'),
        Ref('Hanley, H. J. M., Muzny, C. D., Ho, D. L. & Glinka, C. J. (2003). A Small-Angle Neutron Scattering Study of a Commercial Organoclay Dispersion. Langmuir 19, 5575–5580.', doi='10.1021/la026342v'),
    ],
    "ff_torus": [
        Ref('Kawaguchi, T. (2001). Radii of gyration and scattering functions of a torus and its derivatives. Journal of Applied Crystallography 34, 580–584.', doi='10.1107/s0021889801009517'),
        Ref('Förster, S., Hermsdorf, N., Leube, W., Schnablegger, H., Regenbrecht, M., Akari, S. et al. (1999). Fusion of Charged Block Copolymer Micelles into Toroid Networks. The Journal of Physical Chemistry B 103, 6657–6668.', doi='10.1021/jp990076l'),
    ],
    "ff_gen__exp__sphere": [
        Ref('Hofstadter, R. (1956). Electron Scattering and Nuclear Structure. Reviews of Modern Physics 28, 214–254.', doi='10.1103/revmodphys.28.214'),
    ],
    "ff_generalized_form_factor": [
        Ref('Fedorova, I. S. & Schmidt, P. W. (1978). A general analytical method for calculating particle-dimension distributions from scattering data. Journal of Applied Crystallography 11, 405–411.', doi='10.1107/s0021889878013503'),
    ],
    "sq_p_ra": [
        Ref('Burchard, W. (1977). Particle Scattering Factors of Some Branched Polymers. Macromolecules 10, 919–927.', doi='10.1021/ma60059a008'),
        Ref('Burchard, W. & Schweins, R. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. I. Unperturbed structures. The Journal of Chemical Physics 143, 114906.', doi='10.1063/1.4928962'),
        Ref('Burchard, W., Schweins, R. & Werner, M. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. II. Influence of excluded volume interactions. The Journal of Chemical Physics 143, 114907.', doi='10.1063/1.4928963'),
        Ref('Kajiwara, K., Burchard, W. & Gordon, M. (1970). Angular distribution of rayleigh scattering from randomly branched polycondensates. British Polymer Journal 2, 110–115.', doi='10.1002/pi.4980020203'),
    ],
    "ff_general__trapez__area": [
        Ref('van Dorp, J. R. & Kotz, S. (2003). Generalized trapezoidal distributions. Metrika 58, 85–97.', doi='10.1007/s001840200230'),
    ],
    "ff_symm__general__trapez__area": [
        Ref('van Dorp, J. R. & Kotz, S. (2003). Generalized trapezoidal distributions. Metrika 58, 85–97.', doi='10.1007/s001840200230'),
    ],
    "ff_spheroid_w__sz_distr": [
        Ref('Aragón, S. R. (1976). Theory of dynamic light scattering from polydisperse systems. The Journal of Chemical Physics 64, 2395.', doi='10.1063/1.432528'),
        Ref('Bartlett, P. & Ottewill, R. H. (1992). A neutron scattering study of the structure of a bimodal colloidal crystal. The Journal of Chemical Physics 96, 3306–3318.', doi='10.1063/1.461926'),
        Ref('Förster, S., Timmann, A., Konrad, M., Schellbach, C., Meyer, A., Funari, S. S. et al. (2005). Scattering Curves of Ordered Mesoscopic Materials. The Journal of Physical Chemistry B 109, 1347–1360.', doi='10.1021/jp0467494'),
        Ref('Heinemann, A., Hermann, H., Wiedenmann, A., Mattern, N. & Wetzig, K. (2000). A small-angle neutron scattering model for polydisperse spherical particles with diffusion zones and application to soft magnetic metallic glass. Journal of Applied Crystallography 33, 1386–1392.', doi='10.1107/s0021889800013248'),
        Ref('Schmidt, P. W. (1958). The small angle X-ray scattering from polydisperse solutions of ellipsoidal particles. Acta Crystallographica 11, 674–676.', doi='10.1107/s0365110x5800181x'),
        Ref('Schmidt, P. W. & Kalliat, M. (1984). A simple approximation for calculating the small-angle X-ray and neutron scattering from polydisperse samples of independently scattering uniform spheres. Journal of Applied Crystallography 17, 27–32.', doi='10.1107/s0021889884010955'),
        Ref('Wagner, J. (2004). Small-angle scattering from spherical core–shell particles: an analytical scattering function for particles with Schulz–Flory size distribution. Journal of Applied Crystallography 37, 750–756.', doi='10.1107/s002188980401581x'),
    ],
    "sq_random_flight": [
        Ref('Giehm, L., Oliveira, C. L. P., Christiansen, G., Pedersen, J. S. & Otzen, D. E. (2010). SDS-Induced Fibrillation of α-Synuclein: An Alternative Fibrillation Pathway. Journal of Molecular Biology 401, 115–133.', doi='10.1016/j.jmb.2010.05.060'),
    ],
    "ff_g_dab": [
        Ref('Andersson, R., van Heijkamp, L. F., de Schepper, I. M. & Bouwman, W. G. (2008). Analysis of spin-echo small-angle neutron scattering measurements. Journal of Applied Crystallography 41, 868–885.', doi='10.1107/s0021889808026770'),
        Ref('Hunter, M., Backman, V., Popescu, G., Kalashnikov, M., Boone, C. W., Wax, A. et al. (2006). Tissue Self-Affinity and Polarized Light Scattering in the Born Approximation: A New Model for Precancer Detection. Physical Review Letters 97, 138102.', doi='10.1103/physrevlett.97.138102'),
        Ref('Klimeš, L. (2002). Correlation Functions of Random Media. Pure and Applied Geophysics 159, 1811–1831.', doi='10.1007/s00024-002-8710-2'),
    ],
    "ff_teubner_strey": [
        Ref('Sottmann, T., Strey, R. & Chen, S.-H. (1997). A small-angle neutron scattering study of nonionic surfactant molecules at the water–oil interface: Area per molecule, microemulsion domain size, and rigidity. The Journal of Chemical Physics 106, 6483–6491.', doi='10.1063/1.473638'),
        Ref('Strey, R., Winkler, J. & Magid, L. (1991). Small-angle neutron scattering from diffuse interfaces. 1. Mono- and bilayers in the water-octane-pentaoxyethylene monododecyl ether (C₁₂E₅) system. The Journal of Physical Chemistry 95, 7502–7507.', doi='10.1021/j100172a070'),
        Ref('Schubert, K.-V., Strey, R., Kline, S. R. & Kaler, E. W. (1994). Small angle neutron scattering near Lifshitz lines: Transition from weakly structured mixtures to microemulsions. The Journal of Chemical Physics 101, 5343–5355.', doi='10.1063/1.467387'),
    ],
    "ff_clipped_random_waves_1": [
        Ref('Chen, S.-H. & Choi, S.-M. (1998). Mesoscopic scale structures in self-organized surfactant solutions determined by small-angle neutron scattering. Supramolecular Science 5, 197–206.', doi='10.1016/s0968-5677(98)80001-1'),
        Ref('Gommes, C. J. & Roberts, A. P. (2008). Structure development of resorcinol-formaldehyde gels: Microphase separation or colloid aggregation. Physical Review E 77, 041409.', doi='10.1103/physreve.77.041409'),
        Ref('Ingham, B., Li, H., Allen, E. L. & Toney, M. F. (2010). SAXSMorph: a program for generating representative morphologies for two-phase materials from small-angle X-ray and neutron scattering data. Journal of Applied Crystallography 44, 221–224.', doi='10.1107/s0021889810048557'),
        Ref('Jinnai, H., Nishikawa, Y., Chen, S.-H., Koizumi, S. & Hashimoto, T. (2000). Morphological characterization of bicontinuous structures in polymer blends and microemulsions by the inverse-clipping method in the context of the clipped-random-wave model. Physical Review E 61, 6773–6780.', doi='10.1103/physreve.61.6773'),
        Ref('Levitz, P. (1998). Off-lattice reconstruction of porous media: critical evaluation, geometrical confinement and molecular transport. Advances in Colloid and Interface Science 76–77, 71–106.', doi='10.1016/s0001-8686(98)00042-6'),
        Ref('Pieruschka, P. & Marčelja, S. (1992). Statistical mechanics of random bicontinuous phases. Journal de Physique II 2, 235–247.', doi='10.1051/jp2:1992127'),
        Ref('Quintanilla, J., Reidy, R. F., Gorman, B. P. & Mueller, D. W. (2003). Gaussian random field models of aerogels. Journal of Applied Physics 93, 4584–4589.', doi='10.1063/1.1563038'),
        Ref('Roberts, A. P. & Teubner, M. (1995). Transport properties of heterogeneous materials derived from Gaussian random fields: Bounds and simulation. Physical Review E 51, 4141–4154.', doi='10.1103/physreve.51.4141'),
    ],
    "ff_rhombic_dodecahedra__opo_": [
        Ref('Jones, M. R., Macfarlane, R. J., Lee, B., Zhang, J., Young, K. L., Senesi, A. J. et al. (2010). DNA-nanoparticle superlattices formed from anisotropic building blocks. Nature Materials 9, 913–917.', doi='10.1038/nmat2870'),
    ],
    "peak_voigt_area": [
        Ref('David, W. I. F. (1986). Powder diffraction peak shapes. Parameterization of the pseudo-Voigt as a Voigt function. Journal of Applied Crystallography 19, 63–64.', doi='10.1107/s0021889886089999'),
        Ref('Ida, T., Ando, M. & Toraya, H. (2000). Extended pseudo-Voigt function for approximating the Voigt profile. Journal of Applied Crystallography 33, 1311–1316.', doi='10.1107/s0021889800010219'),
        Ref('Liu, Y., Lin, J., Huang, G., Guo, Y. & Duan, C. (2001). Simple empirical analytical approximation to the Voigt profile. Journal of the Optical Society of America B 18, 666.', doi='10.1364/josab.18.000666'),
        Ref('Olivero, J. J. & Longbothum, R. L. (1977). Empirical fits to the Voigt line width: A brief review. Journal of Quantitative Spectroscopy and Radiative Transfer 17, 233–236.', doi='10.1016/0022-4073(77)90161-3'),
    ],
    "ff_fract_hyperbranched_polym": [
        Ref('Burchard, W. & Schweins, R. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. I. Unperturbed structures. The Journal of Chemical Physics 143, 114906.', doi='10.1063/1.4928962'),
        Ref('Burchard, W., Schweins, R. & Werner, M. (2015). Branched conformational properties of macromolecules in close relation to chemical synthesis. II. Influence of excluded volume interactions. The Journal of Chemical Physics 143, 114907.', doi='10.1063/1.4928963'),
    ],
    "ff_generalized_gaussian_coil": [
        Ref('Hammouda, B. (2016). The SANS Toolbox. NIST Center for Neutron Research.', url='http://www.ncnr.nist.gov/staff/hammouda/the_SANS_toolbox.pdf'),
        Ref('Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381.', doi='10.1002/mats.201100111'),
        Ref('Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139.', doi='10.6028/jres.121.006'),
    ],
    "sq_gGC": [
        Ref('Hammouda, B. (2016). The SANS Toolbox. NIST Center for Neutron Research.', url='http://www.ncnr.nist.gov/staff/hammouda/the_SANS_toolbox.pdf'),
        Ref('Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381.', doi='10.1002/mats.201100111'),
        Ref('Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139.', doi='10.6028/jres.121.006'),
    ],
    "ff_gauss_exvol_star": [
        Ref('Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139.', doi='10.6028/jres.121.006'),
    ],
    "ff_kholodenko_worm": [
        Ref('Pedersen, J. S. & Schurtenberger, P. (1996). Scattering Functions of Semiflexible Polymers with and without Excluded Volume Effects. Macromolecules 29, 7602–7612.', doi='10.1021/ma9607630'),
    ],
    "ff_koyama_worm": [
        Ref('Koyama, R. (1974). Light Scattering of Stiff Chain Polymers. II. Journal of the Physical Society of Japan 36, 1409–1417.', doi='10.1143/jpsj.36.1409'),
    ],
    "ff_freely_joined_chain_of_rods": [
        Ref('Hermans, J. & Hermans, J. J. (1958). Light Scattering by Zig-zag and Worm-like Chains. The Journal of Physical Chemistry 62, 1543–1546.', doi='10.1021/j150570a018'),
    ],
    "sd_metalog_clipped": [
        Ref('Keelin, T. W. & Powley, B. W. (2011). Quantile-Parameterized Distributions. Decision Analysis 8, 206–219.', doi='10.1287/deca.1110.0213'),
        Ref('Keelin, T. W., Chrisman, L. & Savage, S. L. (2019). The Metalog Distributions and Extremely Accurate Sums of Lognormals in Closed Form. Proceedings of the Winter Simulation Conference, 3074–3085.'),
    ],
    "ff_ring_under_shearflow": [
        Ref('Stephanou, P. S. (2019). Static structure factor of ring polymers under shear flow based on the Rouse model. Private communication.'),
        Ref('Tsolou, G., Stratikis, N., Baig, C., Stephanou, P. S. & Mavrantzas, V. G. (2010). Melt Structure and Dynamics of Unentangled Polyethylene Rings: Rouse Theory, Atomistic Molecular Dynamics Simulation, and Comparison with the Linear Analogues. Macromolecules 43, 10692–10713.', doi='10.1021/ma1017555'),
    ],
    "ff_blob__beaucage_": [
        Ref('Beaucage, G. (1995). Approximations Leading to a Unified Exponential/Power-Law Approach to Small-Angle Scattering. Journal of Applied Crystallography 28, 717–728.', doi='10.1107/s0021889895005292'),
        Ref('Dozier, W. D., Huang, J. S. & Fetters, L. J. (1991). Colloidal nature of star polymer dilute and semidilute solutions. Macromolecules 24, 2810–2814.', doi='10.1021/ma00010a026'),
    ],
    "ff_octahedra__opo_": [
        Ref('Li, X., Shew, C.-Y., He, L., Meilleur, F., Myles, D. A. A., Liu, E. et al. (2011). Scattering functions of Platonic solids. Journal of Applied Crystallography 44, 545–557.', doi='10.1107/s0021889811011691'),
    ],
    "ff_pyramid4_opo": [
        Ref('Renaud, G., Lazzari, R. & Leroy, F. (2009). Probing surface and interface morphology with Grazing Incidence Small Angle X-Ray Scattering. Surface Science Reports 64, 255–380.', doi='10.1016/j.surfrep.2009.07.002'),
    ],
    "ff_maiersaupe__deg_": [
        Ref('Fan, S. M., Luckhurst, G. R. & Picken, S. J. (1994). A deuterium nuclear magnetic resonance investigation of orientational order and director kinetics in aramid solutions. The Journal of Chemical Physics 101, 3255–3267.', doi='10.1063/1.467573'),
        Ref('Makarova, V. V., Tolstykh, M. Yu., Picken, S. J., Mendes, E. & Kulichikhin, V. G. (2013). Rheology–Structure Interrelationships of Hydroxypropylcellulose Liquid Crystal Solutions and Their Nanocomposites under Flow. Macromolecules 46, 1144–1157.', doi='10.1021/ma301095t'),
        Ref('Picken, S. J., Aerts, J., Visser, R. & Northolt, M. G. (1990). Structure and rheology of aramid solutions: x-ray scattering measurements. Macromolecules 23, 3849–3854.', doi='10.1021/ma00218a021'),
    ],
    "ff_superhelices_straight": [
        Ref('Benham, C. J., Brady, G. W. & Fein, D. B. (1980). X-ray scattering from randomly oriented superhelices. Circular superhelical DNA. Biophysical Journal 29, 351–366.', doi='10.1016/S0006-3495(80)85139-3'),
        Ref('Crick, F. H. C. (1953). The Fourier transform of a coiled-coil. Acta Crystallographica 6, 685–689.', doi='10.1107/s0365110x53001952'),
    ],
    "sq__d_hard_disks__rosenfeld_random": [
        Ref('Engel, M., Stühn, B., Schneider, J. J., Cornelius, T. & Naumann, M. (2009). Small-angle X-ray scattering (SAXS) off parallel, cylindrical, well-defined nanopores: from random pore distribution to highly ordered samples. Applied Physics A 97, 99–108.', doi='10.1007/s00339-009-5346-4'),
        Ref('Guo, X. & Riebel, U. (2006). Theoretical direct correlation function for two-dimensional fluids of monodisperse hard spheres. The Journal of Chemical Physics 125, 144504.', doi='10.1063/1.2358133'),
    ],
    "sd_metalog_logit": [
        Ref('Keelin, T. W. & Powley, B. W. (2011). Quantile-Parameterized Distributions. Decision Analysis 8, 206–219.', doi='10.1287/deca.1110.0213'),
        Ref('Keelin, T. W., Chrisman, L. & Savage, S. L. (2019). The Metalog Distributions and Extremely Accurate Sums of Lognormals in Closed Form. Proceedings of the Winter Simulation Conference, 3074–3085.'),
    ],
    "sd_metalog_log_clipped": [
        Ref('Keelin, T. W. & Powley, B. W. (2011). Quantile-Parameterized Distributions. Decision Analysis 8, 206–219.', doi='10.1287/deca.1110.0213'),
        Ref('Keelin, T. W., Chrisman, L. & Savage, S. L. (2019). The Metalog Distributions and Extremely Accurate Sums of Lognormals in Closed Form. Proceedings of the Winter Simulation Conference, 3074–3085.'),
    ],
    "ff_ring_under_shearflow1": [
        Ref('Stephanou, P. S. (2019). Static structure factor of ring polymers under shear flow based on the Rouse model. Private communication.'),
        Ref('Tsolou, G., Stratikis, N., Baig, C., Stephanou, P. S. & Mavrantzas, V. G. (2010). Melt Structure and Dynamics of Unentangled Polyethylene Rings: Rouse Theory, Atomistic Molecular Dynamics Simulation, and Comparison with the Linear Analogues. Macromolecules 43, 10692–10713.', doi='10.1021/ma1017555'),
    ],
    "ff_ring_under_shearflow2": [
        Ref('Stephanou, P. S. (2019). Static structure factor of ring polymers under shear flow based on the Rouse model. Private communication.'),
        Ref('Tsolou, G., Stratikis, N., Baig, C., Stephanou, P. S. & Mavrantzas, V. G. (2010). Melt Structure and Dynamics of Unentangled Polyethylene Rings: Rouse Theory, Atomistic Molecular Dynamics Simulation, and Comparison with the Linear Analogues. Macromolecules 43, 10692–10713.', doi='10.1021/ma1017555'),
    ],
    "ff_generalized_gaussian_coil_2": [
        Ref('Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381.', doi='10.1002/mats.201100111'),
        Ref('Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139.', doi='10.6028/jres.121.006'),
    ],
    "ff_generalized_gaussian_coil_3": [
        Ref('Hammouda, B. (2012). Small-Angle Scattering From Branched Polymers. Macromolecular Theory and Simulations 21, 372–381.', doi='10.1002/mats.201100111'),
        Ref('Hammouda, B. (2016). Form Factors for Branched Polymers with Excluded Volume. Journal of Research of the National Institute of Standards and Technology 121, 139.', doi='10.6028/jres.121.006'),
    ],
}


def apply(sheets):
    """Add the references of MANUAL_REFS that a sheet does not have yet (same DOI or same text)."""
    for name, refs in MANUAL_REFS.items():
        s = sheets.get(name)
        if s is None:
            continue
        have = {r.doi.lower() for r in s.references if r.doi} | {r.text for r in s.references}
        new = [r for r in refs if (r.doi.lower() if r.doi else r.text) not in have]
        if not new:
            continue
        last = s.references[-1] if s.references else None
        if last is not None and last.text.startswith("Breßler"):
            s.references = s.references[:-1] + new + [last]
        else:
            s.references = list(s.references) + new
    return sheets
