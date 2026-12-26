# Porous glass: example data for pyPOREsas

- controlled pore glass (CPG-OH) monoliths with four pore sizes, for pyPOREsas (`pysasfit-pore`) and pySASmorph
- **digitised from figures**, not the original data: M. Dahl, C. J. Gommes, R. Haverkamp, K. Wood, S. Prevost, P. Schroeer,
  T. Omasta, T. J. Stank, T. Hellweg, S. Wellert, [RSC Adv. 14, 28272 (2024)](https://doi.org/10.1039/D4RA04090B)
- ASCII files with header; three columns: q (1/nm), I(q) (1/cm), Delta I(q). Delta I is the estimated reading error (3 %,
  10 % where markers overlap), not the counting error
- the background was already subtracted by the authors
- `CPG10_D2O.dat`, `CPG20_D2O.dat`, `CPG50_D2O.dat`, `CPG100_D2O.dat`: pores filled with D2O (Fig. 6)
- `CPG20_air.dat`: empty pores (Fig. S3a of the supplement)
- `CPG_invariants.csv`: invariants of all glasses, air and D2O (Fig. S4), and the porosity from mercury intrusion
- `CPG20_air_D2O.pores`: series file for pyPOREsas (File -> Open series, or File -> Examples)
- mercury intrusion: porosity 0.201, 0.314, 0.377, 0.444; pore diameter 7, 16, 70, 131 nm; thickness 1.2 mm
- CPG50 and CPG100 show multiple scattering: their invariants are too low for the mercury porosity
