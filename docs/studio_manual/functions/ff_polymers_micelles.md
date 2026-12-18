# Form factors: polymers & micelles

Functions of the menu group **polymers & micelles** that have a sheet so far (34).

## polymer chains

| function | sheet | plugin |
|---|---|---|
| `ff_gauss` | [Gaussian coil (Debye function)](polymer_chains/ff_gauss.md) | `polymer_chains` |
| `ff_gauss2` | [Gaussian coil (Debye function), I(0) from scattering length and volume](polymer_chains/ff_gauss2.md) | `polymer_chains` |
| `ff_gauss3` | [Gaussian coil (Debye function), I(0) from molar mass and density](polymer_chains/ff_gauss3.md) | `polymer_chains` |
| `ff_gauspoly` | [Polydisperse Gaussian coils (Schulz–Zimm)](polymer_chains/ff_gauspoly.md) | `polymer_chains` |
| `ff_generalized_gaussian_coil` | [Generalized Gaussian coil (excluded volume)](polymer_chains/ff_generalized_gaussian_coil.md) | `polymer_chains` |
| `ff_generalized_gaussian_coil_2` | [Generalized Gaussian coil, I(0) from scattering length and volume](polymer_chains/ff_generalized_gaussian_coil_2.md) | `polymer_chains` |
| `ff_generalized_gaussian_coil_3` | [Generalized Gaussian coil, I(0) from molar mass and density](polymer_chains/ff_generalized_gaussian_coil_3.md) | `polymer_chains` |
| `ff_polymer_confined` | [Gaussian chain under strong confinement (channel, film)](polymer_confined/ff_polymer_confined.md) | `polymer_confined` |
| `ff_dolgushev_krutyeva_polymer` | [Rouse chain in a harmonic radial potential (Dolgushev–Krutyeva)](polymer_confined/ff_dolgushev_krutyeva_polymer.md) | `polymer_confined` |

## polymer stars

| function | sheet | plugin |
|---|---|---|
| `ff_benoitstar` | [Star of Gaussian arms (Benoit)](polymer_stars/ff_benoitstar.md) | `polymer_stars` |
| `ff_polydispersestar` | [Star of polydisperse Gaussian arms (Burchard)](polymer_stars/ff_polydispersestar.md) | `polymer_stars` |
| `ff_gauss_exvol_star` | [Star of arms with excluded volume](polymer_stars/ff_gauss_exvol_star.md) | `polymer_stars` |
| `ff_dozierstar` | [Star polymer after Dozier (Guinier + blob term)](polymer_stars/ff_dozierstar.md) | `polymer_stars` |
| `ff_dozierstar2` | [Star polymer after Dozier, blob term scaled by the arm number](polymer_stars/ff_dozierstar2.md) | `polymer_stars` |
| `ff_broken_rods_star` | [Star of rigid rods](polymer_stars/ff_broken_rods_star.md) | `polymer_stars` |
| `ff_broken_worms_star` | [Star of worm-like arms (Koyama statistics)](polymer_stars/ff_broken_worms_star.md) | `polymer_stars` |

## polymer rings

| function | sheet | plugin |
|---|---|---|
| `ff_ringpolymerCasassa` | [Gaussian ring polymer (Casassa)](polymer_rings/ff_ringpolymerCasassa.md) | `polymer_rings` |
| `ff_ringpolymerBZ` | [Ring polymer with excluded volume (Bloomfield–Zimm)](polymer_rings/ff_ringpolymerBZ.md) | `polymer_rings` |
| `ff_ringpolymerBMB` | [Ring polymer with excluded volume (Bensafi–Maschke–Benmouna)](polymer_rings/ff_ringpolymerBMB.md) | `polymer_rings` |
| `ff_mmemberedtwistedring` | [Multiply twisted ring (chain of m loops)](polymer_rings/ff_mmemberedtwistedring.md) | `polymer_rings` |
| `ff_daisylikering` | [Daisy-like ring (m loops joined at one point)](polymer_rings/ff_daisylikering.md) | `polymer_rings` |

## wormlike polymers

| function | sheet | plugin |
|---|---|---|
| `ff_worms_ps1_` | [Worm-like chain (Pedersen–Schurtenberger, method 1), with or without excluded volume](polymer_semi_flexible/ff_worms_ps1_.md) | `polymer_semi_flexible` |
| `ff_worms_ps2_` | [Worm-like chain (Pedersen–Schurtenberger, method 2)](polymer_semi_flexible/ff_worms_ps2_.md) | `polymer_semi_flexible` |
| `ff_worms_ps3_` | [Worm-like chain (Pedersen–Schurtenberger, method 3), with or without excluded volume](polymer_semi_flexible/ff_worms_ps3_.md) | `polymer_semi_flexible` |
| `ff_kholodenko_worm` | [Worm-like chain (Kholodenko)](polymer_semi_flexible/ff_kholodenko_worm.md) | `polymer_semi_flexible` |
| `ff_freely_joined_chain_of_rods` | [Freely jointed chain of rods](polymer_semi_flexible/ff_freely_joined_chain_of_rods.md) | `polymer_semi_flexible` |
| `ff_koyama_worm` | [Worm-like chain (Koyama)](polymer_semi_flexible/ff_koyama_worm.md) | `polymer_semi_flexible` |

## branched polymers

| function | sheet | plugin |
|---|---|---|
| `ff_fract_branched_polym` | [Branched polymer, mass-fractal scaling model (Hammouda)](hammouda_branched/ff_fract_branched_polym.md) | `hammouda_branched` |
| `ff_fract_hyperbranched_polym` | [Hyperbranched polymer, fractal approach (Burchard 2004)](hyperbranched_polymer/ff_fract_hyperbranched_polym.md) | `hyperbranched_polymer` |
| `ff_f_funct_homo_polym` | [Randomly branched f-functional polycondensate (cascade theory)](hyperbranched_polymer/ff_f_funct_homo_polym.md) | `hyperbranched_polymer` |
| `ff_comb_regular` | [Regular comb of Gaussian chains (Casassa–Berry)](hyperbranched_polymer/ff_comb_regular.md) | `hyperbranched_polymer` |
| `ff_comb_random` | [Comb with randomly grafted side chains (Casassa–Berry)](hyperbranched_polymer/ff_comb_random.md) | `hyperbranched_polymer` |
| `ff_comb_hetero` | [Heterogeneous comb (random grafting, binomial number of side chains)](hyperbranched_polymer/ff_comb_hetero.md) | `hyperbranched_polymer` |
| `ff_ideal_dendrimer` | [Ideal tri-functional dendrimer](hyperbranched_polymer/ff_ideal_dendrimer.md) | `hyperbranched_polymer` |

:::{toctree}
:hidden:
:maxdepth: 1

polymer_chains/ff_gauss
polymer_chains/ff_gauss2
polymer_chains/ff_gauss3
polymer_chains/ff_gauspoly
polymer_chains/ff_generalized_gaussian_coil
polymer_chains/ff_generalized_gaussian_coil_2
polymer_chains/ff_generalized_gaussian_coil_3
polymer_confined/ff_polymer_confined
polymer_confined/ff_dolgushev_krutyeva_polymer
polymer_stars/ff_benoitstar
polymer_stars/ff_polydispersestar
polymer_stars/ff_gauss_exvol_star
polymer_stars/ff_dozierstar
polymer_stars/ff_dozierstar2
polymer_stars/ff_broken_rods_star
polymer_stars/ff_broken_worms_star
polymer_rings/ff_ringpolymerCasassa
polymer_rings/ff_ringpolymerBZ
polymer_rings/ff_ringpolymerBMB
polymer_rings/ff_mmemberedtwistedring
polymer_rings/ff_daisylikering
polymer_semi_flexible/ff_worms_ps1_
polymer_semi_flexible/ff_worms_ps2_
polymer_semi_flexible/ff_worms_ps3_
polymer_semi_flexible/ff_kholodenko_worm
polymer_semi_flexible/ff_freely_joined_chain_of_rods
polymer_semi_flexible/ff_koyama_worm
hammouda_branched/ff_fract_branched_polym
hyperbranched_polymer/ff_fract_hyperbranched_polym
hyperbranched_polymer/ff_f_funct_homo_polym
hyperbranched_polymer/ff_comb_regular
hyperbranched_polymer/ff_comb_random
hyperbranched_polymer/ff_comb_hetero
hyperbranched_polymer/ff_ideal_dendrimer
:::
