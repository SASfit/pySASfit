/* shim: replaces the SASfit private.h of plugin azimuthal (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_AZIMUTHAL_PRIVATE_H
#define SHIM_AZIMUTHAL_PRIVATE_H
#include <sasfit_shim.h>
/* reference library: plugin-local helper names made unique */
#define K_MS_anal azi_K_MS_anal
#define K_MS_deg_Kernel azi_K_MS_deg_Kernel
#define K_MS_deg_intpsi azi_K_MS_deg_intpsi
#define K_MS_rad_Kernel azi_K_MS_rad_Kernel
#define K_MS_rad_intpsi azi_K_MS_rad_intpsi
#define K_Onsager_deg_Kernel azi_K_Onsager_deg_Kernel
#define K_Onsager_deg_intpsi azi_K_Onsager_deg_intpsi
#define K_Onsager_rad_Kernel azi_K_Onsager_rad_Kernel
#define K_Onsager_rad_intpsi azi_K_Onsager_rad_intpsi
#define KratkyKernel azi_KratkyKernel
#define LNKernel azi_LNKernel
#define LN_MS_deg_Kernel azi_LN_MS_deg_Kernel
#define LN_MS_deg_intpsi azi_LN_MS_deg_intpsi
#define LN_MS_rad_Kernel azi_LN_MS_rad_Kernel
#define LN_MS_rad_intpsi azi_LN_MS_rad_intpsi
#define LN_Onsager_deg_Kernel azi_LN_Onsager_deg_Kernel
#define LN_Onsager_deg_intpsi azi_LN_Onsager_deg_intpsi
#define LN_Onsager_rad_Kernel azi_LN_Onsager_rad_Kernel
#define LN_Onsager_rad_intpsi azi_LN_Onsager_rad_intpsi
#define MaierSaupeODF azi_MaierSaupeODF
#define OnsagerODF azi_OnsagerODF
#define as_kernel_deg azi_as_kernel_deg
#define as_kernel_rad azi_as_kernel_rad
#define psi_quarter_deg azi_psi_quarter_deg
#define psi_quarter_rad azi_psi_quarter_rad

scalar sasfit_ff_a_bsin2_csin4__deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_a_bsin2_csin4__deg__f(scalar psi, sasfit_param * param);
scalar sasfit_ff_a_bsin2_csin4__deg__v(scalar psi, sasfit_param * param, int dist);
scalar sasfit_ff_a_bsin2_csin4__rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_a_bsin2_csin4__rad__f(scalar psi, sasfit_param * param);
scalar sasfit_ff_a_bsin2_csin4__rad__v(scalar psi, sasfit_param * param, int dist);
scalar as_kernel_deg(scalar dpsi,sasfit_param *param);
scalar sasfit_ff_affine_shrinkage_deg(scalar psi, sasfit_param * param);
scalar sasfit_ff_affine_shrinkage_deg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_affine_shrinkage_deg_v(scalar q, sasfit_param * param, int dist);
scalar as_kernel_rad(scalar dpsi,sasfit_param *param);
scalar sasfit_ff_affine_shrinkage_rad(scalar psi, sasfit_param * param);
scalar sasfit_ff_affine_shrinkage_rad_f(scalar q, sasfit_param * param);
scalar sasfit_ff_affine_shrinkage_rad_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_boltzmann(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_boltzmann_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_boltzmann_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_gauss(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_gauss_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_gauss_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_hayterpenfold(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_hayterpenfold_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_hayterpenfold_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_heavyside(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_heavyside_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_heavyside_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_maier_saupe(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_maier_saupe_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_maier_saupe_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_cylinders_onsager(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_onsager_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_cylinders_onsager_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_boltzmann(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_boltzmann_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_boltzmann_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_gauss(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_gauss_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_gauss_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_hayterpenfold(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_hayterpenfold_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_hayterpenfold_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_heavyside(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_heavyside_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_heavyside_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_maier_saupe(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_maier_saupe_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_maier_saupe_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_azimuthal_sheared_spheroid_onsager(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_onsager_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_azimuthal_sheared_spheroid_onsager_v(scalar q, sasfit_param * param, int dist);
scalar OnsagerODF(scalar x, scalar kappa);
scalar MaierSaupeODF(scalar psi, scalar kappa);
scalar LNKernel(scalar theta, scalar psi);
scalar KratkyKernel(scalar theta, scalar psi);
scalar psi_quarter_rad(scalar psi);
scalar psi_quarter_deg(scalar psi);
scalar sasfit_ff_elliptically_averaged_deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_elliptically_averaged_deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_elliptically_averaged_deg__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_elliptically_averaged_rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_elliptically_averaged_rad__f(scalar psi, sasfit_param * param);
scalar sasfit_ff_elliptically_averaged_rad__v(scalar psi, sasfit_param * param, int dist);
scalar K_MS_anal(scalar x, sasfit_param * param);
scalar K_MS_deg_Kernel(scalar x, sasfit_param * param);
scalar K_MS_deg_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__kratky_ms_deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_ms_deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_ms_deg__v(scalar q, sasfit_param * param, int dist);
scalar K_MS_rad_Kernel(scalar x, sasfit_param * param);
scalar K_MS_rad_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__kratky_ms_rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_ms_rad__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_ms_rad__v(scalar q, sasfit_param * param, int dist);
scalar K_Onsager_deg_Kernel(scalar x, sasfit_param * param);
scalar K_Onsager_deg_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__kratky_onsager_deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_onsager_deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_onsager_deg__v(scalar q, sasfit_param * param, int dist);
scalar K_Onsager_rad_Kernel(scalar x, sasfit_param * param);
scalar K_Onsager_rad_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__kratky_onsager_rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_onsager_rad__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__kratky_onsager_rad__v(scalar q, sasfit_param * param, int dist);
scalar LN_MS_deg_Kernel(scalar x, sasfit_param * param);
scalar LN_MS_deg_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__ln_ms_deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_ms_deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_ms_deg__v(scalar q, sasfit_param * param, int dist);
scalar LN_MS_rad_Kernel(scalar x, sasfit_param * param);
scalar LN_MS_rad_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__ln_ms_rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_ms_rad__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_ms_rad__v(scalar q, sasfit_param * param, int dist);
scalar LN_Onsager_deg_Kernel(scalar x, sasfit_param * param);
scalar LN_Onsager_deg_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__ln_onsager_deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_onsager_deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_onsager_deg__v(scalar q, sasfit_param * param, int dist);
scalar LN_Onsager_rad_Kernel(scalar x, sasfit_param * param);
scalar LN_Onsager_rad_intpsi(scalar x,sasfit_param *param);
scalar sasfit_ff_longstructures__ln_onsager_rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_onsager_rad__f(scalar q, sasfit_param * param);
scalar sasfit_ff_longstructures__ln_onsager_rad__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_maiersaupe__deg_(scalar psi, sasfit_param * param);
scalar sasfit_ff_maiersaupe__deg__f(scalar q, sasfit_param * param);
scalar sasfit_ff_maiersaupe__deg__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_maiersaupe__rad_(scalar psi, sasfit_param * param);
scalar sasfit_ff_maiersaupe__rad__f(scalar psi, sasfit_param * param);
scalar sasfit_ff_maiersaupe__rad__v(scalar psi, sasfit_param * param, int dist);
scalar sasfit_ff_sheared_cylinders__boltzmann_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__boltzmann__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__gauss_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__gauss__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__hayterpenfold_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__hayterpenfold__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__heavyside_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__heavyside__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__maier_saupe_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__maier_saupe__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__onsager_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_cylinders__onsager__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__boltzmann_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__boltzmann__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__gauss_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__gauss__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__hayterpenfold_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__hayterpenfold__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__heavyside_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__heavyside__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__maier_saupe_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__maier_saupe__f(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__onsager_(scalar, sasfit_param *);
scalar sasfit_ff_sheared_spheroids__onsager__f(scalar, sasfit_param *);

//
// add local defines here:
// #define P0 param->p[0]
//
scalar MaierSaupeODF(scalar psi, scalar kappa);
scalar OnsagerODF(scalar x, scalar kappa);
scalar psi_quarter_rad(scalar psi);
scalar psi_quarter_deg(scalar psi);
scalar LNKernel(scalar theta, scalar psi);
scalar KratkyKernel(scalar theta, scalar psi);
#endif
