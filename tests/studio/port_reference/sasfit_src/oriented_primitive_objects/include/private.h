/* shim: replaces the SASfit private.h of plugin oriented_primitive_objects (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_ORIENTED_PRIMITIVE_OBJECTS_PRIVATE_H
#define SHIM_ORIENTED_PRIMITIVE_OBJECTS_PRIVATE_H
#include <sasfit_shim.h>
#include <complex.h>
#include <gsl/gsl_integration.h>
#include <float.h>
#include "sasfit_opo_lib.h"
/* port_reference only: the shim's h/pcubature handle fdim = 1; opo_cubature (shim_opo.c) integrates fdim = 2
   componentwise */
#define GSL_GAUSSLEGENDRE 9100
int sasfit_eps_get_gausslegendre(void);
#define OOURA_DOUBLE_EXP_QUADRATURE 9101
#define OOURA_CLENSHAW_CURTIS_QUADRATURE 9102
void sasfit_intdeini(int lenaw, double tiny, double eps, double *aw);
void sasfit_intde(double (*f)(double, void *), double a, double b, double *aw, double *i, double *err, void *p);
void sasfit_intccini(int lenaw, double *aw);
void sasfit_intcc(double (*f)(double, void *), double a, double b, double eps, int lenaw, double *aw, double *i,
                  double *err, void *p);
#define hcubature opo_cubature
#define pcubature opo_cubature
int opo_cubature(unsigned fdim, integrand f, void *fdata, unsigned dim, const double *xmin, const double *xmax,
                 size_t maxEval, double reqAbsError, double reqRelError, int norm, double *val, double *err);

scalar sasfit_ff_cone6_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_cone6_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cone6_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cone6_opo_kernel_Re_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone6_opo_kernel_Im_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone6_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone6_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_cone6_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cone6_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cone_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_cone_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cone_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cone_opo_kernel_Re_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone_opo_kernel_Im_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cone_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_cone_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cone_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cylinder_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cylinder_kernel_f(scalar psi, sasfit_param * param);
scalar sasfit_ff_cylinder_kernel(scalar psi, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_azimuthal_avg(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_azimuthal_avg_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_azimuthal_avg_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_cylinder_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_cylinder_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellipsoid_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_ellipsoid_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_ellipsoid_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_hexahedra__opo_(scalar q, sasfit_param * param);
scalar sasfit_ff_hexahedra__opo__f(scalar q, sasfit_param * param);
scalar sasfit_ff_hexahedra__opo__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_hexahedra__opo_random_(scalar q, sasfit_param * param);
scalar sasfit_ff_hexahedra__opo_random__f(scalar q, sasfit_param * param);
scalar sasfit_ff_hexahedra__opo_random__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_icosahedra__opo_(scalar q, sasfit_param * param);
scalar sasfit_ff_icosahedra__opo__f(scalar q, sasfit_param * param);
scalar sasfit_ff_icosahedra__opo__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_icosahedra__opo_random_(scalar q, sasfit_param * param);
scalar sasfit_ff_icosahedra__opo_random__f(scalar q, sasfit_param * param);
scalar sasfit_ff_icosahedra__opo_random__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_octahedra__opo_(scalar q, sasfit_param * param);
scalar sasfit_ff_octahedra__opo__f(scalar q, sasfit_param * param);
scalar sasfit_ff_octahedra__opo__v(scalar x, sasfit_param * param, int dist);
scalar sasfit_ff_octahedra_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_octahedra_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_octahedra__opo_random_(scalar q, sasfit_param * param);
scalar sasfit_ff_octahedra__opo_random__f(scalar q, sasfit_param * param);
scalar sasfit_ff_octahedra__opo_random__v(scalar x, sasfit_param * param, int dist);
scalar sasfit_ff_parallelepiped_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_parallelepiped_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_parallelepiped_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_pyramid4_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_pyramid4_opo_kernel_Re_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_kernel_Im_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_pyramid4_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rationalsupershape_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rationalsupershape_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_rationalsupershape_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rhombic_dodecahedra__opo_(scalar q, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra__opo__f(scalar q, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra__opo__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_rhombic_dodecahedra_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra__opo_random_(scalar q, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra__opo_random__f(scalar q, sasfit_param * param);
scalar sasfit_ff_rhombic_dodecahedra__opo_random__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superegg_opo_dr(scalar r, sasfit_param * param);
scalar sasfit_ff_superegg_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_superegg_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superegg_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superegg_opo_random_dr(scalar r, sasfit_param * param);
scalar sasfit_ff_superegg_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superegg_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superegg_circ_opo_kernel_f(scalar x, sasfit_param * param);
scalar sasfit_ff_superegg_circ_opo_kernel(scalar x, sasfit_param * param);
scalar sasfit_ff_superegg_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_superegg_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superegg_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superellipsoid_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superellipsoid_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superellipsoid_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superquadrics_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_superquadrics_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_superquadrics_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_supershape_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_supershape_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_supershape_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_supershape_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_supershape_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_supershape_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_supershape_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_supershape_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_supertoroid_helix_opo(scalar q, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_f(scalar q, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_supertoroid_helix_opo_kernel_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_random(scalar q, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_random_f(scalar q, sasfit_param * param);
scalar sasfit_ff_supertoroid_helix_opo_random_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_tetrahedra__opo_(scalar q, sasfit_param * param);
scalar sasfit_ff_tetrahedra__opo__f(scalar q, sasfit_param * param);
scalar sasfit_ff_tetrahedra__opo__v(scalar q, sasfit_param * param, int dist);
scalar sasfit_ff_tetrahedron_opo_kernel_Re_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_tetrahedron_opo_kernel_Im_f(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_tetrahedron_opo_kernel(scalar theta, scalar phi, sasfit_param * param);
scalar sasfit_ff_tetrahedra__opo_random_(scalar q, sasfit_param * param);
scalar sasfit_ff_tetrahedra__opo_random__f(scalar q, sasfit_param * param);
scalar sasfit_ff_tetrahedra__opo_random__v(scalar q, sasfit_param * param, int dist);
scalar opo_Cot(scalar alpha);
void opo_setConvention(opo_data *opod, opo_Euler_convention_t convention);
void opo_setEulerAngles(opo_data *opod, double alpha, double beta,double gamma);
void opo_setRotationMatrix(opo_data *opod);
int opo_check_orthogonal(opo_data *opod);
int opo_set_e(double *e, double ex, double ey, double ez);
void opo_setDinv(opo_data *opod);
void opo_setD(opo_data *opod);
void opo_setDetDinv(opo_data *opod);
void opo_setDetD(opo_data *opod);
void opo_setQhat(opo_data *opod);
void opo_RotateVector(opo_rot *opoparam, double *vec, double* Rot_vec);
scalar opo_Modulus(double *vec);
void opo_RotateAxis(opo_data *opod);
void opo_init(opo_data *opod);
scalar opo_sinc(scalar x);
scalar opo_J1x_x(scalar x);
scalar opo_Fe(opo_data *opod);
scalar opo_Fp(opo_data *opod);
scalar opo_Fc(opo_data *opod);
void opo_Fprism3(opo_data *opod);
scalar opo_ReFpyramid4(scalar Qx, scalar Qy, scalar Qz, sasfit_param * param);
scalar opo_Fpyramid4_Re(opo_data *opod);
scalar opo_ImFpyramid4(scalar Qx, scalar Qy, scalar Qz, sasfit_param * param);
scalar opo_Fpyramid4_Im(opo_data *opod);
scalar opo_Fpyramid4(opo_data *opod);
scalar Fcone_kernel_Re(scalar z, sasfit_param *param);
scalar Fcone_kernel_Im(scalar z, sasfit_param *param);
scalar opo_Fcone(opo_data *opod);
scalar Fcone6_kernel_Re(scalar z, sasfit_param *param);
scalar Fcone6_kernel_Im(scalar z, sasfit_param *param);
scalar opo_Fcone6(opo_data *opod);
void opo_Fpyramid(opo_data *opod);
scalar Ftetrahedron_kernel_Re(opo_data *opod);
scalar Ftetrahedron_kernel_Im(opo_data *opod);
scalar opo_Ftetrahedron(opo_data *opod);
void opo_Fcubooctahedron(opo_data *opod);
scalar ri(scalar theta, scalar alpha, scalar m, scalar n1, scalar n2, scalar n3, scalar a, scalar b);
scalar ratri(scalar theta, scalar alpha, scalar m, scalar n1, scalar n2, scalar n3, scalar a, scalar b);
int opo_Fsth_cub_dtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
void call_opo_Fsth_cub_dtp(scalar x1, scalar x2, scalar *fval, void *pam);
scalar opo_Fsth_GL_3DtpOOURA_Re_dphi(scalar phi, void * pam);
scalar opo_Fsth_GL_3DtpOOURA_Im_dphi(scalar phi, void * pam);
scalar opo_Fsth_GL_3DtpOOURA_Re_dtheta(scalar theta, void * pam);
scalar opo_Fsth_GL_3DtpOOURA_Im_dtheta(scalar theta, void * pam);
int opo_Fss_cub_dtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
scalar opo_ReFss_cub_dtp(const double *x, size_t ndim, void * pam);
scalar opo_ImFss_cub_dtp(const double *x, size_t ndim, void * pam);
int opo_Fratss_cub_dtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
scalar opo_ReFratss_cub_dtp(const double *x, size_t ndim, void * pam);
scalar opo_ImFratss_cub_dtp(const double *x, size_t ndim, void * pam);
void call_opo_Fss_cub_dtp(scalar x1, scalar x2, scalar *fval, void *pam);
void call_opo_Fratss_cub_dtp(scalar x1, scalar x2, scalar *fval, void *pam);
int opo_Fss_cub_drtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
int opo_Fsth_cub_drtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
int opo_Fratss_cub_drtp(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
void call_opo_Fss_cub_drtp(scalar x1, scalar x2, scalar x3, scalar *fval, void *pam);
void call_opo_Fsth_cub_drtp(scalar x1, scalar x2, scalar x3, scalar *fval, void *pam);
void call_opo_Fratss_cub_drtp(scalar x1, scalar x2, scalar x3, scalar *fval, void *pam);
scalar opo_Fss_GL_3Drtp(void *pam);
scalar opo_Fsth_GL_3Drtp(void *pam);
scalar opo_Fratss_GL_3Drtp(void *pam);
scalar opo_Fss_GL_3Dtp(void *pam);
scalar opo_Fsth_GL_3Dtp(void *pam);
scalar opo_Fratss_GL_3Dtp(void *pam);
int opo_Fse_cub_dru(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
int opo_Fse_cub_dxs(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
int opo_Fse_cub_dxy(unsigned ndim, const double *x, void *pam, unsigned fdim, double *fval);
scalar opo_Fse_cub_dxy_core(const double *x, size_t dim, void * pam);
scalar opo_Fse_cub_dru_core(const double *x, size_t dim, void * pam);
scalar opo_Fse_cub_dxs_core(const double *x, size_t dim, void * pam);
scalar opo_Fsuperellipsoid(void * pam);
scalar opo_Fsupershape(void * pam);
scalar opo_Fsuper_toroid_helix(void * pam);
scalar opo_Fratsupershape(void * pam);
scalar OH_A(scalar Q1, scalar Q2);
scalar opo_FOH(opo_data *opod);

//
// add local defines here:
// #define P0 param->p[0]
//

#define A	    param->p[0]
#define EA_X	param->p[1]
#define EA_Y	param->p[2]
#define EA_Z	param->p[3]
#define B	    param->p[4]
#define EB_X	param->p[5]
#define EB_Y	param->p[6]
#define EB_Z	param->p[7]
#define C	    param->p[8]
#define EC_X	param->p[9]
#define EC_Y	param->p[10]
#define EC_Z	param->p[11]
#define ETA_P	param->p[12]
#define ETA_M	param->p[13]
#define ALPHA   param->p[14]*M_PI/180.
#define BETA    param->p[15]*M_PI/180.
#define GAMMA   param->p[16]*M_PI/180.
#define PSI_DEG param->p[17]
#define TILT  param->p[18]*M_PI/180.
#define H_R  param->p[19]
#define PP   param->p[18]
#define QQ   param->p[19]
#define EPS1 param->p[18]
#define EPS2 param->p[19]
#define FMM  param->p[18]
#define FALPHA  param->p[19]
#define FN1  param->p[20]
#define FN2  param->p[21]
#define FN3  param->p[22]
#define FAA  param->p[23]
#define FBB  param->p[24]
#define SMM  param->p[25]
#define SALPHA  param->p[26]
#define SN1  param->p[27]
#define SN2  param->p[28]
#define SN3  param->p[29]
#define SAA  param->p[30]
#define SBB  param->p[31]
#define RADIUS  param->p[32]
#define PITCH  param->p[33]
#define SGAMMA  param->p[34]
#define TURNS  param->p[35]
#define XX param->p[MAXPAR-1]
#define YY param->p[MAXPAR-2]
#define ZZ param->p[MAXPAR-3]
#define QQX param->p[MAXPAR-4]
#define QQY param->p[MAXPAR-5]
#define QQZ param->p[MAXPAR-6]
#define RR param->p[MAXPAR-7]
#define THETA param->p[MAXPAR-7]
#define UU param->p[MAXPAR-8]
#define PHI param->p[MAXPAR-8]

#define EPS_OH 1e-4
#endif
