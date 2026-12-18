/* shim: replaces the SASfit private.h of plugin generalized_johnson_distribution (tests/studio/port_reference/import_plugin.py) */
#ifndef SHIM_GENERALIZED_JOHNSON_DISTRIBUTION_PRIVATE_H
#define SHIM_GENERALIZED_JOHNSON_DISTRIBUTION_PRIVATE_H
#include <sasfit_shim.h>

scalar sasfit_sd_g_c_pdf(scalar x, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_v(scalar p, sasfit_param * param, int dist);
scalar sasfit_sd_g_c_pdf_b(scalar x, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_b_f(scalar q, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_b_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_g_c_pdf_s(scalar x, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_s_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_c_pdf_s_v(scalar p, sasfit_param * param, int dist);
scalar sasfit_sd_g_l_pdf(scalar x, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_v(scalar p, sasfit_param * param, int dist);
scalar sasfit_sd_g_l_pdf_b(scalar x, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_b_f(scalar q, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_b_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_g_l_pdf_s(scalar x, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_s_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_l_pdf_s_v(scalar p, sasfit_param * param, int dist);
scalar sasfit_sd_g_n_pdf(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_v(scalar p, sasfit_param * param, int dist);
scalar sasfit_sd_g_n_pdf_b(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_b_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_b_v(scalar q, sasfit_param * param, int dist);
scalar sasfit_sd_g_n_pdf_s(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_s_f(scalar x, sasfit_param * param);
scalar sasfit_sd_g_n_pdf_s_v(scalar p, sasfit_param * param, int dist);

//
// add local defines here:
// #define P0 param->p[0]
//
#endif
