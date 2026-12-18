/*
 * Author(s) of this file:
 *   Joachim Kohlbrecher (joachim.kohlbrecher@psi.ch)
 */

#include "include/private.h"
#include <sasfit_error_ff.h>

// define shortcuts for local parameters/variables
#define R_POLAR	fabs(param->p[0])
#define R_EQUATORIAL	fabs(param->p[1])
#define T	fabs(param->p[2])
#define R	param->p[3]
#define ETACORE_H	param->p[4]
#define ETACORE_D	param->p[5]
#define ETASH_H	param->p[6]
#define ETASH_D	param->p[7]
#define D2O	param->p[8]
#define XC_C	fabs(param->p[9])
#define XC_SH	fabs(param->p[10])
#define XC_SOLV fabs(param->p[11])
#define XSH_SOLV	fabs(param->p[12])

#define Q           param->p[MAXPAR-1]
#define ETA_SOLV    param->p[MAXPAR-2]
#define ETA_SH      param->p[MAXPAR-3]
#define ETA_CORE    param->p[MAXPAR-4]

#define ETA_D2O  6.3884E10
#define ETA_H2O -0.56096E10

scalar sasfit_ff_akaganeite_ellsh(scalar q, sasfit_param * param)
{
    sasfit_param subParam;
    scalar xsum;
	SASFIT_ASSERT_PTR(param); // assert pointer param is valid

	SASFIT_CHECK_COND1((q < 0.0), param, "q(%lg) < 0",q);
	SASFIT_CHECK_COND1((R_POLAR < 0.0), param, "R_polar(%lg) < 0",R_POLAR); // modify condition to your needs
	SASFIT_CHECK_COND1((R_EQUATORIAL < 0.0), param, "R_equqtorial(%lg) < 0",R_EQUATORIAL); // modify condition to your needs
	SASFIT_CHECK_COND1((T < 0.0), param, "t(%lg) < 0",T); // modify condition to your needs
	SASFIT_CHECK_COND1((R < 0.0), param, "r(%lg) < 0",R); // modify condition to your needs
	SASFIT_CHECK_COND1((D2O < 0.0), param, "D2O(%lg) < 0",D2O); // modify condition to your needs
	SASFIT_CHECK_COND1((D2O > 100.0), param, "D2O(%lg) > 100",D2O); // modify condition to your needs
	SASFIT_CHECK_COND1((XC_C < 0.0), param, "xc_c(%lg) < 0",XC_C); // modify condition to your needs
	SASFIT_CHECK_COND1((XC_SH < 0.0), param, "xc_sh(%lg) < 0",XC_SH); // modify condition to your needs
	SASFIT_CHECK_COND1((XC_SOLV < 0.0), param, "xc_solv(%lg) < 0",XC_SOLV); // modify condition to your needs
	SASFIT_CHECK_COND1((XSH_SOLV < 0.0), param, "xsh_solv(%lg) < 0",XSH_SOLV); // modify condition to your needs

	// insert your code here
	ETA_SOLV = (D2O*ETA_D2O   + (100-D2O)*ETA_H2O  )/100.;
	ETA_SH   = (D2O*ETASH_D   + (100-D2O)*ETASH_H  )/100.;
	ETA_CORE = (D2O*ETACORE_D + (100-D2O)*ETACORE_H)/100.;
/*
	if (q<0.07) {
        sasfit_out("ETA_SOLV=%lg\n",ETA_SOLV);
        sasfit_out("ETA_SH=%lg\n",ETA_SH);
        sasfit_out("ETA_CORE=%lg\n",ETA_CORE);
	}
*/
	xsum = XC_C+XC_SH;
	ETA_CORE =   XC_C /xsum * ETA_CORE
               + XC_SH/xsum * ETA_SH;
/*
    if (q<0.07) {
        sasfit_out("ETA_CORE2=%lg\n",ETA_CORE);
	}
*/
	Q=q;
	sasfit_init_param( &subParam );
	subParam.p[0]=R*R_POLAR;
	subParam.p[1]=R*R_EQUATORIAL;
	subParam.p[2]=0;
	subParam.p[3]=T;
	subParam.p[4]=0;
	subParam.p[5]=ETA_CORE;
	subParam.p[6]=ETA_SH;
	subParam.p[7]=ETA_SOLV;
	subParam.p[8]=XC_SOLV;
	subParam.p[9]=XSH_SOLV;

	return sasfit_ff_ellipsoidal_shell_2(q,&subParam);
}

scalar sasfit_ff_akaganeite_ellsh_f(scalar q, sasfit_param * param)
{
	SASFIT_ASSERT_PTR(param); // assert pointer param is valid

	// insert your code here
	return 0.0;
}

scalar sasfit_ff_akaganeite_ellsh_v(scalar q, sasfit_param * param, int dist)
{
	SASFIT_ASSERT_PTR(param); // assert pointer param is valid

	// insert your code here
	return 0.0;
}

