#pragma once
#include <gsl/gsl_version.h>
#ifdef __cplusplus
extern "C" {
#endif
double Rf_pnorm5(double,double,double,int,int); double Rf_qnorm5(double,double,double,int,int);
#ifdef __cplusplus
}
#endif
static inline double gsl_cdf_ugaussian_P(double x){return Rf_pnorm5(x,0,1,1,0);}
static inline double gsl_cdf_ugaussian_Pinv(double p){return Rf_qnorm5(p,0,1,1,0);}
