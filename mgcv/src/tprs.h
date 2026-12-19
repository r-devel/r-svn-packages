/* tprs.h: thin plate regression splines */
#ifndef MGCV_TPRS_H
#define MGCV_TPRS_H

int null_space_dimension(int d,int m);
double eta_const(int m,int d);
/* Pack the sorted distinct rows of n by d X with the returned row count
   as leading dimension; ind maps each original row to its zero-based result. */
int Xd_strip(double *X,int *ind,int n,int d);

#endif
