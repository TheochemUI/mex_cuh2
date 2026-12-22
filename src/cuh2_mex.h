/*
 *  Created on: 25 April 2023
 *      Author: Rohit Goswami
 *     Company: University of Iceland
 *     License: MIT
 */
#ifndef CUH2_MEX_H_
#define CUH2_MEX_H_

#include <math.h>
#include <stdint.h>

#include "mex.h"

/* maxatoms in src/fortran/eam_dat.f90, the size of the kernel's arrays */
#define CUH2_MAX_ATOMS 500

/* Fortran ISO_C_BINDING function */
extern void c_force_eam(const int *natms, int ndim, const double *box,
                        const double *R, double *F, double *U);

/* Entry point for MATLAB */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);

/* Input Arguments */
#define R_IN prhs[0]
#define ATMNRS_IN prhs[1]
#define BOX_IN prhs[2]
/* Output Arguments */
#define EF_OUT plhs[0]

#endif // CUH2_MEX_H_
