/*
 * cuh2_mex.c - an interface to the CuH2 potential of the Jonsson group
 *
 *  Created on: 25 April 2023
 *      Author: Rohit Goswami
 *     Company: University of Iceland
 *     License: MIT
 *
 * The calling syntax is:
 *
 *    EF = cuh2_mex(posMatrix, atmNrsMat, boxMat)
 *
 *    posMatrix  natoms x 3 double, one x,y,z per row, in Angstrom
 *    atmNrsMat  natoms int32, 29 (Cu) or 1 (H), in any order
 *    boxMat     3 x 3 double, the diagonal periodic box, in Angstrom
 *    EF         struct with the energy in eV and the natoms x 3 forces in
 *               eV/Angstrom, row i for the atom in row i of posMatrix
 *
 * MATLAB and GNU Octave store a matrix column by column. The potential reads
 * and writes x,y,z atom by atom, and it takes every Cu atom before the first H
 * atom. The gateway converts in both directions.
 *
 * The potential ends the process on input it cannot handle, which would take
 * MATLAB along, so the gateway checks for those cases first.
 *
 * This is a MEX file for MATLAB and GNU Octave.
 */

#include "cuh2_mex.h"

/* Real, full and double, the only kind of matrix mxGetPr can read here */
static int is_real_matrix(const mxArray *arr) {
  return mxIsDouble(arr) && !mxIsComplex(arr) && !mxIsSparse(arr);
}

/* The gateway function */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]) {
  /* Ensure valid inputs */
  if (nrhs != 3) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidNumInputs",
                      "Three input arguments required.");
  } else if (nlhs > 1) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:maxlhs", "Too many output arguments.");
  }

  if (!is_real_matrix(R_IN)) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidT",
                      "First input, positions, must be a real matrix.");
  } else if (mxGetN(R_IN) != 3 || mxGetM(R_IN) == 0) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidT",
                      "Positions must be one x,y,z per row.");
  } else if (mxGetM(R_IN) > CUH2_MAX_ATOMS) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:tooManyAtoms",
                      "The potential handles at most %d atoms.",
                      CUH2_MAX_ATOMS);
  }

  if (!mxIsInt32(ATMNRS_IN)) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidT",
                      "Second input, atomic numbers, must be an int32 vector.");
  } else if (mxGetNumberOfElements(ATMNRS_IN) != mxGetM(R_IN)) {
    mexErrMsgIdAndTxt(
        "MATLAB:cuh2pot:invalidT",
        "Atomic number vector not the same size as the number of atoms.");
  }

  if (!is_real_matrix(BOX_IN) || mxGetM(BOX_IN) != 3 || mxGetN(BOX_IN) != 3) {
    mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidT",
                      "Third input, box, must be a real 3x3 matrix.");
  }

  const double *R = mxGetPr(R_IN);
  const int32_t *atomicNrs = (const int32_t *)mxGetData(ATMNRS_IN);
  const double *box_in = mxGetPr(BOX_IN);
  const int natoms = (int)mxGetM(R_IN);

  /* Only diagonal boxes are supported for CuH2 */
  double box[3];
  for (int col = 0; col < 3; col++) {
    for (int row = 0; row < 3; row++) {
      const double val = box_in[col * 3 + row];
      if (row != col ? val != 0 : !(val > 0 && mxIsFinite(val))) {
        mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidBox",
                          "Box must be diagonal with positive lengths.");
      }
    }
    box[col] = box_in[col * 3 + col];
  }

  /* slot[idx] is the place of row idx in the kernel's order: Cu, then H */
  int natms[2] = {0, 0};
  for (int idx = 0; idx < natoms; idx++) {
    if (atomicNrs[idx] == 29) {
      natms[0] += 1; // Cu
    } else if (atomicNrs[idx] == 1) {
      natms[1] += 1; // H
    } else {
      mexErrMsgIdAndTxt(
          "MATLAB:cuh2pot:invalidT",
          "Only 29(Cu) and 1 (H), are allowed in the atomic numbers input");
    }
  }
  int *slot = (int *)mxMalloc(natoms * sizeof(int));
  int next[2] = {0, natms[0]};
  for (int idx = 0; idx < natoms; idx++) {
    slot[idx] = next[atomicNrs[idx] == 1]++;
  }

  /* The kernel finds the nearest image with a single step of one box length,
   * which is enough once every atom is inside the box. */
  double *R_atoms = (double *)mxMalloc(natoms * 3 * sizeof(double));
  for (int idx = 0; idx < natoms; idx++) {
    for (int jdx = 0; jdx < 3; jdx++) {
      double val = R[jdx * natoms + idx];
      if (!mxIsFinite(val)) {
        mexErrMsgIdAndTxt("MATLAB:cuh2pot:invalidT",
                          "Positions must be finite.");
      }
      val -= box[jdx] * floor(val / box[jdx]);
      R_atoms[slot[idx] * 3 + jdx] = val < box[jdx] ? val : 0;
    }
  }
  /* The distance is the kernel's own, which stops at zero */
  for (int idx = 0; idx < natoms; idx++) {
    for (int other = 0; other < idx; other++) {
      double dist2 = 0;
      for (int jdx = 0; jdx < 3; jdx++) {
        double del = R_atoms[idx * 3 + jdx] - R_atoms[other * 3 + jdx];
        if (fabs(del) > 0.5 * box[jdx]) {
          del *= 1 - box[jdx] / fabs(del);
        }
        dist2 += del * del;
      }
      if (!(dist2 > 0)) {
        mexErrMsgIdAndTxt("MATLAB:cuh2pot:coincidentAtoms",
                          "Two atoms have the same position.");
      }
    }
  }

  /* Call! */
  double e_val = 0;
  double *F_atoms = (double *)mxMalloc(natoms * 3 * sizeof(double));
  c_force_eam(natms, natoms * 3, box, R_atoms, F_atoms, &e_val);

  /* Back to one row per atom in the order of the input */
  mxArray *forces = mxCreateDoubleMatrix(natoms, 3, mxREAL);
  double *F = mxGetPr(forces);
  for (int idx = 0; idx < natoms; idx++) {
    for (int jdx = 0; jdx < 3; jdx++) {
      F[jdx * natoms + idx] = F_atoms[slot[idx] * 3 + jdx];
    }
  }
  mxFree(F_atoms);
  mxFree(R_atoms);
  mxFree(slot);

  /* MATLAB structure for outputs */
  const char *onames[] = {"energy", "forces"};
  mxArray *oarray = mxCreateStructMatrix(1, 1, 2, onames);
  mxSetField(oarray, 0, "energy", mxCreateDoubleScalar(e_val));
  mxSetField(oarray, 0, "forces", forces);

  EF_OUT = oarray;
}
