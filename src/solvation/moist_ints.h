#ifndef MOIST_INTS_H
#define MOIST_INTS_H

/* Cartesian Gaussian shells (general contractions already split into separate shells) */
typedef struct {
    int nsh;
    int nat;
    int ncart;          /* size of the Cartesian AO space */
    int lmax;
    const int *l;       /* [nsh] angular momentum */
    const int *nprim;   /* [nsh] */
    const int *poff;    /* [nsh] offset into exps/coefs */
    const double *exps; /* primitive exponents */
    const double *coefs;/* contraction coefficients incl. normalisation of the host */
    const double *xyz;  /* [3*nsh] shell centres, bohr */
    const int *atom;    /* [nsh] 0-based atom of the shell */
    const int *coff;    /* [nsh] offset of the shell in the Cartesian AO space */
} mn_basis;

#define MN_MAXBLK 1296

enum {
    MN_POT = 0,    /* out[nseg]      += sum_ab D_ab V_ab(i)                      */
    MN_FOCK = 1,   /* out[nc*nc]     += sum_i w_i V_ab(i)                        */
    MN_GRADC = 2,  /* out[3*nseg]    += sum_ab D_ab dV_ab(i)/dC                  */
    MN_HESSC = 3,  /* out[9*nseg]    += sum_ab D_ab d2V_ab(i)/dC dC              */
    MN_FOCKGC = 4, /* out[nc*nc]     += sum_i,k w_ik dV_ab(i)/dC_k               */
    MN_FORCE = 5,  /* out[3*nat]     += 2 sum_i w_i sum_{a in A,b} D_ab dV_ab(i)/dA        */
    MN_FORCE2 = 6, /* out[3*nat]     += 2 sum_i,k w_ik sum_{a in A,b} D_ab d2V_ab(i)/dA dC_k */
    MN_OVLP = 7    /* out[nc*nc]     = overlap matrix (no segments)                */
};

/* dens: Cartesian density (nc*nc, symmetric); w: weights; C: [3*nseg] charge positions (bohr);
 * xi: [nseg] inverse widths (1/bohr); segments ifirst, ifirst+istride, ... only.  Results are accumulated. */
int mn_compute(const mn_basis *b, int mode, const double *dens, const double *w, int nseg, const double *C,
               const double *xi, int ifirst, int istride, double *out);

int mn_nuclear(int nat, const double *Z, const double *R, int nseg, const double *C, const double *xi, int mask,
               double *phi, double *dphi, double *dxi, double *d2, double *d2x);

#endif
