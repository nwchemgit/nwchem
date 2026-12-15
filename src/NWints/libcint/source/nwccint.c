/*
 * C glue between NWChem and libcint (https://github.com/sunqm/libcint).
 *
 * libcint describes a molecule with three flat tables (atm, bas, env).
 * This file owns them.  NWChem registers every basis-function shell once
 * (nwccint_shell) and afterwards refers to a shell by the index that call
 * returned.  The integral routines return Cartesian blocks in NWChem's
 * memory order, so the Fortran side only has to apply NWChem's own
 * Cartesian->spherical transformation (as for the Simint interface).
 *
 * Memory order: NWChem blocks have the LAST shell index running fastest,
 * (i,j|k,l) -> eri(l,k,j,i); libcint has the FIRST shell fastest.  The
 * 4c/3c/2c integrals are symmetric under reversing the shell list, so
 * we simply hand libcint the shells in reverse order.  Inside a shell,
 * function index = (contraction-1)*ncart + cartesian component in both
 * codes.
 *
 * Only the C int / double types are used, so the glue does not depend on
 * how NWChem was built (4- or 8-byte Fortran integers).
 */
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <cint.h>
#include <cint_funcs.h>

#define NWCCINT_MAXSHELL_AM 15

/* call counters, printed by nwccint_reset when NWCCINT_STATS is set */
static long ncall[10];
static const char *cname[10] = {"eri4","eri3","eri2","1e S/T/V","eri4d","eri3d","eri2d","1e deriv"};

static int     *atm = NULL, *bas = NULL;
static double  *env = NULL;
static int      natm = 0, nbas = 0, cap_atm = 0, cap_bas = 0;
static size_t   nenv = 0, cap_env = 0;
static CINTOpt *opt_eri = NULL;
static double  *cache = NULL;
static size_t   cache_n = 0;
static double  *wrk = NULL;
static size_t   wrk_n = 0;
static int      committed = 0;

static void grow_env(size_t need)
{
  if (need > cap_env) {
    size_t n = cap_env ? cap_env : 4096;
    while (n < need) n *= 2;
    env = (double *)realloc(env, n * sizeof(double));
    cap_env = n;
  }
}

void nwccint_reset(void)
{
  if (getenv("NWCCINT_STATS")) {
    int k;
    for (k = 0; k < 8; k++)
      if (ncall[k]) fprintf(stderr, "nwccint: %-9s calls %ld\n", cname[k], ncall[k]);
  }
  memset(ncall, 0, sizeof(ncall));
  if (opt_eri) { CINTdel_optimizer(&opt_eri); opt_eri = NULL; }
  free(atm); free(bas); free(env); free(cache); free(wrk);
  atm = bas = NULL; env = NULL; cache = NULL; wrk = NULL;
  natm = nbas = cap_atm = cap_bas = 0;
  nenv = cap_env = 0; cache_n = wrk_n = 0; committed = 0;
  grow_env(PTR_ENV_START);
  nenv = PTR_ENV_START;
  memset(env, 0, PTR_ENV_START * sizeof(double));
}

/* atom (centre); identical coordinates share one entry.  The charge is
   used by the nuclear attraction integrals only.  It is stored as a
   FRAC_CHARGE_NUC (libcint takes abs() of the integer CHARGE_OF slot,
   which would turn the negative charges of Bq centres into positive
   ones, and cannot hold fractional charges).  Returns the index. */
int nwccint_atom(double q, double x, double y, double z)
{
  int i;
  for (i = 0; i < natm; i++) {
    const double *c = env + atm[ATM_SLOTS*i + PTR_COORD];
    if (c[0] == x && c[1] == y && c[2] == z) {
      if (q != 0.0 && env[atm[ATM_SLOTS*i + PTR_FRAC_CHARGE]] == 0.0) {
        env[atm[ATM_SLOTS*i + PTR_FRAC_CHARGE]] = q;
        atm[ATM_SLOTS*i + CHARGE_OF] = (int)lround(fabs(q)) + 1;
      }
      return i;
    }
  }
  if (natm == cap_atm) {
    cap_atm = cap_atm ? 2*cap_atm : 64;
    atm = (int *)realloc(atm, (size_t)cap_atm * ATM_SLOTS * sizeof(int));
  }
  grow_env(nenv + 4);
  env[nenv] = x; env[nenv+1] = y; env[nenv+2] = z; env[nenv+3] = q;
  memset(atm + ATM_SLOTS*natm, 0, ATM_SLOTS * sizeof(int));
  atm[ATM_SLOTS*natm + CHARGE_OF] = (q != 0.0) ? (int)lround(fabs(q)) + 1 : 0;
  atm[ATM_SLOTS*natm + PTR_COORD] = (int)nenv;
  atm[ATM_SLOTS*natm + NUC_MOD_OF] = FRAC_CHARGE_NUC;
  atm[ATM_SLOTS*natm + PTR_FRAC_CHARGE] = (int)(nenv + 3);
  nenv += 4;
  return natm++;
}

static double common_fac(int l)
{
  /* libcint multiplies s and p functions by sqrt((2l+1)/(4 pi)) */
  if (l == 0) return 0.282094791773878143;
  if (l == 1) return 0.488602511902919921;
  return 1.0;
}

/* register a shell.  coef is nprim x nctr, contraction g at (g-1)*nprim
   (the layout bas_get_coeff returns).  The coefficients are those of
   plain x^a y^b z^c exp(-alpha r^2) primitives, as for Simint.
   Returns the shell index. */
int nwccint_shell(int l, int nprim, int nctr, const double *expo,
                  const double *coef, double x, double y, double z)
{
  int ia = nwccint_atom(0.0, x, y, z), i;
  double f = 1.0 / common_fac(l);
  if (nbas == cap_bas) {
    cap_bas = cap_bas ? 2*cap_bas : 256;
    bas = (int *)realloc(bas, (size_t)cap_bas * BAS_SLOTS * sizeof(int));
  }
  grow_env(nenv + (size_t)nprim * (1 + nctr));
  memcpy(env + nenv, expo, nprim * sizeof(double));
  for (i = 0; i < nprim * nctr; i++) env[nenv + nprim + i] = coef[i] * f;
  memset(bas + BAS_SLOTS*nbas, 0, BAS_SLOTS * sizeof(int));
  bas[BAS_SLOTS*nbas + ATOM_OF]  = ia;
  bas[BAS_SLOTS*nbas + ANG_OF]   = l;
  bas[BAS_SLOTS*nbas + NPRIM_OF] = nprim;
  bas[BAS_SLOTS*nbas + NCTR_OF]  = nctr;
  bas[BAS_SLOTS*nbas + PTR_EXP]  = (int)nenv;
  bas[BAS_SLOTS*nbas + PTR_COEFF]= (int)(nenv + nprim);
  nenv += (size_t)nprim * (1 + nctr);
  return nbas++;
}

void nwccint_commit(void)
{
  if (opt_eri) { CINTdel_optimizer(&opt_eri); opt_eri = NULL; }
  if (nbas > 0) int2e_optimizer(&opt_eri, atm, natm, bas, nbas, env);
  committed = 1;
}

int nwccint_ncart(int sh)   /* functions in the Cartesian block of a shell */
{
  return CINTcgto_cart(sh, bas);
}

static void need_cache(size_t n)
{
  if (n > cache_n) { cache = (double *)realloc(cache, n * sizeof(double)); cache_n = n; }
}
static double *get_wrk(size_t n)
{
  if (n > wrk_n) { wrk = (double *)realloc(wrk, n * sizeof(double)); wrk_n = n; }
  return wrk;
}

extern CINTIntegralFunction int2c2e_cart;

typedef CACHE_SIZE_T (*intfn)(double *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *, CINTOpt *, double *);

/* generic driver: calls fn for the shells in shls[0..n-1] (libcint
   order); zero-fills out if everything is screened.  nout = block size */
static int drive(intfn fn, int *shls, size_t nout, int ncomp, double *out, CINTOpt *opt)
{
  size_t ncache = (size_t)fn(NULL, NULL, shls, atm, natm, bas, nbas, env, opt, NULL);
  int not0;
  need_cache(ncache + 64);
  not0 = (int)fn(out, NULL, shls, atm, natm, bas, nbas, env, opt, cache);
  if (!not0) memset(out, 0, nout * ncomp * sizeof(double));
  return not0;
}

static size_t nfun(int sh) { return (size_t)CINTcgto_cart(sh, bas); }

/* (ab|cd) -> out(d,c,b,a) */
int nwccint_eri4(int a, int b, int c, int d, double *out)
{
  ncall[0]++;
  int shls[4] = { d, c, b, a };
  size_t n = nfun(a) * nfun(b) * nfun(c) * nfun(d);
  return drive(int2e_cart, shls, n, 1, out, opt_eri);
}

/* (a|bc) -> out(c,b,a) : 3-centre, a is the "auxiliary" shell */
int nwccint_eri3(int a, int b, int c, double *out)
{
  ncall[1]++;
  int shls[3] = { c, b, a };
  size_t n = nfun(a) * nfun(b) * nfun(c);
  return drive(int3c2e_cart, shls, n, 1, out, NULL);
}

/* (a|b) -> out(b,a) */
int nwccint_eri2(int a, int b, double *out)
{
  ncall[2]++;
  int shls[2] = { b, a };
  size_t n = nfun(a) * nfun(b);
  return drive(int2c2e_cart, shls, n, 1, out, NULL);
}

/* overlap, kinetic, nuclear attraction (nuclei = atoms registered with
   a charge): out(j,i) */
int nwccint_ovlp(int a, int b, double *out)
{ ncall[3]++; int shls[2] = { b, a }; return drive(int1e_ovlp_cart, shls, nfun(a)*nfun(b), 1, out, NULL); }
int nwccint_kin(int a, int b, double *out)
{ int shls[2] = { b, a }; return drive(int1e_kin_cart, shls, nfun(a)*nfun(b), 1, out, NULL); }
int nwccint_nuc(int a, int b, double *out)
{ int shls[2] = { b, a }; return drive(int1e_nuc_cart, shls, nfun(a)*nfun(b), 1, out, NULL); }

/* ------------------------------------------------------------------
 * First derivatives.
 *
 * libcint's "ip" integrals differentiate the basis function with respect
 * to the electron coordinate, i.e. d/dr phi_A = - d/dA phi_A, so every
 * block is multiplied by -1 to get derivatives with respect to the
 * nuclear position.  NWChem wants eri(nint,3,4): for each of the (up to)
 * four centres a block of 3 x nint (x,y,z slowest).  libcint differentiates
 * the FIRST function only, so a centre that is not "first and fastest" in
 * NWChem's memory order is obtained with another shell order and a
 * permutation; the last centre follows from translational invariance
 * (the four derivatives sum to zero).
 * ---------------------------------------------------------------- */
extern CINTIntegralFunction int2e_ip1_cart;
extern CINTIntegralFunction int3c2e_ip1_cart;
extern CINTIntegralFunction int3c2e_ip2_cart;
extern CINTIntegralFunction int2c2e_ip2_cart;

static void scale_neg(double *p, size_t n) { size_t i; for (i = 0; i < n; i++) p[i] = -p[i]; }

/* (ab|cd) derivatives: out(nint,3,4) */
int nwccint_eri4d(int a, int b, int c, int d, double *out)
{
  ncall[4]++;
  size_t na = nfun(a), nb = nfun(b), nc = nfun(c), nd = nfun(d);
  size_t n = na*nb*nc*nd, i, ia, ib, ic, id;
  int comp, not0 = 0;
  double *tmp = get_wrk(3*n), *dA = out, *dB = out + 3*n, *dC = out + 6*n, *dD = out + 9*n;
  int sh[4];
  /* centre D: (dc|ba), first = D, layout d fastest */
  sh[0] = d; sh[1] = c; sh[2] = b; sh[3] = a;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, dD, NULL);
  scale_neg(dD, 3*n);
  /* centre C: (cd|ab), layout c fastest -> permute to d fastest */
  sh[0] = c; sh[1] = d; sh[2] = a; sh[3] = b;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, tmp, NULL);
  for (comp = 0; comp < 3; comp++) {
    const double *s = tmp + comp*n; double *t = dC + comp*n;
    for (ib = 0; ib < nb; ib++) for (ia = 0; ia < na; ia++)
      for (id = 0; id < nd; id++) for (ic = 0; ic < nc; ic++)
        t[id + nd*(ic + nc*(ib + nb*ia))] = -s[ic + nc*(id + nd*(ia + na*ib))];
  }
  /* centre B: (ba|dc), layout b fastest */
  sh[0] = b; sh[1] = a; sh[2] = d; sh[3] = c;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, tmp, NULL);
  for (comp = 0; comp < 3; comp++) {
    const double *s = tmp + comp*n; double *t = dB + comp*n;
    for (ib = 0; ib < nb; ib++) for (ia = 0; ia < na; ia++)
      for (id = 0; id < nd; id++) for (ic = 0; ic < nc; ic++)
        t[id + nd*(ic + nc*(ib + nb*ia))] = -s[ib + nb*(ia + na*(id + nd*ic))];
  }
  for (i = 0; i < 3*n; i++) dA[i] = -(dB[i] + dC[i] + dD[i]);
  return not0;
}

/* (a|bc) derivatives as the 4-centre-like eri(nint,3,4): slots
   1 = a (auxiliary), 2 = 0 (dummy), 3 = b, 4 = c */
int nwccint_eri3d(int a, int b, int c, double *out)
{
  ncall[5]++;
  size_t n = nfun(a)*nfun(b)*nfun(c), i;
  int sh[3] = { c, b, a }, not0 = 0;
  double *dA = out, *dX = out + 3*n, *dB = out + 6*n, *dC = out + 9*n;
  memset(dX, 0, 3*n*sizeof(double));
  not0 |= drive(int3c2e_ip1_cart, sh, n, 3, dC, NULL);   /* first centre = c */
  scale_neg(dC, 3*n);
  not0 |= drive(int3c2e_ip2_cart, sh, n, 3, dA, NULL);   /* auxiliary a */
  scale_neg(dA, 3*n);
  for (i = 0; i < 3*n; i++) dB[i] = -(dA[i] + dC[i]);
  return not0;
}

/* (a|b) derivatives: eri(nint,3,4), slots 1 = a, 3 = b, 2 and 4 zero */
int nwccint_eri2d(int a, int b, double *out)
{
  ncall[6]++;
  size_t n = nfun(a)*nfun(b), i;
  int sh[2] = { b, a }, not0;
  double *dA = out, *dX = out + 3*n, *dB = out + 6*n, *dY = out + 9*n;
  memset(dX, 0, 3*n*sizeof(double));
  memset(dY, 0, 3*n*sizeof(double));
  not0 = drive(int2c2e_ip2_cart, sh, n, 3, dA, NULL);    /* second centre = a */
  scale_neg(dA, 3*n);
  for (i = 0; i < 3*n; i++) dB[i] = -dA[i];
  return not0;
}

/* ------------------------------------------------------------------
 * 1e derivative integrals for intd_1eh1: kinetic energy (Ta(nint,3,2):
 * d/dA, d/dB) and nuclear attraction (H1a(nint,3,nat), derivatives with
 * respect to every nucleus that carries a charge, plus the two basis
 * function centres).  libcint differentiates the first function with
 * respect to the electron coordinate (see above: factor -1).  The
 * nuclear derivative of the operator -Z/|r-C| follows from translational
 * invariance, so each charge needs <grad i|1/r_C|j> and <grad j|1/r_C|i>.
 * ---------------------------------------------------------------- */
extern CINTIntegralFunction int1e_ipkin_cart;
extern CINTIntegralFunction int1e_iprinv_cart;

int nwccint_c_1eh1d(int a, int b, int nat, const double *zq, const double *xyz,
                  int iatom, int jatom, int dot, double *H1a, double *Ta)
{
  ncall[7]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, i, ia, jb;
  int c, comp, shla[2] = { a, b }, shlb[2] = { b, a };
  double *w = get_wrk(6*n), *rawA = w, *rawB = w + 3*n;
  double *tr = (double *)malloc(3*n*sizeof(double));
  memset(H1a, 0, 3*n*(size_t)nat*sizeof(double));
  /* kinetic: d/dA = - <grad i|T|j>, d/dB = -d/dA */
  if (dot) {
    drive(int1e_ipkin_cart, shla, n, 3, rawA, NULL);
    for (comp = 0; comp < 3; comp++)
      for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++)
        Ta[jb + nb*ia + n*comp] = -rawA[comp*n + ia + na*jb];
    for (i = 0; i < 3*n; i++) Ta[3*n + i] = -Ta[i];
  }
  for (c = 0; c < nat; c++) {
    if (zq[c] == 0.0) continue;
    env[PTR_RINV_ORIG]   = xyz[3*c];
    env[PTR_RINV_ORIG+1] = xyz[3*c+1];
    env[PTR_RINV_ORIG+2] = xyz[3*c+2];
    drive(int1e_iprinv_cart, shla, n, 3, rawA, NULL);   /* i fastest */
    drive(int1e_iprinv_cart, shlb, n, 3, rawB, NULL);   /* j fastest */
    for (comp = 0; comp < 3; comp++)
      for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++)
        tr[comp*n + jb + nb*ia] = rawA[comp*n + ia + na*jb];
    for (i = 0; i < 3*n; i++) {
      double dA = zq[c] * tr[i], dB = zq[c] * rawB[i];
      H1a[3*n*(size_t)iatom + i] += dA;
      H1a[3*n*(size_t)jatom + i] += dB;
      H1a[3*n*(size_t)c     + i] -= dA + dB;
    }
  }
  free(tr);
  return 1;
}
