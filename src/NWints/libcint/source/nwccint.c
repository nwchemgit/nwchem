#ifdef USE_LIBCINT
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
static long ncall[15];
static const char *cname[15] = {"eri4","eri3","eri2","1e S/T/V","eri4d","eri3d","eri2d","1e deriv","eri4dd","eri3dd","eri2dd","1e dd","1e pot","1e mpole","1e S/T d1"};

static int     *atm = NULL, *bas = NULL;
static double  *env = NULL;
static int      natm = 0, nbas = 0, cap_atm = 0, cap_bas = 0;
static size_t   nenv = 0, cap_env = 0;
static CINTOpt *opt_eri = NULL;
/* optimizers of the derivative and 3c/2c integrals, built on first use
   (they depend on the shell tables, so they are dropped at every commit) */
#define NOPT 16
static CINTOpt *opts[NOPT];
static void drop_opts(void)
{
  int k;
  for (k = 0; k < NOPT; k++) if (opts[k]) { CINTdel_optimizer(&opts[k]); opts[k] = NULL; }
}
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

/* NWCCINT_DD_MASK (default 127) switches parts of the libcint back end
   off for debugging; bits left out fall back to the default code:
   1 2e second derivatives, 2 T+V second derivatives, 4 overlap second
   derivatives, 8 first-derivative 1e, 16 S/T/V energies, 32 2e energies,
   64 multipoles */
int nwccint_c_ddon(int bit)
{
  static int mask = -1;
  if (mask < 0) { const char *e = getenv("NWCCINT_DD_MASK"); mask = e ? atoi(e) : 127; }
  return (mask & bit) != 0;
}

void nwccint_reset(void)
{
  if (getenv("NWCCINT_STATS")) {
    int k;
    for (k = 0; k < 15; k++)
      if (ncall[k]) fprintf(stderr, "nwccint: %-9s calls %ld\n", cname[k], ncall[k]);
  }
  memset(ncall, 0, sizeof(ncall));
  if (opt_eri) { CINTdel_optimizer(&opt_eri); opt_eri = NULL; }
  drop_opts();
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
  drop_opts();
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
static CINTOpt *get_cintopt(int k, CINTOptimizerFunction *f)
{
  if (!opts[k]) f(&opts[k], atm, natm, bas, nbas, env);
  return opts[k];
}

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
static int plain_eri4(int a, int b, int c, int d, double *out)
{
  ncall[0]++;
  int shls[4] = { d, c, b, a };
  size_t n = nfun(a) * nfun(b) * nfun(c) * nfun(d);
  return drive(int2e_cart, shls, n, 1, out, opt_eri);
}

/* (a|bc) -> out(c,b,a) : 3-centre, a is the "auxiliary" shell */
static int plain_eri3(int a, int b, int c, double *out)
{
  ncall[1]++;
  int shls[3] = { c, b, a };
  size_t n = nfun(a) * nfun(b) * nfun(c);
  return drive(int3c2e_cart, shls, n, 1, out, get_cintopt(0, int3c2e_optimizer));
}

/* (a|b) -> out(b,a) */
static int plain_eri2(int a, int b, double *out)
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
static int plain_eri4d(int a, int b, int c, int d, double *out)
{
  ncall[4]++;
  size_t na = nfun(a), nb = nfun(b), nc = nfun(c), nd = nfun(d);
  size_t n = na*nb*nc*nd, i, ia, ib, ic, id;
  int comp, not0 = 0;
  double *tmp = get_wrk(3*n), *dA = out, *dB = out + 3*n, *dC = out + 6*n, *dD = out + 9*n;
  int sh[4];
  /* centre D: (dc|ba), first = D, layout d fastest */
  sh[0] = d; sh[1] = c; sh[2] = b; sh[3] = a;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, dD, get_cintopt(1, int2e_ip1_optimizer));
  scale_neg(dD, 3*n);
  /* centre C: (cd|ab), layout c fastest -> permute to d fastest */
  sh[0] = c; sh[1] = d; sh[2] = a; sh[3] = b;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, tmp, get_cintopt(1, int2e_ip1_optimizer));
  for (comp = 0; comp < 3; comp++) {
    const double *s = tmp + comp*n; double *t = dC + comp*n;
    for (ib = 0; ib < nb; ib++) for (ia = 0; ia < na; ia++)
      for (id = 0; id < nd; id++) for (ic = 0; ic < nc; ic++)
        t[id + nd*(ic + nc*(ib + nb*ia))] = -s[ic + nc*(id + nd*(ia + na*ib))];
  }
  /* centre B: (ba|dc), layout b fastest */
  sh[0] = b; sh[1] = a; sh[2] = d; sh[3] = c;
  not0 |= drive(int2e_ip1_cart, sh, n, 3, tmp, get_cintopt(1, int2e_ip1_optimizer));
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
static int plain_eri3d(int a, int b, int c, double *out)
{
  ncall[5]++;
  size_t n = nfun(a)*nfun(b)*nfun(c), i;
  int sh[3] = { c, b, a }, not0 = 0;
  double *dA = out, *dX = out + 3*n, *dB = out + 6*n, *dC = out + 9*n;
  memset(dX, 0, 3*n*sizeof(double));
  not0 |= drive(int3c2e_ip1_cart, sh, n, 3, dC, get_cintopt(2, int3c2e_ip1_optimizer));   /* first centre = c */
  scale_neg(dC, 3*n);
  not0 |= drive(int3c2e_ip2_cart, sh, n, 3, dA, get_cintopt(3, int3c2e_ip2_optimizer));   /* auxiliary a */
  scale_neg(dA, 3*n);
  for (i = 0; i < 3*n; i++) dB[i] = -(dA[i] + dC[i]);
  return not0;
}

/* (a|b) derivatives: eri(nint,3,4), slots 1 = a, 3 = b, 2 and 4 zero */
static int plain_eri2d(int a, int b, double *out)
{
  ncall[6]++;
  size_t n = nfun(a)*nfun(b), i;
  int sh[2] = { b, a }, not0;
  double *dA = out, *dX = out + 3*n, *dB = out + 6*n, *dY = out + 9*n;
  memset(dX, 0, 3*n*sizeof(double));
  memset(dY, 0, 3*n*sizeof(double));
  not0 = drive(int2c2e_ip2_cart, sh, n, 3, dA, get_cintopt(4, int2c2e_ip2_optimizer));    /* second centre = a */
  scale_neg(dA, 3*n);
  for (i = 0; i < 3*n; i++) dB[i] = -dA[i];
  return not0;
}

/* ------------------------------------------------------------------
 * second derivatives of (ab|cd) for intdd_2e4c / intbdd_2e4c.
 * out(nint,78): the ten centre pairs AA AB AC AD BB BC BD CC CD DD in
 * NWChem's order (6 components for a diagonal pair, 9 otherwise).
 * libcint supplies AA, AB, AC, BB, BC, CC (ipip1, ipvip1, ip1ip2, which
 * carry (-1)^2 = +1); the rest follow from translational invariance.
 * ---------------------------------------------------------------- */
extern CINTIntegralFunction int2e_ipip1_cart;
extern CINTIntegralFunction int2e_ipvip1_cart;
extern CINTIntegralFunction int2e_ip1ip2_cart;
extern CINTIntegralFunction int3c2e_ipip1_cart;
extern CINTIntegralFunction int3c2e_ipip2_cart;
extern CINTIntegralFunction int3c2e_ipvip1_cart;
extern CINTIntegralFunction int3c2e_ip1ip2_cart;
extern CINTIntegralFunction int2c2e_ipip1_cart;
extern CINTIntegralFunction int2c2e_ip1ip2_cart;

/* src: libcint order, libcint shell k is NWChem position pos[k] (0..3 =
   a..d); dims[] = functions per NWChem position; dst: d fastest */
static void permute4(const double *src, double *dst, const int *pos, const size_t *dims)
{
  size_t ls[4], run = 1, ia, ib, ic, id;
  int k;
  for (k = 0; k < 4; k++) { ls[pos[k]] = run; run *= dims[pos[k]]; }
  for (ia = 0; ia < dims[0]; ia++) for (ib = 0; ib < dims[1]; ib++)
    for (ic = 0; ic < dims[2]; ic++) for (id = 0; id < dims[3]; id++)
      dst[id + dims[3]*(ic + dims[2]*(ib + dims[1]*ia))] =
        src[ia*ls[0] + ib*ls[1] + ic*ls[2] + id*ls[3]];
}

/* M[p][q][3*mu+nu] tensors for the four NWChem centre slots */
typedef struct { double *store; double *m[4][4][9]; size_t n; } d2set;

static void d2_alloc(d2set *t, size_t n)
{
  int p, q, mu;
  t->n = n;
  t->store = (double *)calloc(16*9*n, sizeof(double));
  for (p = 0; p < 4; p++) for (q = 0; q < 4; q++) for (mu = 0; mu < 9; mu++)
    t->m[p][q][mu] = t->store + ((size_t)(p*4+q)*9 + mu)*n;
}

/* M[q][p](mu,nu) = M[p][q](nu,mu) */
static void d2_transpose(d2set *t, int p, int q)
{
  int mu, nu;
  for (mu = 0; mu < 3; mu++) for (nu = 0; nu < 3; nu++)
    memcpy(t->m[q][p][mu*3+nu], t->m[p][q][nu*3+mu], t->n*sizeof(double));
}

/* M[p][r] = -(sum of M[p][q], q in qs[0..nq-1]) */
static void d2_sumrule(d2set *t, int p, int r, const int *qs, int nq)
{
  int mu, k; size_t i;
  for (mu = 0; mu < 9; mu++) {
    double *d = t->m[p][r][mu];
    for (i = 0; i < t->n; i++) d[i] = 0.0;
    for (k = 0; k < nq; k++) {
      const double *s = t->m[p][qs[k]][mu];
      for (i = 0; i < t->n; i++) d[i] -= s[i];
    }
  }
}

/* NWChem's 78-component order: AA AB AC AD BB BC BD CC CD DD */
static void d2_pack(const d2set *t, double *out)
{
  int p, q, mu, nu, blk = 0;
  for (p = 0; p < 4; p++) for (q = p; q < 4; q++)
    for (mu = 0; mu < 3; mu++) for (nu = (p == q ? mu : 0); nu < 3; nu++)
      memcpy(out + (size_t)(blk++)*t->n, t->m[p][q][mu*3+nu], t->n*sizeof(double));
}

/* compute one libcint second-derivative function (9 components) with the
   shells in sh[0..nsh-1], permute it into slot M[P][Q] */
static int d2_comp(d2set *t, intfn fn, CINTOpt *opt, const int *sh, const int *pos,
                   const size_t *dims, int P, int Q, double *raw)
{
  int mu, not0 = drive(fn, (int *)sh, t->n, 9, raw, opt);
  for (mu = 0; mu < 9; mu++) permute4(raw + (size_t)mu*t->n, t->m[P][Q][mu], pos, dims);
  return not0;
}

static int plain_eri4dd(int a, int b, int c, int d, double *out)
{
  ncall[8]++;
  size_t dims[4] = { nfun(a), nfun(b), nfun(c), nfun(d) };
  size_t n = dims[0]*dims[1]*dims[2]*dims[3];
  static const int pos_abcd[4] = {0,1,2,3}, pos_bacd[4] = {1,0,2,3},
                   pos_cdab[4] = {2,3,0,1};
  static const int s3[3] = {0,1,2};
  int sh_abcd[4] = {a,b,c,d}, sh_bacd[4] = {b,a,c,d}, sh_cdab[4] = {c,d,a,b};
  int p, not0 = 0;
  d2set t;
  double *raw = (double *)malloc(9*n*sizeof(double));
  d2_alloc(&t, n);
  not0 |= d2_comp(&t, int2e_ipip1_cart, get_cintopt(5, int2e_ipip1_optimizer),  sh_abcd, pos_abcd, dims, 0, 0, raw);
  not0 |= d2_comp(&t, int2e_ipip1_cart, get_cintopt(5, int2e_ipip1_optimizer),  sh_bacd, pos_bacd, dims, 1, 1, raw);
  not0 |= d2_comp(&t, int2e_ipip1_cart, get_cintopt(5, int2e_ipip1_optimizer),  sh_cdab, pos_cdab, dims, 2, 2, raw);
  not0 |= d2_comp(&t, int2e_ipvip1_cart, get_cintopt(6, int2e_ipvip1_optimizer), sh_abcd, pos_abcd, dims, 0, 1, raw);
  not0 |= d2_comp(&t, int2e_ip1ip2_cart, get_cintopt(7, int2e_ip1ip2_optimizer), sh_abcd, pos_abcd, dims, 0, 2, raw);
  not0 |= d2_comp(&t, int2e_ip1ip2_cart, get_cintopt(7, int2e_ip1ip2_optimizer), sh_bacd, pos_bacd, dims, 1, 2, raw);
  if (not0) {
    d2_transpose(&t, 0, 1); d2_transpose(&t, 0, 2); d2_transpose(&t, 1, 2);
    for (p = 0; p < 3; p++) d2_sumrule(&t, p, 3, (const int[]){0,1,2}, 3);
    for (p = 0; p < 3; p++) d2_transpose(&t, p, 3);
    d2_sumrule(&t, 3, 3, (const int[]){0,1,2}, 3);
    d2_pack(&t, out);
  } else memset(out, 0, 78*n*sizeof(double));
  (void)s3;
  free(raw); free(t.store);
  return not0;
}

/* (a|bc), a auxiliary: slots A = a, B = none (zero), C = b, D = c */
static int plain_eri3dd(int a, int b, int c, double *out)
{
  ncall[9]++;
  size_t dims[4] = { nfun(a), 1, nfun(b), nfun(c) };
  size_t n = dims[0]*dims[2]*dims[3];
  static const int pos_bc[4] = {2,3,0,1}, pos_cb[4] = {3,2,0,1};
  int sh_bca[3] = {b,c,a}, sh_cba[3] = {c,b,a}, not0 = 0, qs[2];
  d2set t;
  double *raw = (double *)malloc(9*n*sizeof(double));
  d2_alloc(&t, n);
  /* three-centre functions take their shells as (i,j|k) with k auxiliary;
     the fourth slot is padding in permute4 */
  not0 |= d2_comp(&t, int3c2e_ipvip1_cart, get_cintopt(8, int3c2e_ipvip1_optimizer), sh_bca, pos_bc, dims, 2, 3, raw);
  not0 |= d2_comp(&t, int3c2e_ip1ip2_cart, get_cintopt(9, int3c2e_ip1ip2_optimizer), sh_bca, pos_bc, dims, 2, 0, raw);
  not0 |= d2_comp(&t, int3c2e_ip1ip2_cart, get_cintopt(9, int3c2e_ip1ip2_optimizer), sh_cba, pos_cb, dims, 3, 0, raw);
  if (not0) {
    d2_transpose(&t, 2, 3); d2_transpose(&t, 2, 0); d2_transpose(&t, 3, 0);
    qs[0] = 2; qs[1] = 3; d2_sumrule(&t, 0, 0, qs, 2);
    qs[0] = 0; qs[1] = 3; d2_sumrule(&t, 2, 2, qs, 2);
    qs[0] = 0; qs[1] = 2; d2_sumrule(&t, 3, 3, qs, 2);
    d2_pack(&t, out);
  } else memset(out, 0, 78*n*sizeof(double));
  free(raw); free(t.store);
  return not0;
}

/* (a|b): slots A = a, C = b */
static int plain_eri2dd(int a, int b, double *out)
{
  ncall[10]++;
  size_t dims[4] = { nfun(a), 1, nfun(b), 1 };
  size_t n = dims[0]*dims[2];
  static const int pos_b[4] = {2,0,1,3};
  int sh_ba[2] = {b,a}, not0, qs[1];
  d2set t;
  double *raw = (double *)malloc(9*n*sizeof(double));
  d2_alloc(&t, n);
  not0 = d2_comp(&t, int2c2e_ip1ip2_cart, get_cintopt(10, int2c2e_ip1ip2_optimizer), sh_ba, pos_b, dims, 2, 0, raw);
  if (not0) {
    d2_transpose(&t, 2, 0);
    qs[0] = 2; d2_sumrule(&t, 0, 0, qs, 1);
    qs[0] = 0; d2_sumrule(&t, 2, 2, qs, 1);
    d2_pack(&t, out);
  } else memset(out, 0, 78*n*sizeof(double));
  free(raw); free(t.store);
  return not0;
}

/* ------------------------------------------------------------------
 * 1e second derivatives for intdd_1eov and intdd_1eh1 (the buffers of
 * hnd_stvintdd).  Every block is (nint,3,3) with the first Cartesian
 * index fastest; nint has the second shell fastest.
 *   S : didi, didj, copy of didj, djdj (only if doS)
 *   H : for each atom C, (i|d2V_C|j); then for each atom (di|dV_C|j);
 *       then (i|dV_C|dj); then V+T didi, didj, djdj (T only if doT)
 * libcint: ipiprinv = d_A d_A <i|1/r_C|j>, iprinvip = d_A d_B, with the
 * two (-1) factors of the "ip" convention cancelling.  V = -Z/r_C and
 * d_C = -(d_A + d_B) acting on <i|1/r_C|j>.
 * ---------------------------------------------------------------- */
extern CINTIntegralFunction int1e_ipipovlp_cart;
extern CINTIntegralFunction int1e_ipovlpip_cart;
extern CINTIntegralFunction int1e_ipipkin_cart;
extern CINTIntegralFunction int1e_ipkinip_cart;
extern CINTIntegralFunction int1e_ipiprinv_cart;
extern CINTIntegralFunction int1e_iprinvip_cart;

/* lib comp 3u+v, i fastest  ->  dst[idx + n*(u+3v)], j fastest */
static void d2_1e_store(const double *lib, size_t na, size_t nb, int a_fast, double *dst)
{
  size_t n = na*nb, ia, jb; int u, v;
  for (u = 0; u < 3; u++) for (v = 0; v < 3; v++) {
    const double *s = lib + (size_t)(3*u+v)*n; double *t = dst + (size_t)(u+3*v)*n;
    for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++)
      t[jb + nb*ia] = a_fast ? s[ia + na*jb] : s[jb + nb*ia];
  }
}

int nwccint_c_1edd(int a, int b, int nat, const double *zq, const double *xyz,
                   int doS, int doT, double *S, double *H)
{
  ncall[11]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, i, blk = 9*n;
  int c, u, v, shla[2] = { a, b }, shlb[2] = { b, a };
  double *w = (double *)malloc(9*n*sizeof(double)), *AA = (double *)malloc(9*n*sizeof(double));
  double *AB = (double *)malloc(9*n*sizeof(double)), *BB = (double *)malloc(9*n*sizeof(double));
  double *tA = (double *)malloc(9*n*sizeof(double)), *tAB = (double *)malloc(9*n*sizeof(double));
  double *tB = (double *)malloc(9*n*sizeof(double));
  double *VA = (double *)calloc(9*n, sizeof(double)), *VAB = (double *)calloc(9*n, sizeof(double));
  double *VB = (double *)calloc(9*n, sizeof(double));
  if (doS) {
    drive(int1e_ipipovlp_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, S);
    drive(int1e_ipovlpip_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, S + blk);
    memcpy(S + 2*blk, S + blk, blk*sizeof(double));
    drive(int1e_ipipovlp_cart, shlb, n, 9, w, NULL);  d2_1e_store(w, na, nb, 0, S + 3*blk);
  }
  if (nat <= 0) {   /* overlap only */
    free(w); free(AA); free(AB); free(BB); free(tA); free(tAB); free(tB);
    free(VA); free(VAB); free(VB);
    return 1;
  }
  memset(H, 0, (size_t)(3*nat + 3)*blk*sizeof(double));
  for (c = 0; c < nat; c++) {
    double z = zq[c];
    if (z == 0.0) continue;
    env[PTR_RINV_ORIG]   = xyz[3*c];
    env[PTR_RINV_ORIG+1] = xyz[3*c+1];
    env[PTR_RINV_ORIG+2] = xyz[3*c+2];
    drive(int1e_ipiprinv_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, AA);
    drive(int1e_iprinvip_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, AB);
    drive(int1e_ipiprinv_cart, shlb, n, 9, w, NULL);  d2_1e_store(w, na, nb, 0, BB);
    for (v = 0; v < 3; v++) for (u = 0; u < 3; u++) {
      const double *fa = AA + (size_t)(u+3*v)*n, *fb = AB + (size_t)(u+3*v)*n;
      const double *fba = AB + (size_t)(v+3*u)*n;          /* d_B,u d_A,v = AB(v,u) */
      const double *fbb = BB + (size_t)(u+3*v)*n;
      double *hf = H + (size_t)c*blk + (size_t)(u+3*v)*n;
      double *g2 = H + ((size_t)nat + c)*blk + (size_t)(u+3*v)*n;
      double *g3 = H + (2*(size_t)nat + c)*blk + (size_t)(u+3*v)*n;
      double *va = VA + (size_t)(u+3*v)*n, *vab = VAB + (size_t)(u+3*v)*n, *vb = VB + (size_t)(u+3*v)*n;
      for (i = 0; i < n; i++) {
        hf[i] = -z*(fa[i] + fb[i] + fba[i] + fbb[i]);
        g2[i] =  z*(fa[i] + fb[i]);
        g3[i] =  z*(fba[i] + fbb[i]);
        va[i]  -= z*fa[i];
        vab[i] -= z*fb[i];
        vb[i]  -= z*fbb[i];
      }
    }
  }
  if (doT) {
    drive(int1e_ipipkin_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, tA);
    drive(int1e_ipkinip_cart, shla, n, 9, w, NULL);  d2_1e_store(w, na, nb, 1, tAB);
    drive(int1e_ipipkin_cart, shlb, n, 9, w, NULL);  d2_1e_store(w, na, nb, 0, tB);
    for (i = 0; i < 9*n; i++) { VA[i] += tA[i]; VAB[i] += tAB[i]; VB[i] += tB[i]; }
  }
  memcpy(H + 3*(size_t)nat*blk,         VA,  blk*sizeof(double));
  memcpy(H + (3*(size_t)nat + 1)*blk,   VAB, blk*sizeof(double));
  memcpy(H + (3*(size_t)nat + 2)*blk,   VB,  blk*sizeof(double));
  free(w); free(AA); free(AB); free(BB); free(tA); free(tAB); free(tB);
  free(VA); free(VAB); free(VB);
  return 1;
}

/* potential of external point charges (COSMO surface charges, Bq, FDE
   nuclei): out(j,i) = -sum_c q_c <i|1/r_c|j>, q as for nuclei */
extern CINTIntegralFunction int1e_rinv_cart;
int nwccint_c_pot(int a, int b, int nq, const double *q, const double *xyz, double *out)
{
  ncall[12]++;
  size_t n = nfun(a)*nfun(b), i;
  int c, shl[2] = { b, a };
  double *w = get_wrk(n);
  for (i = 0; i < n; i++) out[i] = 0.0;
  for (c = 0; c < nq; c++) {
    if (q[c] == 0.0) continue;
    env[PTR_RINV_ORIG]   = xyz[3*c];
    env[PTR_RINV_ORIG+1] = xyz[3*c+1];
    env[PTR_RINV_ORIG+2] = xyz[3*c+2];
    if (!drive(int1e_rinv_cart, shl, n, 1, w, NULL)) continue;
    for (i = 0; i < n; i++) out[i] -= q[c]*w[i];
  }
  return 1;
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

int nwccint_c_1eh1d(int a, int b, int nat, int nout, const double *zq, const double *xyz,
                  int iatom, int jatom, int dot, double *H1a, double *Ta)
{
  ncall[7]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, i, ia, jb;
  int c, comp, shla[2] = { a, b }, shlb[2] = { b, a };
  double *w = get_wrk(6*n), *rawA = w, *rawB = w + 3*n;
  double *tr = (double *)malloc(3*n*sizeof(double));
  memset(H1a, 0, 3*n*(size_t)nout*sizeof(double));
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
      if (c < nout) H1a[3*n*(size_t)c + i] -= dA + dB;
    }
  }
  free(tr);
  return 1;
}

/* first derivatives of the overlap (op 0) or kinetic (op 1) block with
   respect to the two function centres: out(nint,3,2) = d/dA, d/dB with
   d/dB = -d/dA, in NWChem's layout (j fastest).  libcint differentiates
   the first function with respect to the electron coordinate, hence the
   minus sign. */
extern CINTIntegralFunction int1e_ipovlp_cart;

int nwccint_c_1esd(int a, int b, int op, double *out)
{
  ncall[14]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, i, ia, jb;
  int comp, shla[2] = { a, b };
  double *w = get_wrk(3*n);
  drive(op ? int1e_ipkin_cart : int1e_ipovlp_cart, shla, n, 3, w, NULL);
  for (comp = 0; comp < 3; comp++)
    for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++)
      out[jb + nb*ia + n*comp] = -w[comp*n + ia + na*jb];
  for (i = 0; i < 3*n; i++) out[3*n + i] = -out[i];
  return 1;
}

/* derivatives of sum_c q_c <i|1/r_c|j> in the sign convention of
   hf1d_cosmo (the potential of the charges enters like that of nuclei,
   -q/r) for a group of point charges that moves as one centre (the COSMO
   charges tied to one atom): H(nint,3,3) = d/dA, d/dB, d/dC with
   dC = -(dA + dB).  When both functions sit on the same atom hf1d_cosmo
   puts dA + dB in the first block and leaves the second empty, and the
   caller relies on that. */
int nwccint_c_1ecosd(int a, int b, int nq, const double *q, const double *xyz, double *H)
{
  ncall[7]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, i, ia, jb;
  int c, comp, shla[2] = { a, b }, shlb[2] = { b, a };
  double *w = get_wrk(6*n), *rawA = w, *rawB = w + 3*n;
  double *tr = (double *)malloc(3*n*sizeof(double));
  int same = bas[BAS_SLOTS*a + ATOM_OF] == bas[BAS_SLOTS*b + ATOM_OF];
  memset(H, 0, 9*n*sizeof(double));
  for (c = 0; c < nq; c++) {
    if (q[c] == 0.0) continue;
    env[PTR_RINV_ORIG]   = xyz[3*c];
    env[PTR_RINV_ORIG+1] = xyz[3*c+1];
    env[PTR_RINV_ORIG+2] = xyz[3*c+2];
    drive(int1e_iprinv_cart, shla, n, 3, rawA, NULL);
    drive(int1e_iprinv_cart, shlb, n, 3, rawB, NULL);
    for (comp = 0; comp < 3; comp++)
      for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++)
        tr[comp*n + jb + nb*ia] = rawA[comp*n + ia + na*jb];
    for (i = 0; i < 3*n; i++) {
      double dA = q[c] * tr[i], dB = q[c] * rawB[i];
      if (same) { H[i] += dA + dB; }
      else { H[i] += dA; H[3*n + i] += dB; }
      H[6*n + i] -= dA + dB;
    }
  }
  free(tr);
  return 1;
}

/* ------------------------------------------------------------------
 * Coulomb attenuation (the case.fh state of NWChem, set by the Fortran
 * wrappers before every 2e call).  mode 1: alpha/r + beta erf(w r)/r
 * (libcint: omega > 0 is the long-range erf part); mode 2: the pure
 * short-range operator erfc(w r)/r (cam_srhf) = 1/r - erf(w r)/r.  libcint
 * reads omega from env[PTR_RANGE_OMEGA], so a combination needs one call
 * per operator.
 * ---------------------------------------------------------------- */
static int    rs_mode = 0;
static double rs_alpha = 0.0, rs_beta = 0.0, rs_omega = 0.0;

void nwccint_c_rs(int mode, double alpha, double beta, double omega)
{
  rs_mode = (omega > 0.0 && mode != 0) ? 1 : 0;
  rs_alpha = alpha; rs_beta = beta; rs_omega = omega;
  /* the short-range operator erfc(w r)/r is 1/r - erf(w r)/r: libcint's
     own negative-omega form is not used */
  if (mode == 2) { rs_alpha = 1.0; rs_beta = -1.0; }
}

#define RS_RUN(CALL_OUT, CALL_TMP, NT, OUT)                                  \
  if (rs_mode == 0) return CALL_OUT;                                         \
  else {                                                                     \
    int r1 = 0, r2; size_t i_; double *tmp_ = NULL;                          \
    if (rs_alpha != 0.0) { tmp_ = (double *)malloc((NT)*sizeof(double));     \
      r1 = CALL_TMP; }                                                       \
    env[PTR_RANGE_OMEGA] = rs_omega;                                         \
    r2 = CALL_OUT; env[PTR_RANGE_OMEGA] = 0.0;                               \
    for (i_ = 0; i_ < (size_t)(NT); i_++)                                    \
      OUT[i_] = rs_beta*OUT[i_] + (tmp_ ? rs_alpha*tmp_[i_] : 0.0);          \
    free(tmp_);                                                              \
    return r1 | r2;                                                          \
  }

#define RS4(PUB, PLAIN, NC) \
int PUB(int a, int b, int c, int d, double *out) { \
  size_t nt_ = nfun(a)*nfun(b)*nfun(c)*nfun(d)*(NC); \
  RS_RUN(PLAIN(a,b,c,d,out), PLAIN(a,b,c,d,tmp_), nt_, out) }
#define RS3(PUB, PLAIN, NC) \
int PUB(int a, int b, int c, double *out) { \
  size_t nt_ = nfun(a)*nfun(b)*nfun(c)*(NC); \
  RS_RUN(PLAIN(a,b,c,out), PLAIN(a,b,c,tmp_), nt_, out) }
#define RS2(PUB, PLAIN, NC) \
int PUB(int a, int b, double *out) { \
  size_t nt_ = nfun(a)*nfun(b)*(NC); \
  RS_RUN(PLAIN(a,b,out), PLAIN(a,b,tmp_), nt_, out) }

RS4(nwccint_eri4,   plain_eri4,   1)
RS3(nwccint_eri3,   plain_eri3,   1)
RS2(nwccint_eri2,   plain_eri2,   1)
RS4(nwccint_eri4d,  plain_eri4d,  12)
RS3(nwccint_eri3d,  plain_eri3d,  12)
RS2(nwccint_eri2d,  plain_eri2d,  12)
RS4(nwccint_eri4dd, plain_eri4dd, 78)
RS3(nwccint_eri3dd, plain_eri3dd, 78)
RS2(nwccint_eri2dd, plain_eri2dd, 78)

/* ------------------------------------------------------------------
 * multipole integrals <i| (r-C)^L |j>, L = 0..3, the Cartesian
 * monomials x^a y^b z^c in NWChem's component order (xx xy xz yy yz zz,
 * ...).  pole_mid = 1: block (i, pole, j) with j fastest (int_mpole);
 * 0: block (i, j, pole) with the pole fastest (int_mpolel).
 * libcint: int1e_ovlp, int1e_r, int1e_rr, int1e_rrr with the origin in
 * env[PTR_COMMON_ORIG].
 * ---------------------------------------------------------------- */
extern CINTIntegralFunction int1e_rr_cart;
extern CINTIntegralFunction int1e_rrr_cart;

int nwccint_c_mpole(int a, int b, int lval, const double *cen, int pole_mid, double *out)
{
  ncall[13]++;
  size_t na = nfun(a), nb = nfun(b), n = na*nb, ia, jb;
  int sh[2] = { a, b }, np, p, u, v, w, k = 0, idx[10];
  double *raw;
  if (lval < 0 || lval > 3) return 0;
  env[PTR_COMMON_ORIG]   = cen[0];
  env[PTR_COMMON_ORIG+1] = cen[1];
  env[PTR_COMMON_ORIG+2] = cen[2];
  np = (lval+1)*(lval+2)/2;
  if (lval == 0) idx[0] = 0;
  else if (lval == 1) for (u = 0; u < 3; u++) idx[k++] = u;
  else if (lval == 2) for (u = 0; u < 3; u++) for (v = u; v < 3; v++) idx[k++] = 3*u + v;
  else for (u = 0; u < 3; u++) for (v = u; v < 3; v++) for (w = v; w < 3; w++) idx[k++] = 9*u + 3*v + w;
  raw = (double *)malloc((size_t)(lval == 0 ? 1 : lval == 1 ? 3 : lval == 2 ? 9 : 27) * n * sizeof(double));
  if (lval == 0)      drive(int1e_ovlp_cart, sh, n, 1, raw, NULL);
  else if (lval == 1) drive(int1e_r_cart,    sh, n, 3, raw, NULL);
  else if (lval == 2) drive(int1e_rr_cart,   sh, n, 9, raw, NULL);
  else                drive(int1e_rrr_cart,  sh, n, 27, raw, NULL);
  for (p = 0; p < np; p++)
    for (ia = 0; ia < na; ia++) for (jb = 0; jb < nb; jb++) {
      size_t o = pole_mid ? (ia*np + p)*nb + jb : (ia*nb + jb)*np + p;
      out[o] = raw[(size_t)idx[p]*n + ia + na*jb];
    }
  free(raw);
  return 1;
}
#endif /* USE_LIBCINT */
