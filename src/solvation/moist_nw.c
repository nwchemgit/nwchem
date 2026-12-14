/*
 * moist_nw.c - MOIST (https://github.com/lukaswittmann/moist) as a host-coupled solvation model in NWChem.
 *
 * MOIST owns the cavity (DROP SvdW/CFC, iSwiG) and the conductor-like model (CPCM, COSMO).  This file is the
 * NWChem host: it answers MOIST's "gaussian_potential" requests (potential and derivatives of the electrons and
 * nuclei on the Gaussian surface charges, integrals in moist_ints.c) and contracts the returned coefficients
 * ("potential_adjoint") into the Fock matrix and the nuclear gradient.
 *
 * Fortran (moist_host.F) calls the entry points below with 8-byte integers.  All MPI ranks run the same MOIST
 * calls (replicated data, one OpenMP thread); the integrals are distributed over the surface segments and
 * reduced through the Fortran helpers moist_host_dgop_ / nodeid_ / nnodes_.
 *
 * Compiled with -DUSE_MOIST and -I<moist>/include; without it every entry point aborts.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Fortran helpers (moist_host.F) */
extern void moist_host_errquit_(int64_t *code);
extern void moist_host_dgop_(int64_t *n, double *x);
extern int64_t moist_host_nodeid_(void);
extern int64_t moist_host_nnodes_(void);

#ifndef USE_MOIST

static void no_moist(void)
{
    fprintf(stderr, "moist_nw: NWChem was built without MOIST (rebuild with USE_MOIST=1 and MOIST_HOME)\n");
    int64_t code = 1;
    moist_host_errquit_(&code);
}
void moist_nw_init_(int64_t *a, int64_t *b, double *c, double *d, double *e, int64_t *f, int64_t *g, int64_t *h,
                    double *i, int64_t *j, int64_t *k, double *l, double *m)
{
    (void)m; (void)a; (void)b; (void)c; (void)d; (void)e; (void)f; (void)g; (void)h; (void)i; (void)j; (void)k; (void)l;
    no_moist();
}
void moist_nw_set_basis_(int64_t *a, int64_t *b, int64_t *c, int64_t *d, int64_t *e, int64_t *f, int64_t *g,
                         double *h, double *i, int64_t *j, int64_t *k, int64_t *l, int64_t *m, int64_t *n,
                         double *o)
{
    (void)a; (void)b; (void)c; (void)d; (void)e; (void)f; (void)g; (void)h; (void)i; (void)j; (void)k; (void)l;
    (void)m; (void)n; (void)o;
    no_moist();
}
void moist_nw_update_(double *x) { (void)x; no_moist(); }
void moist_nw_energy_(double *d, double *e) { (void)d; (void)e; no_moist(); }
void moist_nw_fock_(double *f) { (void)f; no_moist(); }
void moist_nw_gradient_(double *d, double *g) { (void)d; (void)g; no_moist(); }
void moist_nw_overlap_(double *s) { (void)s; no_moist(); }
void moist_nw_finalize_(void) {}

#else

#include <stdbool.h>
#include "moist_ints.h"

/* GNUmakefile tracks this optional header because depend.x ignores #if guards. */
#define MOIST_API_HEADER "moist.h"
#include MOIST_API_HEADER

/* ---------------------------------------------------------------------------------------------------
 * state
 * --------------------------------------------------------------------------------------------------- */
void moist_nw_finalize_(void);
static void finalize_core(void);
static void ensure_init(void);
static int init_pending = 0;
static double *pend_pos = NULL;
static moist_error err = NULL;
static moist_context ctx = NULL;
static moist_model model = NULL;
static moist_structure mol = NULL;
static moist_coupling cpl = NULL;
static moist_response resp = NULL;

static int natoms = 0, ngrid = 0;
static double *zeff = NULL, *pos = NULL;          /* nuclear charges, positions (bohr) */
static double *xyz = NULL, *xi = NULL;            /* grid of the current model */
static double *w_phi = NULL, *w_dphi = NULL;      /* response */
static int has_dphi = 0;

/* basis (Cartesian shells + transformation to the AO basis of NWChem) */
static mn_basis bas;
static int nbf = 0, nsh = 0;
static int *sh_l = NULL, *sh_nprim = NULL, *sh_poff = NULL, *sh_atom = NULL, *sh_coff = NULL;
static int *sh_aoff = NULL, *sh_nao = NULL, *sh_toff = NULL;
static double *sh_exps = NULL, *sh_coefs = NULL, *sh_xyz = NULL, *tdat = NULL;
static double *dens_cart = NULL;                  /* Cartesian density of the current evaluation */
static int have_density = 0;

static int me = 0, np = 1;

static void die(const char *where)
{
    char msg[2048];
    int n = (int)sizeof msg;
    msg[0] = 0;
    moist_get_error(err, msg, &n);
    fprintf(stderr, "moist_nw: %s: %s\n", where, msg);
    fflush(stderr);
    int64_t code = 2;
    moist_host_errquit_(&code);
    exit(2);
}

static void check(const char *where)
{
    if (moist_check_error(err) != moist_success) die(where);
}

static void fail(const char *what)
{
    fprintf(stderr, "moist_nw: %s\n", what);
    fflush(stderr);
    int64_t code = 3;
    moist_host_errquit_(&code);
    exit(3);
}

static void allreduce(double *x, size_t n)
{
    if (np > 1) {
        int64_t nn = (int64_t)n;
        moist_host_dgop_(&nn, x);
    }
}

/* ---------------------------------------------------------------------------------------------------
 * AO <-> Cartesian transformations (block diagonal over shells)
 *   AO index i, Cartesian index c: T_s(i,c) column-major (nao_s x ncart_s) at tdat[toff[s]]
 * --------------------------------------------------------------------------------------------------- */
static int ncart_of(int l) { return (l + 1) * (l + 2) / 2; }

/* Dc(c1,c2) = sum_ij T_I(i,c1) D(i,j) T_J(j,c2), D column-major nbf x nbf, Dc row-major ncart x ncart */
static void ao_to_cart(const double *D, double *Dc)
{
    const int nc = bas.ncart;
    memset(Dc, 0, (size_t)nc * nc * sizeof(double));
    double *tmp = malloc(sizeof(double) * 64 * 64);
    for (int I = 0; I < nsh; ++I) {
        const int nI = sh_nao[I], cI = ncart_of(sh_l[I]);
        const double *TI = tdat + sh_toff[I];
        for (int J = 0; J < nsh; ++J) {
            const int nJ = sh_nao[J], cJ = ncart_of(sh_l[J]);
            const double *TJ = tdat + sh_toff[J];
            /* tmp(i,c2) = sum_j D(i,j) TJ(j,c2) */
            for (int i = 0; i < nI; ++i)
                for (int c2 = 0; c2 < cJ; ++c2) {
                    double s = 0.0;
                    for (int j = 0; j < nJ; ++j) s += D[(size_t)(sh_aoff[I] + i) + (size_t)(sh_aoff[J] + j) * nbf] * TJ[j + c2 * nJ];
                    tmp[i * 64 + c2] = s;
                }
            for (int c1 = 0; c1 < cI; ++c1)
                for (int c2 = 0; c2 < cJ; ++c2) {
                    double s = 0.0;
                    for (int i = 0; i < nI; ++i) s += TI[i + c1 * nI] * tmp[i * 64 + c2];
                    Dc[(size_t)(sh_coff[I] + c1) * nc + sh_coff[J] + c2] = s;
                }
        }
    }
    free(tmp);
}

/* F(i,j) += sum_{c1 c2} T_I(i,c1) Fc(c1,c2) T_J(j,c2) */
static void cart_to_ao(const double *Fc, double *F)
{
    const int nc = bas.ncart;
    double *tmp = malloc(sizeof(double) * 64 * 64);
    for (int I = 0; I < nsh; ++I) {
        const int nI = sh_nao[I], cI = ncart_of(sh_l[I]);
        const double *TI = tdat + sh_toff[I];
        for (int J = 0; J < nsh; ++J) {
            const int nJ = sh_nao[J], cJ = ncart_of(sh_l[J]);
            const double *TJ = tdat + sh_toff[J];
            /* tmp(c1,j) = sum_c2 Fc(c1,c2) TJ(j,c2) */
            for (int c1 = 0; c1 < cI; ++c1)
                for (int j = 0; j < nJ; ++j) {
                    double s = 0.0;
                    for (int c2 = 0; c2 < cJ; ++c2) s += Fc[(size_t)(sh_coff[I] + c1) * nc + sh_coff[J] + c2] * TJ[j + c2 * nJ];
                    tmp[c1 * 64 + j] = s;
                }
            for (int i = 0; i < nI; ++i)
                for (int j = 0; j < nJ; ++j) {
                    double s = 0.0;
                    for (int c1 = 0; c1 < cI; ++c1) s += TI[i + c1 * nI] * tmp[c1 * 64 + j];
                    F[(size_t)(sh_aoff[I] + i) + (size_t)(sh_aoff[J] + j) * nbf] += s;
                }
        }
    }
    free(tmp);
}

static void sync_shell_centres(void)
{
    const double *p = pos ? pos : pend_pos;
    for (int s = 0; s < nsh; ++s)
        for (int d = 0; d < 3; ++d) sh_xyz[3 * s + d] = p[3 * sh_atom[s] + d];
}

/*
 * Cartesian shells: for every (general) contraction of NWChem one entry per general contraction column
 *   nsh_in, nat_in, ncart, lmax, nbf_in
 *   l[nsh], nprim[nsh], poff[nsh] (0-based into exps/coefs), atom[nsh] (0-based), coff[nsh] (Cartesian offset),
 *   aoff[nsh] (0-based AO offset), nao[nsh] (AO functions of the shell), toff[nsh] (offset in tdat)
 */
void moist_nw_set_basis_(int64_t *nsh_in, int64_t *nbf_in, int64_t *ncart, int64_t *lmax, int64_t *l,
                         int64_t *nprim, int64_t *poff, double *exps, double *coefs, int64_t *atom,
                         int64_t *coff, int64_t *aoff, int64_t *nao, int64_t *toff, double *tmat)
{
    nsh = (int)*nsh_in;
    nbf = (int)*nbf_in;
    free(sh_l); free(sh_nprim); free(sh_poff); free(sh_atom); free(sh_coff); free(sh_aoff); free(sh_nao);
    free(sh_toff); free(sh_exps); free(sh_coefs); free(sh_xyz); free(tdat); free(dens_cart);
    sh_l = malloc(nsh * sizeof(int)); sh_nprim = malloc(nsh * sizeof(int)); sh_poff = malloc(nsh * sizeof(int));
    sh_atom = malloc(nsh * sizeof(int)); sh_coff = malloc(nsh * sizeof(int)); sh_aoff = malloc(nsh * sizeof(int));
    sh_nao = malloc(nsh * sizeof(int)); sh_toff = malloc(nsh * sizeof(int));
    int ntot = 0, nt = 0;
    for (int s = 0; s < nsh; ++s) {
        sh_l[s] = (int)l[s]; sh_nprim[s] = (int)nprim[s]; sh_poff[s] = (int)poff[s]; sh_atom[s] = (int)atom[s];
        sh_coff[s] = (int)coff[s]; sh_aoff[s] = (int)aoff[s]; sh_nao[s] = (int)nao[s]; sh_toff[s] = (int)toff[s];
        if (sh_nprim[s] + sh_poff[s] > ntot) ntot = sh_nprim[s] + sh_poff[s];
        if (sh_toff[s] + sh_nao[s] * ncart_of(sh_l[s]) > nt) nt = sh_toff[s] + sh_nao[s] * ncart_of(sh_l[s]);
        if (sh_nao[s] > 64 || ncart_of(sh_l[s]) > 64) fail("shell too large for the MOIST host");
    }
    sh_exps = malloc(ntot * sizeof(double)); memcpy(sh_exps, exps, ntot * sizeof(double));
    sh_coefs = malloc(ntot * sizeof(double)); memcpy(sh_coefs, coefs, ntot * sizeof(double));
    tdat = malloc(nt * sizeof(double)); memcpy(tdat, tmat, nt * sizeof(double));
    sh_xyz = malloc(3 * nsh * sizeof(double));
    bas.nsh = nsh; bas.nat = natoms; bas.ncart = (int)*ncart; bas.lmax = (int)*lmax;
    bas.l = sh_l; bas.nprim = sh_nprim; bas.poff = sh_poff; bas.exps = sh_exps; bas.coefs = sh_coefs;
    bas.xyz = sh_xyz; bas.atom = sh_atom; bas.coff = sh_coff;
    dens_cart = malloc((size_t)bas.ncart * bas.ncart * sizeof(double));
    if (pos || pend_pos) sync_shell_centres();
}

void moist_nw_overlap_(double *S)
{
    const int nc = bas.ncart;
    double *Sc = calloc((size_t)nc * nc, sizeof(double));
    mn_compute(&bas, MN_OVLP, NULL, NULL, 0, NULL, NULL, 0, 1, Sc);
    memset(S, 0, (size_t)nbf * nbf * sizeof(double));
    cart_to_ao(Sc, S);
    free(Sc);
}


/* ---------------------------------------------------------------------------------------------------
 * isodensity cavities: the density of the cavity is evaluated by MOIST from the Cartesian density matrix;
 * the host contracts the returned density adjoints (w_rho, w_grad_rho, w_hess_rho on the cavity grid)
 * with d rho/dP (Fock) and d rho/dR (gradient), using Cartesian AO derivatives up to third order.
 * --------------------------------------------------------------------------------------------------- */
static int iso_on = 0;
static double *w_rho = NULL, *w_grho = NULL, *w_hrho = NULL;
static int has_rho = 0;

#define ND 20
static int tup[ND][3], dix[4][4][4], tup_ready = 0;

static void init_tuples(void)
{
    if (tup_ready) return;
    int d = 0;
    for (int n = 0; n <= 3; ++n)
        for (int i = n; i >= 0; --i)
            for (int j = n - i; j >= 0; --j) {
                tup[d][0] = i; tup[d][1] = j; tup[d][2] = n - i - j;
                dix[i][j][n - i - j] = d++;
            }
    tup_ready = 1;
}

/* derivative index for a list of Cartesian directions */
static int tix(int n, const int *ax)
{
    int c[3] = {0, 0, 0};
    for (int i = 0; i < n; ++i) c[ax[i]]++;
    return dix[c[0]][c[1]][c[2]];
}

static void cart_c3(int l, int idx, int *c)
{
    int k = 0;
    for (int ax = l; ax >= 0; --ax)
        for (int ay = l - ax; ay >= 0; --ay) {
            if (k == idx) { c[0] = ax; c[1] = ay; c[2] = l - ax - ay; return; }
            ++k;
        }
}

/* Cartesian AOs and their derivatives up to order maxd at r: out[d*ncart + u] */
static void ao_point(const double *r, int maxd, double *out)
{
    const int nc = bas.ncart;
    const int nd = (maxd == 0) ? 1 : (maxd == 1) ? 4 : (maxd == 2) ? 10 : 20;
    memset(out, 0, (size_t)nd * nc * sizeof(double));
    for (int s = 0; s < nsh; ++s) {
        const int l = sh_l[s], ncs = ncart_of(l);
        double dx[3];
        for (int a = 0; a < 3; ++a) dx[a] = r[a] - sh_xyz[3 * s + a];
        const double r2 = dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2];
        for (int k = 0; k < sh_nprim[s]; ++k) {
            const double alpha = sh_exps[sh_poff[s] + k], cf = sh_coefs[sh_poff[s] + k];
            if (alpha * r2 > 700.0) continue;
            double g[3][4][14];
            for (int a = 0; a < 3; ++a) {
                const double e = exp(-alpha * dx[a] * dx[a]);
                double xp = 1.0;
                for (int p = 0; p <= l + maxd; ++p) { g[a][0][p] = xp * e; xp *= dx[a]; }
                for (int n = 1; n <= maxd; ++n)
                    for (int p = 0; p <= l + maxd - n; ++p)
                        g[a][n][p] = (p > 0 ? p * g[a][n - 1][p - 1] : 0.0) - 2.0 * alpha * g[a][n - 1][p + 1];
            }
            for (int ic = 0; ic < ncs; ++ic) {
                int c3[3];
                cart_c3(l, ic, c3);
                for (int d = 0; d < nd; ++d)
                    out[(size_t)d * nc + sh_coff[s] + ic] +=
                        cf * g[0][tup[d][0]][c3[0]] * g[1][tup[d][1]][c3[1]] * g[2][tup[d][2]][c3[2]];
            }
        }
    }
}

/* Fock contribution (Cartesian basis) of the density adjoints: dE/dP_uv through the cavity */
static void iso_fock_add(double *Fc)
{
    init_tuples();
    const int nc = bas.ncart;
    double *A = malloc((size_t)10 * nc * sizeof(double));
    double *N = calloc((size_t)nc * nc, sizeof(double));
    double *u = malloc(nc * sizeof(double)), *v = malloc((size_t)3 * nc * sizeof(double));
    for (int i = me; i < ngrid; i += np) {
        ao_point(xyz + 3 * i, 2, A);
        const double *chi = A;
        const double w0 = w_rho[i], *w1 = w_grho + 3 * i, *w2 = w_hrho + 9 * i;
        const int ia[3] = {dix[1][0][0], dix[0][1][0], dix[0][0][1]};
        for (int c = 0; c < nc; ++c) {
            double s = 0.0;
            for (int a = 0; a < 3; ++a) s += w1[a] * A[(size_t)ia[a] * nc + c];
            for (int a = 0; a < 3; ++a)
                for (int b = 0; b < 3; ++b) {
                    const int ax[2] = {a, b};
                    s += w2[3 * b + a] * A[(size_t)tix(2, ax) * nc + c];
                }
            u[c] = s;
            for (int b = 0; b < 3; ++b) {
                double t = 0.0;
                for (int a = 0; a < 3; ++a) t += w2[3 * b + a] * A[(size_t)ia[a] * nc + c];
                v[b * nc + c] = t;
            }
        }
        for (int c = 0; c < nc; ++c) {
            const double uc = u[c] + 0.5 * w0 * chi[c];
            double *row = N + (size_t)c * nc;
            for (int e = 0; e < nc; ++e) {
                double t = uc * chi[e];
                for (int b = 0; b < 3; ++b) t += v[b * nc + c] * A[(size_t)ia[b] * nc + e];
                row[e] += t;
            }
        }
    }
    allreduce(N, (size_t)nc * nc);
    for (int c = 0; c < nc; ++c)
        for (int e = 0; e < nc; ++e) Fc[(size_t)c * nc + e] += N[(size_t)c * nc + e] + N[(size_t)e * nc + c];
    free(A); free(N); free(u); free(v);
}

/* nuclear gradient (natoms,3 row-major) through the density dependence of the cavity, fixed P */
static void iso_grad_add(double *grad)
{
    init_tuples();
    const int nc = bas.ncart;
    int *cart_atom = malloc(nc * sizeof(int));
    for (int s = 0; s < nsh; ++s)
        for (int ic = 0; ic < ncart_of(sh_l[s]); ++ic) cart_atom[sh_coff[s] + ic] = sh_atom[s];
    double *A = malloc((size_t)ND * nc * sizeof(double)), *R = malloc((size_t)10 * nc * sizeof(double));
    double *per = calloc((size_t)3 * nc, sizeof(double));
    for (int i = me; i < ngrid; i += np) {
        ao_point(xyz + 3 * i, 3, A);
        for (int t = 0; t < 10; ++t)
            for (int uu = 0; uu < nc; ++uu) {
                double s = 0.0;
                const double *Pu = dens_cart + (size_t)uu * nc, *At = A + (size_t)t * nc;
                for (int vv = 0; vv < nc; ++vv) s += Pu[vv] * At[vv];
                R[(size_t)t * nc + uu] = s;
            }
        const double w0 = w_rho[i], *w1 = w_grho + 3 * i, *w2 = w_hrho + 9 * i;
        for (int k = 0; k < 3; ++k) {
            const int kk[1] = {k};
            const int lk = tix(1, kk);
            for (int uu = 0; uu < nc; ++uu) {
                double s = w0 * A[(size_t)lk * nc + uu] * R[uu];
                for (int a = 0; a < 3; ++a) {
                    const int ka[2] = {k, a}, aa[1] = {a};
                    s += w1[a] * (A[(size_t)tix(2, ka) * nc + uu] * R[uu]
                                  + A[(size_t)lk * nc + uu] * R[(size_t)tix(1, aa) * nc + uu]);
                }
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b) {
                        const double w = w2[3 * b + a];
                        const int kab[3] = {k, a, b}, ka[2] = {k, a}, kb[2] = {k, b}, aa[1] = {a}, bb[1] = {b},
                                  ab[2] = {a, b};
                        s += w * (A[(size_t)tix(3, kab) * nc + uu] * R[uu]
                                  + A[(size_t)tix(2, ka) * nc + uu] * R[(size_t)tix(1, bb) * nc + uu]
                                  + A[(size_t)tix(2, kb) * nc + uu] * R[(size_t)tix(1, aa) * nc + uu]
                                  + A[(size_t)lk * nc + uu] * R[(size_t)tix(2, ab) * nc + uu]);
                    }
                per[(size_t)k * nc + uu] += s;
            }
        }
    }
    allreduce(per, (size_t)3 * nc);
    for (int k = 0; k < 3; ++k)
        for (int uu = 0; uu < nc; ++uu) grad[3 * cart_atom[uu] + k] += -2.0 * per[(size_t)k * nc + uu];
    free(cart_atom); free(A); free(R); free(per);
}

/* ---------------------------------------------------------------------------------------------------
 * MOIST protocol
 * --------------------------------------------------------------------------------------------------- */
static void refresh_grid(void)
{
    int n = 0;
    moist_get_model_field_int(err, model, "ngrid", &n);
    check("ngrid");
    free(xyz); free(xi); free(w_phi); free(w_dphi); free(w_rho); free(w_grho); free(w_hrho);
    ngrid = n;
    size_t m = ngrid > 0 ? (size_t)ngrid : 1;
    w_rho = malloc(m * sizeof(double)); w_grho = malloc(3 * m * sizeof(double)); w_hrho = malloc(9 * m * sizeof(double));
    xyz = malloc(3 * m * sizeof(double));
    xi = malloc(m * sizeof(double));
    w_phi = malloc(m * sizeof(double));
    w_dphi = malloc(3 * m * sizeof(double));
    moist_get_model_field_real(err, model, "xyz", xyz);
    check("xyz");
    moist_get_model_field_real(err, model, "xi0", xi);
    check("xi0");
}

/* electronic part  sum_ab D_ab (dV)_ab(i) of a mode, summed over the ranks */
static void electronic(int mode, const double *x, size_t per, double *out)
{
    memset(out, 0, per * (size_t)ngrid * sizeof(double));
    mn_compute(&bas, mode, dens_cart, NULL, ngrid, xyz, x, (int)me, (int)np, out);
    allreduce(out, per * (size_t)ngrid);
}

/* 4-point central difference of an electronic quantity in xi (relative step 1e-3) */
static void electronic_dxi(int mode, size_t per, double *out)
{
    size_t n = per * (size_t)ngrid;
    double *x = malloc(ngrid * sizeof(double)), *acc = calloc(n, sizeof(double)), *t = malloc(n * sizeof(double));
    static const double fac[4] = {-1.0, 8.0, -8.0, 1.0}, step[4] = {2.0, 1.0, -1.0, -2.0};
    const double rel = 1e-3;
    /* per-segment steps differ: evaluate with xi*(1+step*rel) */
    for (int k = 0; k < 4; ++k) {
        for (int i = 0; i < ngrid; ++i) x[i] = xi[i] * (1.0 + step[k] * rel);
        electronic(mode, x, per, t);
        for (size_t j = 0; j < n; ++j) acc[j] += fac[k] * t[j];
    }
    for (int i = 0; i < ngrid; ++i)
        for (size_t j = 0; j < per; ++j) out[per * i + j] = acc[per * i + j] / (12.0 * rel * xi[i]);
    free(x); free(acc); free(t);
}

static void host_answer(int64_t mask, double *phi, double *dphi_dr, double *dphi_dxi, double *d2phi_dr2,
                        double *d2phi_dr_dxi)
{
    const size_t n = (size_t)ngrid;
    double *tmp = malloc(9 * n * sizeof(double) + 8);
    double *nuc = malloc(9 * n * sizeof(double) + 8);
    if (!have_density) fail("MOIST host: no density set");
    if (mask & 1) {
        mn_nuclear(natoms, zeff, pos, ngrid, xyz, xi, 1, nuc, NULL, NULL, NULL, NULL);
        electronic(MN_POT, xi, 1, tmp);
        for (size_t i = 0; i < n; ++i) phi[i] = nuc[i] - tmp[i];
    }
    if (mask & 2) {
        mn_nuclear(natoms, zeff, pos, ngrid, xyz, xi, 2, NULL, nuc, NULL, NULL, NULL);
        electronic(MN_GRADC, xi, 3, tmp);
        for (size_t i = 0; i < 3 * n; ++i) dphi_dr[i] = nuc[i] - tmp[i];
    }
    if (mask & 4) {
        mn_nuclear(natoms, zeff, pos, ngrid, xyz, xi, 4, NULL, NULL, nuc, NULL, NULL);
        electronic_dxi(MN_POT, 1, tmp);
        for (size_t i = 0; i < n; ++i) dphi_dxi[i] = nuc[i] - tmp[i];
    }
    if (mask & 8) {
        mn_nuclear(natoms, zeff, pos, ngrid, xyz, xi, 8, NULL, NULL, NULL, nuc, NULL);
        electronic(MN_HESSC, xi, 9, tmp);
        for (size_t i = 0; i < 9 * n; ++i) d2phi_dr2[i] = nuc[i] - tmp[i];
    }
    if (mask & 16) {
        mn_nuclear(natoms, zeff, pos, ngrid, xyz, xi, 16, NULL, NULL, NULL, NULL, nuc);
        electronic_dxi(MN_GRADC, 3, tmp);
        for (size_t i = 0; i < 3 * n; ++i) d2phi_dr_dxi[i] = nuc[i] - tmp[i];
    }
    free(tmp); free(nuc);
}

static void answer_requests(const char *phase)
{
    static const char *outs[] = {"phi", "dphi_dr", "dphi_dxi", "d2phi_dr2", "d2phi_dr_dxi"};
    static const int64_t bits[] = {1, 2, 4, 8, 16};
    size_t m = ngrid > 0 ? (size_t)ngrid : 1;
    double *buf[5];
    buf[0] = malloc(m * sizeof(double)); buf[1] = malloc(3 * m * sizeof(double)); buf[2] = malloc(m * sizeof(double));
    buf[3] = malloc(9 * m * sizeof(double)); buf[4] = malloc(3 * m * sizeof(double));
    while (moist_next_coupling_request(err, cpl)) {
        char name[MOIST_NAME_MAX + 1];
        moist_get_coupling_request_name(err, cpl, name);
        check(phase);
        if (strcmp(name, "gaussian_potential") == 0) {
            int64_t mask = 0;
            for (int k = 0; k < 5; ++k) {
                bool missing = false;
                moist_get_coupling_request_missing(err, cpl, outs[k], &missing);
                check(phase);
                if (missing) mask |= bits[k];
            }
            if (mask == 0) continue;
            host_answer(mask, buf[0], buf[1], buf[2], buf[3], buf[4]);
            for (int k = 0; k < 5; ++k)
                if (mask & bits[k]) {
                    moist_answer_coupling_request(err, cpl, outs[k], buf[k]);
                    check(phase);
                }
        } else if (strcmp(name, "density_matrix") == 0) {
            if (!have_density) fail("MOIST host: density_matrix requested without density");
            const int nc = bas.ncart;
            double *sym = malloc((size_t)nc * nc * sizeof(double));
            for (int i = 0; i < nc; ++i)
                for (int j = 0; j < nc; ++j) sym[(size_t)i * nc + j] = 0.5 * (dens_cart[(size_t)i * nc + j] + dens_cart[(size_t)j * nc + i]);
            moist_answer_coupling_request(err, cpl, "dcart", sym);
            free(sym);
            check(phase);
        } else if (strcmp(name, "nuclear_charges") == 0) {
            moist_answer_coupling_request(err, cpl, "z", zeff);
            check(phase);
        } else {
            char text[160];
            snprintf(text, sizeof text, "unsupported MOIST request '%s' in the %s phase (density dependent "
                     "cavities and GOSTSHYP are not available in NWChem)", name, phase);
            fail(text);
        }
    }
    check(phase);
    for (int k = 0; k < 5; ++k) free(buf[k]);
}

/*
 * icav: 1 SvdW-DROP, 2 CFC-DROP, 3 iSwiG;  imodel: 1 CPCM, 2 COSMO;  eps <= 0: conductor (infinity)
 * radii_bohr(natoms) used when use_radii != 0;  nleb, nprune <= 0: MOIST defaults
 */
static void do_init(int64_t *natoms_in, int64_t *znum, double *pos_bohr, double *charge, double *zeff_in,
                    int64_t *icav, int64_t *imodel, int64_t *use_radii, double *radii_bohr, int64_t *nleb,
                    int64_t *nprune, double *eps, double *rho_iso)
{
    finalize_core();
    me = (int)moist_host_nodeid_();
    np = (int)moist_host_nnodes_();
    natoms = (int)*natoms_in;
    bas.nat = natoms;
    err = moist_new_error();
    ctx = moist_new_context(err, 1, 0, false, false);
    check("new_context");

    int *numbers = malloc(natoms * sizeof(int));
    for (int i = 0; i < natoms; ++i) {
        numbers[i] = (int)znum[i];
        if (fabs(zeff_in[i] - (double)znum[i]) > 1e-9) fail("MOIST cavities do not support effective core potentials");
    }
    double q = *charge;
    pos = malloc(3 * natoms * sizeof(double));
    memcpy(pos, pos_bohr, 3 * natoms * sizeof(double));
    zeff = malloc(natoms * sizeof(double));
    memcpy(zeff, zeff_in, natoms * sizeof(double));
    mol = moist_new_structure(err, natoms, numbers, pos, NULL, NULL, &q);
    check("new_structure");
    free(numbers);

    /* use_radii: 1 cpcm, 2 smd, 3 d3, 4 cosmo, 5 bondi, 6 gauss (default, as in ORCA), 7 custom (radii_bohr) */
    moist_radii radii = NULL;
    switch (*use_radii) {
    case 1: radii = moist_new_cpcm_radii(err); break;
    case 2: radii = moist_new_smd_radii(err); break;
    case 3: radii = moist_new_d3_radii(err); break;
    case 4: radii = moist_new_cosmo_radii(err); break;
    case 5: radii = moist_new_bondi_radii(err); break;
    case 7:
        radii = moist_new_custom_radii(err);
        check("custom_radii");
        moist_set_custom_radii_atoms(err, radii, natoms, radii_bohr);
        break;
    default: radii = moist_new_gauss_radii(err); break;
    }
    check("radii");

    moist_cavity cav = NULL;
    iso_on = (*icav == 4);
    if (*icav == 4) {
        if (!sh_l) fail("isodensity: basis must be exported before moist_nw_init");
        moist_isodensity_options io;
        moist_init_isodensity_options(err, &io, sizeof io);
        check("init_isodensity_options");
        io.basis = moist_isodensity_basis_cartesian;
        if (*rho_iso > 0.0) io.rho_iso = *rho_iso;
        moist_lsf lsf = moist_new_isodensity_lsf(err, nsh, sh_atom, sh_l, sh_nprim, sh_exps, sh_coefs, &io);
        check("new_isodensity_lsf");
        moist_drop_options o;
        moist_init_drop_options(err, &o, sizeof o);
        check("init_drop_options");
        if (*nleb > 0) o.nleb = (int)*nleb;
        if (*nprune >= 0) o.wleb_prune_level = (int)*nprune;
        cav = moist_new_drop_cavity(err, ctx, lsf, radii, &o);
        check("new_drop_cavity");
        moist_delete_lsf(&lsf);
    } else if (*icav == 3) {
        moist_iswig_options o;
        moist_init_iswig_options(err, &o, sizeof o);
        check("init_iswig_options");
        if (*nleb > 0) o.nleb = (int)*nleb;
        cav = moist_new_iswig_cavity(err, ctx, radii, &o);
        check("new_iswig_cavity");
    } else {
        moist_lsf lsf = NULL;
        if (*icav == 1) lsf = moist_new_svdw_lsf(err, NULL);
        else if (*icav == 2) lsf = moist_new_cfc_lsf(err, NULL);
        else fail("unknown MOIST cavity");
        check("new_lsf");
        moist_drop_options o;
        moist_init_drop_options(err, &o, sizeof o);
        check("init_drop_options");
        if (*nleb > 0) o.nleb = (int)*nleb;
        if (*nprune >= 0) o.wleb_prune_level = (int)*nprune;
        cav = moist_new_drop_cavity(err, ctx, lsf, radii, &o);
        check("new_drop_cavity");
        moist_delete_lsf(&lsf);
    }
    if (radii) moist_delete_radii(&radii);

    model = moist_new_model(err, ctx, cav);
    check("new_model");
    moist_delete_cavity(&cav);

    double epsilon = (*eps > 0.0) ? *eps : INFINITY;
    moist_pcm_options po;
    moist_init_pcm_options(err, &po, sizeof po);
    check("init_pcm_options");
    moist_component comp = (*imodel == 2) ? moist_new_cosmo_component(err, ctx, epsilon, &po)
                                          : moist_new_cpcm_component(err, ctx, epsilon, &po);
    check("new_component");
    moist_add_model_component(err, model, comp);
    check("add_model_component");
    moist_delete_component(&comp);
    resp = moist_new_response(err);
    check("new_response");
    have_density = 0;

    if (sh_xyz) sync_shell_centres();
    moist_update_model(err, model, mol);
    check("update_model");
    cpl = moist_new_coupling(err, model);
    check("new_coupling");
    if (iso_on) return;                       /* the surface follows the density: built in evaluate() */
    moist_prepare_model_build(err, model, cpl);
    check("prepare_build");
    answer_requests("build");
    moist_build_model(err, model, cpl);
    check("build_model");
    refresh_grid();
}

/* new geometry (bohr, Fortran (3,nat)): update structure, shells, model and coupling */
void moist_nw_update_(double *pos_bohr)
{
    if (init_pending) { memcpy(pend_pos, pos_bohr, 3 * natoms * sizeof(double)); return; }
    memcpy(pos, pos_bohr, 3 * natoms * sizeof(double));
    sync_shell_centres();
    moist_update_structure(err, mol, pos, NULL);
    check("update_structure");
    moist_update_model(err, model, mol);
    check("update_model");
    if (cpl) moist_delete_coupling(&cpl);
    cpl = moist_new_coupling(err, model);
    check("new_coupling");
    if (iso_on) { have_density = 0; return; }
    moist_prepare_model_build(err, model, cpl);
    check("prepare_build");
    answer_requests("build");
    moist_build_model(err, model, cpl);
    check("build_model");
    refresh_grid();
    have_density = 0;
}

/* energy of the density D (AO basis, column-major nbf x nbf, total density) and the response (w, w') */
static void evaluate(const double *D, double *energy)
{
    ensure_init();
    ao_to_cart(D, dens_cart);
    have_density = 1;
    if (iso_on) {
        moist_prepare_model_build(err, model, cpl);
        check("prepare_build");
        answer_requests("build");
        moist_build_model(err, model, cpl);
        check("build_model");
        refresh_grid();
    }
    moist_prepare_model_energy(err, model, cpl);
    check("prepare_energy");
    answer_requests("energy");
    double e = 0.0;
    moist_get_model_energy(err, model, cpl, &e);
    check("get_energy");
    *energy = e;

    moist_prepare_model_response(err, model, cpl);
    check("prepare_response");
    answer_requests("response");
    moist_get_model_response(err, model, cpl, resp);
    check("get_response");
    has_dphi = 0;
    has_rho = 0;
    int found = 0;
    while (moist_next_response_item(err, resp)) {
        char item[MOIST_NAME_MAX + 1];
        moist_get_response_item_name(err, resp, item);
        check("response item");
        const int is_density = (strcmp(item, "density") == 0);
        if (strcmp(item, "potential_adjoint") != 0 && !is_density) {
            char text[128];
            snprintf(text, sizeof text, "unsupported MOIST response item '%s'", item);
            fail(text);
        }
        int nfield = 0;
        moist_get_response_field_count(err, resp, &nfield);
        check("response fields");
        for (int i = 0; i < nfield; ++i) {
            char fname[MOIST_FIELD_NAME_MAX + 1];
            int dtype, rank, dims[MOIST_FIELD_MAX_RANK], count;
            moist_get_response_field_info(err, resp, i, fname, &dtype, &rank, dims, &count);
            check("response field info");
            if (strcmp(fname, "w_phi") == 0) {
                moist_get_response_field_real(err, resp, "w_phi", w_phi);
                check("w_phi");
                found = 1;
            } else if (strcmp(fname, "w_rho") == 0) {
                moist_get_response_field_real(err, resp, "w_rho", w_rho);
                check("w_rho");
                has_rho = 1;
            } else if (strcmp(fname, "w_grad_rho") == 0) {
                moist_get_response_field_real(err, resp, "w_grad_rho", w_grho);
                check("w_grad_rho");
            } else if (strcmp(fname, "w_hess_rho") == 0) {
                moist_get_response_field_real(err, resp, "w_hess_rho", w_hrho);
                check("w_hess_rho");
            } else if (strcmp(fname, "w_dphi_dr") == 0) {
                moist_get_response_field_real(err, resp, "w_dphi_dr", w_dphi);
                check("w_dphi_dr");
                has_dphi = 1;
            }
        }
    }
    check("response items");
    if (!found) fail("MOIST response without w_phi");
}

/* Fock contribution dE/dD (AO basis) as a Cartesian matrix, summed over the ranks */
static void fock_cart(double *Fc)
{
    const int nc = bas.ncart;
    memset(Fc, 0, (size_t)nc * nc * sizeof(double));
    mn_compute(&bas, MN_FOCK, NULL, w_phi, ngrid, xyz, xi, (int)me, (int)np, Fc);
    if (has_dphi) mn_compute(&bas, MN_FOCKGC, NULL, w_dphi, ngrid, xyz, xi, (int)me, (int)np, Fc);
    allreduce(Fc, (size_t)nc * nc);
    for (size_t i = 0; i < (size_t)nc * nc; ++i) Fc[i] = -Fc[i];      /* phi_elec enters with a minus sign */
    if (iso_on && has_rho) iso_fock_add(Fc);
}

/*
 * NWChem adds Tr(D F_solv) to the one-electron energy (as for its own COSMO), so the energy handed back is
 * the remainder  E_solv - Tr(D F_solv).
 */
void moist_nw_energy_(double *D, double *energy)
{
    double e;
    evaluate(D, &e);
    const size_t n = (size_t)bas.ncart * bas.ncart;
    double *Fc = malloc(n * sizeof(double));
    fock_cart(Fc);
    double tr = 0.0;
    for (size_t i = 0; i < n; ++i) tr += Fc[i] * dens_cart[i];
    free(Fc);
    if (getenv("MOIST_NW_VERBOSE") && me == 0)
        fprintf(stderr, "moist_nw: E_solv = %.10f  Tr(DF) = %.10f  ngrid = %d\n", e, tr, ngrid);
    *energy = e - tr;
}

/* Fock contribution dE/dD (AO basis) of the last evaluation: F(nbf,nbf) += ... (all ranks get the same) */
void moist_nw_fock_(double *F)
{
    const int nc = bas.ncart;
    double *Fc = malloc((size_t)nc * nc * sizeof(double));
    fock_cart(Fc);
    cart_to_ao(Fc, F);
    free(Fc);
}

/* nuclear gradient (3,nat) of the solvation energy at the density D, complete (same on every rank) */
void moist_nw_gradient_(double *D, double *grad)
{
    double e;
    evaluate(D, &e);
    moist_prepare_model_gradient(err, model, cpl);
    check("prepare_gradient");
    answer_requests("gradient");
    moist_response r2 = moist_new_response(err);
    check("new_response");
    double *g = calloc(3 * (size_t)natoms, sizeof(double));
    moist_get_model_gradient(err, model, cpl, r2, natoms, g);
    check("get_gradient");
    moist_delete_response(&r2);

    double *h = calloc(3 * (size_t)natoms, sizeof(double));
    mn_compute(&bas, MN_FORCE, dens_cart, w_phi, ngrid, xyz, xi, (int)me, (int)np, h);
    if (has_dphi) mn_compute(&bas, MN_FORCE2, dens_cart, w_dphi, ngrid, xyz, xi, (int)me, (int)np, h);
    allreduce(h, 3 * (size_t)natoms);
    for (int i = 0; i < 3 * natoms; ++i) grad[i] = g[i] - h[i];
    if (iso_on && has_rho) iso_grad_add(grad);
    free(g); free(h);
}

static void finalize_core(void)
{
    if (cpl) moist_delete_coupling(&cpl);
    if (resp) moist_delete_response(&resp);
    if (model) moist_delete_model(&model);
    if (mol) moist_delete_structure(&mol);
    if (ctx) moist_delete_context(&ctx);
    if (err) moist_delete_error(&err);
    free(w_rho); free(w_grho); free(w_hrho); w_rho = w_grho = w_hrho = NULL; iso_on = 0; has_rho = 0;
    free(xyz); free(xi); free(w_phi); free(w_dphi); free(zeff); free(pos);
    xyz = xi = w_phi = w_dphi = zeff = pos = NULL;
    cpl = NULL; resp = NULL; model = NULL; mol = NULL; ctx = NULL; err = NULL;
    ngrid = 0;
    have_density = 0;
}

/* Isodensity: the level set is built from the exported basis, which the scf module only finalises after
 * COSMO set-up. The initialisation is therefore deferred to the first evaluation. */
static struct { int64_t natoms, icav, imodel, use_radii, nleb, nprune; double charge, eps, rho;
                int64_t *znum; double *zeff, *radii; } pend;

void moist_nw_init_(int64_t *natoms_in, int64_t *znum, double *pos_bohr, double *charge, double *zeff_in,
                    int64_t *icav, int64_t *imodel, int64_t *use_radii, double *radii_bohr, int64_t *nleb,
                    int64_t *nprune, double *eps, double *rho_iso)
{
    moist_nw_finalize_();
    if (*icav != 4) {
        do_init(natoms_in, znum, pos_bohr, charge, zeff_in, icav, imodel, use_radii, radii_bohr, nleb, nprune, eps, rho_iso);
        return;
    }
    const size_t n = (size_t)*natoms_in;
    natoms = (int)n;
    pend.natoms = *natoms_in; pend.icav = *icav; pend.imodel = *imodel; pend.use_radii = *use_radii;
    pend.nleb = *nleb; pend.nprune = *nprune; pend.charge = *charge; pend.eps = *eps; pend.rho = *rho_iso;
    pend.znum = malloc(n * sizeof(int64_t)); memcpy(pend.znum, znum, n * sizeof(int64_t));
    pend.zeff = malloc(n * sizeof(double)); memcpy(pend.zeff, zeff_in, n * sizeof(double));
    pend.radii = malloc(n * sizeof(double)); memcpy(pend.radii, radii_bohr, n * sizeof(double));
    pend_pos = malloc(3 * n * sizeof(double)); memcpy(pend_pos, pos_bohr, 3 * n * sizeof(double));
    init_pending = 1;
}

static void ensure_init(void)
{
    if (!init_pending) return;
    init_pending = 0;
    do_init(&pend.natoms, pend.znum, pend_pos, &pend.charge, pend.zeff, &pend.icav, &pend.imodel, &pend.use_radii,
            pend.radii, &pend.nleb, &pend.nprune, &pend.eps, &pend.rho);
    free(pend.znum); free(pend.zeff); free(pend.radii); free(pend_pos);
    pend.znum = NULL; pend.zeff = NULL; pend.radii = NULL; pend_pos = NULL;
}

void moist_nw_finalize_(void)
{
    init_pending = 0;
    free(pend.znum); free(pend.zeff); free(pend.radii); free(pend_pos);
    pend.znum = NULL; pend.zeff = NULL; pend.radii = NULL; pend_pos = NULL;
    finalize_core();
}

#endif
