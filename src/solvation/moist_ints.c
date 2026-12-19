/*
 * moist_ints.c - Gaussian-charge potential integrals for the MOIST host coupling in NWChem.
 *
 * A MOIST DROP/iSwiG cavity carries Gaussian surface charges  g_i(r) = (xi_i^2/pi)^(3/2) exp(-xi_i^2 |r-C_i|^2)
 * whose potential is erf(xi_i |r-C_i|)/|r-C_i|.  The host (this file) provides, on Cartesian Gaussian shells,
 *
 *     V_ab(i) = < a | erf(xi_i |r-C_i|)/|r-C_i| | b >
 *
 * and its derivatives with respect to the charge position C (1st, 2nd) and to the basis centre A (1st, and the
 * mixed A,C derivative), contracted with a density matrix or with the weights returned by MOIST.
 *
 * Method: McMurchie-Davidson.  With p = alpha+beta, q = xi^2 and  alpha_red = p q/(p+q):
 *
 *     V_ab = 2 pi/p sqrt(q/(p+q)) K_AB  sum_tuv E^ab_tuv R_tuv(alpha_red, P-C)
 *
 * R_tuv is the Hermite Coulomb integral with the Boys argument alpha_red |P-C|^2.  d/dC = -d/dP raises t,u,v.
 *
 * Everything lives in a Cartesian AO space (ordering xx,xy,xz,yy,yz,zz; contraction coefficients include the
 * normalisation of the host).  The caller transforms to spherical functions.
 *
 * Segments are distributed over MPI ranks by the caller through (ifirst, istride).
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "moist_ints.h"

#define MAXL 7                    /* highest angular momentum of a shell */
#define LTOT (2 * MAXL + 3)       /* highest Hermite order */
#define DH (LTOT + 1)

static const double PI = 3.14159265358979323846;

/* ---------------------------------------------------------------------------------------------------
 * Boys function F_n(T), n = 0..nmax
 * --------------------------------------------------------------------------------------------------- */
static void boys(int nmax, double T, double *F)
{
    if (T < 1e-14) {
        for (int n = 0; n <= nmax; ++n) F[n] = 1.0 / (2 * n + 1);
        return;
    }
    if (T < 35.0) {
        double term = 1.0 / (2 * nmax + 1), sum = term;
        for (int k = 1; k < 400; ++k) {
            term *= 2.0 * T / (2 * nmax + 2 * k + 1);
            sum += term;
            if (term < 1e-17 * sum) break;
        }
        double ex = exp(-T);
        F[nmax] = ex * sum;
        for (int n = nmax; n > 0; --n) F[n - 1] = (2.0 * T * F[n] + ex) / (2 * n - 1);
    } else {
        double ex = exp(-T);
        F[0] = 0.5 * sqrt(PI / T) * erf(sqrt(T));
        for (int n = 0; n < nmax; ++n) F[n + 1] = ((2 * n + 1) * F[n] - ex) / (2.0 * T);
    }
}

/* ---------------------------------------------------------------------------------------------------
 * Hermite Coulomb integrals R_tuv = R^0_tuv(alpha, X, Y, Z), t+u+v <= L, stored R[(t*D+u)*D+v], D = L+1
 * --------------------------------------------------------------------------------------------------- */
static void hermite_r(int L, double alpha, double X, double Y, double Z, double *R, double *rn)
{
    const int D = L + 1;
    double F[LTOT + 2];
    boys(L, alpha * (X * X + Y * Y + Z * Z), F);
#define RN(n, t, u, v) rn[(((size_t)(n) * D + (t)) * D + (u)) * D + (v)]
    double f = 1.0;
    for (int n = 0; n <= L; ++n) {
        RN(n, 0, 0, 0) = f * F[n];
        f *= -2.0 * alpha;
    }
    for (int tot = 1; tot <= L; ++tot)
        for (int n = 0; n <= L - tot; ++n)
            for (int t = 0; t <= tot; ++t)
                for (int u = 0; u <= tot - t; ++u) {
                    int v = tot - t - u;
                    double val;
                    if (v > 0) {
                        val = Z * RN(n + 1, t, u, v - 1);
                        if (v > 1) val += (v - 1) * RN(n + 1, t, u, v - 2);
                    } else if (u > 0) {
                        val = Y * RN(n + 1, t, u - 1, 0);
                        if (u > 1) val += (u - 1) * RN(n + 1, t, u - 2, 0);
                    } else {
                        val = X * RN(n + 1, t - 1, 0, 0);
                        if (t > 1) val += (t - 1) * RN(n + 1, t - 2, 0, 0);
                    }
                    RN(n, t, u, v) = val;
                }
    for (int t = 0; t <= L; ++t)
        for (int u = 0; u <= L - t; ++u)
            for (int v = 0; v <= L - t - u; ++v) R[(t * D + u) * D + v] = RN(0, t, u, v);
#undef RN
}

/* ---------------------------------------------------------------------------------------------------
 * Hermite expansion coefficients E^{ij}_t of one Cartesian direction (K_AB factored out)
 *     E[i][j][t], i <= imax, j <= jmax
 * --------------------------------------------------------------------------------------------------- */
#define EI (MAXL + 2)
#define EJ (MAXL + 1)
#define ET (2 * MAXL + 3)
typedef double etab[EI][EJ][ET];

static void hermite_e(int imax, int jmax, double p, double XPA, double XPB, etab E)
{
    const double h = 0.5 / p;
    for (int i = 0; i <= imax; ++i)
        for (int j = 0; j <= jmax; ++j)
            for (int t = 0; t < ET; ++t) E[i][j][t] = 0.0;
    E[0][0][0] = 1.0;
    for (int i = 0; i < imax; ++i)
        for (int t = 0; t <= i + 1; ++t) {
            double v = XPA * E[i][0][t];
            if (t > 0) v += h * E[i][0][t - 1];
            if (t + 1 <= i) v += (t + 1) * E[i][0][t + 1];
            E[i + 1][0][t] = v;
        }
    for (int j = 0; j < jmax; ++j)
        for (int i = 0; i <= imax; ++i)
            for (int t = 0; t <= i + j + 1; ++t) {
                double v = XPB * E[i][j][t];
                if (t > 0) v += h * E[i][j][t - 1];
                if (t + 1 <= i + j) v += (t + 1) * E[i][j][t + 1];
                E[i][j + 1][t] = v;
            }
}

/* ---------------------------------------------------------------------------------------------------
 * Cartesian components of a shell
 * --------------------------------------------------------------------------------------------------- */
static int ncart(int l) { return (l + 1) * (l + 2) / 2; }

static void cart_comp(int l, int idx, int *c)
{
    int k = 0;
    for (int ax = l; ax >= 0; --ax)
        for (int ay = l - ax; ay >= 0; --ay) {
            if (k == idx) {
                c[0] = ax; c[1] = ay; c[2] = l - ax - ay;
                return;
            }
            ++k;
        }
    c[0] = c[1] = c[2] = 0;
}

static inline double hsum(const double *Ex, int nt, const double *Ey, int nu, const double *Ez, int nv,
                          const double *R, int D, int st, int su, int sv)
{
    double s = 0.0;
    for (int t = 0; t <= nt; ++t) {
        const double ext = Ex[t];
        if (ext == 0.0) continue;
        double sy = 0.0;
        for (int u = 0; u <= nu; ++u) {
            const double *Rtu = R + ((size_t)(t + st) * D + (u + su)) * D + sv;
            double sz = 0.0;
            for (int v = 0; v <= nv; ++v) sz += Ez[v] * Rtu[v];
            sy += Ey[u] * sz;
        }
        s += ext * sy;
    }
    return s;
}

/* ---------------------------------------------------------------------------------------------------
 * the driver
 * --------------------------------------------------------------------------------------------------- */
static double *rbuf = NULL, *rnbuf = NULL;
static int rbuf_L = -1;

static void ensure_r(int L)
{
    if (L > rbuf_L) {
        int D = L + 1;
        free(rbuf); free(rnbuf);
        rbuf = malloc((size_t)D * D * D * sizeof(double));
        rnbuf = malloc((size_t)D * D * D * D * sizeof(double));
        rbuf_L = L;
    }
}

int mn_compute(const mn_basis *b, int mode, const double *dens, const double *w, int nseg, const double *C,
               const double *xi, int ifirst, int istride, double *out)
{
    const int nc = b->ncart;
    const int need_force = (mode == MN_FORCE || mode == MN_FORCE2);
    const int fock_mode = (mode == MN_FOCK || mode == MN_FOCKGC || mode == MN_OVLP);
    int ea = need_force ? 1 : 0;
    int ec = 0;
    if (mode == MN_GRADC || mode == MN_FOCKGC || mode == MN_FORCE2) ec = 1;
    if (mode == MN_HESSC) ec = 2;
    if (b->lmax > MAXL) {
        fprintf(stderr, "moist_ints: angular momentum %d exceeds %d\n", b->lmax, MAXL);
        return 1;
    }
    ensure_r(2 * b->lmax + ea + ec);
    if (mode == MN_OVLP) { ifirst = 0; }

    static etab E[3], dE[3];

    for (int I = 0; I < b->nsh; ++I) {
        const int la = b->l[I], nA = ncart(la);
        const double *A = b->xyz + 3 * I;
        for (int J = need_force ? 0 : 0; J < b->nsh; ++J) {
            if (!need_force && J > I) break;               /* triangular for the symmetric modes */
            const int lb = b->l[J], nB = ncart(lb);
            const double *B = b->xyz + 3 * J;
            const double AB2 = (A[0] - B[0]) * (A[0] - B[0]) + (A[1] - B[1]) * (A[1] - B[1])
                               + (A[2] - B[2]) * (A[2] - B[2]);
            const double sym = (need_force || I == J) ? 1.0 : 2.0;
            const int L = la + lb + ea + ec;
            const int D = L + 1;
            double blk[MN_MAXBLK];       /* Fock block, nA*nB */
            if (fock_mode) memset(blk, 0, sizeof(double) * nA * nB);

            for (int ip = 0; ip < b->nprim[I]; ++ip) {
                const double a = b->exps[b->poff[I] + ip], ca = b->coefs[b->poff[I] + ip];
                for (int jp = 0; jp < b->nprim[J]; ++jp) {
                    const double bb = b->exps[b->poff[J] + jp], cb = b->coefs[b->poff[J] + jp];
                    const double p = a + bb, mu = a * bb / p;
                    const double K = exp(-mu * AB2);
                    if (fabs(ca * cb) * K < 1e-16) continue;
                    double P[3];
                    for (int d = 0; d < 3; ++d) {
                        P[d] = (a * A[d] + bb * B[d]) / p;
                        hermite_e(la + ea, lb, p, P[d] - A[d], P[d] - B[d], E[d]);
                        if (need_force)
                            for (int i = 0; i <= la; ++i)
                                for (int j = 0; j <= lb; ++j)
                                    for (int t = 0; t <= i + j + 1; ++t)
                                        dE[d][i][j][t] = 2.0 * a * E[d][i + 1][j][t]
                                                         - (i > 0 ? i * E[d][i - 1][j][t] : 0.0);
                    }
                    const double cK = ca * cb * K;

                    if (mode == MN_OVLP) {
                        const double sp = cK * pow(PI / p, 1.5);
                        for (int ia = 0; ia < nA; ++ia) {
                            int ca3[3];
                            cart_comp(la, ia, ca3);
                            for (int ib = 0; ib < nB; ++ib) {
                                int cb3[3];
                                cart_comp(lb, ib, cb3);
                                blk[ia * nB + ib] += sp * E[0][ca3[0]][cb3[0]][0] * E[1][ca3[1]][cb3[1]][0]
                                                     * E[2][ca3[2]][cb3[2]][0];
                            }
                        }
                        continue;
                    }

                    for (int is = ifirst; is < nseg; is += istride) {
                        const double q = xi[is] * xi[is];
                        const double alpha = p * q / (p + q);
                        const double pref = cK * 2.0 * PI / p * sqrt(q / (p + q));
                        hermite_r(L, alpha, P[0] - C[3 * is], P[1] - C[3 * is + 1], P[2] - C[3 * is + 2],
                                  rbuf, rnbuf);
                        /* loop over Cartesian components */
                        for (int ia = 0; ia < nA; ++ia) {
                            int ca3[3];
                            cart_comp(la, ia, ca3);
                            for (int ib = 0; ib < nB; ++ib) {
                                int cb3[3];
                                cart_comp(lb, ib, cb3);
                                const double *Ex = E[0][ca3[0]][cb3[0]], *Ey = E[1][ca3[1]][cb3[1]],
                                             *Ez = E[2][ca3[2]][cb3[2]];
                                const int nt = ca3[0] + cb3[0], nu = ca3[1] + cb3[1], nv = ca3[2] + cb3[2];
                                const double dm = dens ? dens[(size_t)(b->coff[I] + ia) * nc + b->coff[J] + ib] : 0.0;
                                switch (mode) {
                                case MN_POT: {
                                    double v = hsum(Ex, nt, Ey, nu, Ez, nv, rbuf, D, 0, 0, 0);
                                    out[is] += sym * dm * pref * v;
                                    break;
                                }
                                case MN_FOCK: {
                                    double v = hsum(Ex, nt, Ey, nu, Ez, nv, rbuf, D, 0, 0, 0);
                                    blk[ia * nB + ib] += w[is] * pref * v;
                                    break;
                                }
                                case MN_GRADC: {
                                    for (int k = 0; k < 3; ++k) {
                                        int s[3] = {0, 0, 0};
                                        s[k] = 1;
                                        double v = hsum(Ex, nt, Ey, nu, Ez, nv, rbuf, D, s[0], s[1], s[2]);
                                        out[3 * is + k] -= sym * dm * pref * v;
                                    }
                                    break;
                                }
                                case MN_FOCKGC: {
                                    double acc = 0.0;
                                    for (int k = 0; k < 3; ++k) {
                                        int s[3] = {0, 0, 0};
                                        s[k] = 1;
                                        acc += w[3 * is + k] * hsum(Ex, nt, Ey, nu, Ez, nv, rbuf, D, s[0], s[1], s[2]);
                                    }
                                    blk[ia * nB + ib] -= pref * acc;
                                    break;
                                }
                                case MN_HESSC: {
                                    for (int k = 0; k < 3; ++k)
                                        for (int l = 0; l < 3; ++l) {
                                            int s[3] = {0, 0, 0};
                                            s[k] += 1;
                                            s[l] += 1;
                                            double v = hsum(Ex, nt, Ey, nu, Ez, nv, rbuf, D, s[0], s[1], s[2]);
                                            out[9 * is + 3 * k + l] += sym * dm * pref * v;
                                        }
                                    break;
                                }
                                case MN_FORCE:
                                case MN_FORCE2: {
                                    for (int d = 0; d < 3; ++d) {
                                        const double *Fx = (d == 0) ? dE[0][ca3[0]][cb3[0]] : Ex;
                                        const double *Fy = (d == 1) ? dE[1][ca3[1]][cb3[1]] : Ey;
                                        const double *Fz = (d == 2) ? dE[2][ca3[2]][cb3[2]] : Ez;
                                        const int mt = nt + (d == 0), mu2 = nu + (d == 1), mv = nv + (d == 2);
                                        double g;
                                        if (mode == MN_FORCE) {
                                            g = w[is] * hsum(Fx, mt, Fy, mu2, Fz, mv, rbuf, D, 0, 0, 0);
                                        } else {
                                            g = 0.0;
                                            for (int k = 0; k < 3; ++k) {
                                                int s[3] = {0, 0, 0};
                                                s[k] = 1;
                                                g -= w[3 * is + k]
                                                     * hsum(Fx, mt, Fy, mu2, Fz, mv, rbuf, D, s[0], s[1], s[2]);
                                            }
                                        }
                                        /* d/dA of the pair; 2 for the symmetric partner */
                                        out[3 * b->atom[I] + d] += 2.0 * dm * pref * g;
                                    }
                                    break;
                                }
                                default:
                                    return 2;
                                }
                            }
                        }
                    }
                }
            }
            if (fock_mode) {
                for (int ia = 0; ia < nA; ++ia)
                    for (int ib = 0; ib < nB; ++ib) {
                        double v = blk[ia * nB + ib];
                        out[(size_t)(b->coff[I] + ia) * nc + b->coff[J] + ib] += v;
                        if (I != J) out[(size_t)(b->coff[J] + ib) * nc + b->coff[I] + ia] += v;
                    }
            }
        }
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------
 * nuclear part of the Gaussian-charge potential
 * phi_nuc(i)  = sum_A Z_A erf(xi R_iA)/R_iA
 * mask: 1 phi, 2 dphi/dC, 4 dphi/dxi, 8 d2phi/dC2 (9 per point, [3*k+l]), 16 d2phi/dC dxi
 * out arrays are filled (not accumulated) for the requested items.
 * --------------------------------------------------------------------------------------------------- */
int mn_nuclear(int nat, const double *Z, const double *R, int nseg, const double *C, const double *xi, int mask,
               double *phi, double *dphi, double *dxi, double *d2, double *d2x)
{
    const double sqpi = sqrt(PI);
    for (int i = 0; i < nseg; ++i) {
        double p = 0, g[3] = {0, 0, 0}, dx = 0, h[9] = {0}, gx[3] = {0, 0, 0};
        const double x0 = xi[i];
        for (int A = 0; A < nat; ++A) {
            double dl[3] = {C[3 * i] - R[3 * A], C[3 * i + 1] - R[3 * A + 1], C[3 * i + 2] - R[3 * A + 2]};
            double r2 = dl[0] * dl[0] + dl[1] * dl[1] + dl[2] * dl[2], r = sqrt(r2);
            double x = x0 * r;
            double rad, radp;
            if (r < 1e-12) {
                p += Z[A] * 2.0 * x0 / sqpi;
                rad = 4.0 * x0 * x0 * x0 / (3.0 * sqpi);
                radp = 4.0 * pow(x0, 5) / (3.0 * sqpi) * (-1.2);
            } else {
                p += Z[A] * erf(x) / r;
                double num = erf(x) - 2.0 * x * exp(-x * x) / sqpi;
                if (fabs(x) < 1e-3) {
                    rad = 4.0 * x0 * x0 * x0 / (3.0 * sqpi) * (1.0 - 0.6 * x * x + 3.0 * pow(x, 4) / 14.0);
                    radp = 4.0 * pow(x0, 5) / (3.0 * sqpi) * (-1.2 + 6.0 * x * x / 7.0);
                } else {
                    rad = num / (r2 * r);
                    radp = (4.0 * x0 * x0 * x0 * exp(-x * x) / sqpi * r2 * r - 3.0 * num) / (r2 * r2 * r);
                }
            }
            for (int k = 0; k < 3; ++k) g[k] -= Z[A] * dl[k] * rad;
            dx += Z[A] * 2.0 / sqpi * exp(-x * x);
            for (int k = 0; k < 3; ++k) {
                for (int l = 0; l < 3; ++l)
                    h[3 * k + l] -= Z[A] * (rad * (k == l) + radp * dl[k] * dl[l]);
                gx[k] -= Z[A] * 4.0 * x0 * x0 * exp(-x0 * x0 * r2) / sqpi * dl[k];
            }
        }
        if (mask & 1) phi[i] = p;
        if (mask & 2) for (int k = 0; k < 3; ++k) dphi[3 * i + k] = g[k];
        if (mask & 4) dxi[i] = dx;
        if (mask & 8) for (int k = 0; k < 9; ++k) d2[9 * i + k] = h[k];
        if (mask & 16) for (int k = 0; k < 3; ++k) d2x[3 * i + k] = gx[k];
    }
    return 0;
}
