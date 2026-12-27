/* mada2: likelihood of the bivariate binomial-normal model with incomplete studies.
 *
 * Parameters: mu, nu, log(tau_mu), log(tau_nu), atanh(rho).
 *
 * Quadrature. The integrand of each study is log-concave in the standardized
 * random effects. It is integrated by the trapezoidal rule on a lattice that
 * is centred at its mode and scaled by its curvature there. The rule converges
 * geometrically for analytic integrands, at a rate set by the spacing relative
 * to (i) the width of the peak and (ii) the distance to the poles of the
 * logistic function in the complex plane, pi / tau in units of the random
 * effect. The spacing is chosen from both, and the lattice is extended in each
 * direction until the integrand has fallen below exp(-CUT) times its maximum.
 *
 * Gradients follow from Fisher's identity, as posterior expectations of the
 * complete-data score on the same lattice.
 */
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Rdynload.h>
#include <float.h>

#define LN_SQRT_2PI 0.918938533204672741780329736406
#define STEP_PEAK 0.555  /* spacing in standard deviations of the peak   */
#define STEP_POLE 0.411  /* spacing times tau, from the poles at +- i pi  */
#define CUT 32.0         /* exp(-32) = 1e-14                              */
#define MAXPTS 200000

/* log(1 + exp(x)) and expit(x) from a single exponential */
static R_INLINE double lse_p(double x, double *p) {
  double e = exp(-fabs(x)), d = 1.0 / (1.0 + e);
  if (x >= 0) { *p = d; return x + log1p(e); }
  *p = e * d; return log1p(e);
}
static R_INLINE double lse(double x) {
  return x > 0 ? x + log1p(exp(-x)) : log1p(exp(x));
}
static R_INLINE double expit(double x) {
  double e = exp(-fabs(x));
  return x >= 0 ? 1.0 / (1.0 + e) : e / (1.0 + e);
}
static R_INLINE double lchoose2(double n, double y) {
  return lgammafn(n + 1.0) - lgammafn(y + 1.0) - lgammafn(n - y + 1.0);
}

/* ---- one margin ---------------------------------------------------------
 * log int Bin(y; n, expit(m + tau z)) phi(z) dz.
 * g[0] = d/dm, g[1] = d/dlog(tau); post[0] = E(z | y), post[1] = var(z | y). */
static double marg1(double y, double n, double m, double tau, double step,
                    double *g, double *post)
{
  double z = 0.0, u = m, p, h, d1, d2, st, hn, zn = 0.0;
  int it, k, dir;
  h = y * u - n * lse(u);
  for (it = 0; it < 100; it++) {           /* Newton with step halving */
    p = expit(u);
    d1 = tau * (y - n * p) - z;
    d2 = tau * tau * n * p * (1.0 - p) + 1.0;
    st = d1 / d2;
    if (fabs(st) < 1e-9) break;
    for (k = 0; k < 50; k++) {
      zn = z + st; u = m + tau * zn;
      hn = y * u - n * lse(u) - 0.5 * zn * zn;
      if (hn >= h) break;
      st *= 0.5;
    }
    if (k == 50) break;
    z = zn; h = hn;
  }
  u = m + tau * z; p = expit(u);
  h = y * u - n * lse(u) - 0.5 * z * z;
  d2 = tau * tau * n * p * (1.0 - p) + 1.0;
  double sd = 1.0 / sqrt(d2);
  double dz = step * fmin(STEP_PEAK * sd, STEP_POLE / tau);
  double sum = 0.0, s0 = 0.0, s1 = 0.0, sz = 0.0, szz = 0.0;
  for (dir = 1; dir >= -1; dir -= 2) {
    for (k = (dir == 1 ? 0 : 1); k < MAXPTS; k++) {
      double zk = z + dir * k * dz, uk = m + tau * zk, pk;
      double e = y * uk - n * lse_p(uk, &pk) - 0.5 * zk * zk - h;
      if (e < -CUT) break;
      double w = exp(e), r = y - n * pk;
      sum += w; s0 += w * r; s1 += w * r * tau * zk; sz += w * zk; szz += w * zk * zk;
    }
  }
  if (g) { g[0] = s0 / sum; g[1] = s1 / sum; }
  if (post) { post[0] = sz / sum; post[1] = szz / sum - post[0] * post[0]; }
  return lchoose2(n, y) + h + log(sum * dz) - LN_SQRT_2PI;
}

/* ---- a complete study ----------------------------------------------------
 * g = derivatives with respect to the five parameters;
 * post = E(logit U), E(logit V), var(logit U), var(logit V), cov. */
typedef struct {
  double y1, n1, y0, n0, mu, nu, t1, t0, rho, s, a, b;   /* v = nu + a z1 + b z2 */
  double zm1, zm2, L11, L21, L22, dx, h;
  /* quantities of the current column of the lattice, on which z1 is constant */
  double z1, u, r1, base;
  double sum, sg[5], su, sv, suu, svv, suv;
  int moments;
} pair_t;

/* The lattice is z1 = mode + L11 x1, z2 = mode + L21 x1 + L22 x2, so that the
 * logit sensitivity u is constant on a column x1 = j dx. */
static R_INLINE void pair_column(pair_t *P, int j) {
  double p1;
  P->z1 = P->zm1 + P->L11 * j * P->dx;
  P->u = P->mu + P->t1 * P->z1;
  P->base = P->y1 * P->u - P->n1 * lse_p(P->u, &p1) - 0.5 * P->z1 * P->z1 - P->h;
  P->r1 = P->y1 - P->n1 * p1;
}

/* log integrand at row k of the current column, relative to its maximum */
static R_INLINE double pair_logf(const pair_t *P, int j, int k) {
  double z2 = P->zm2 + (P->L21 * j + P->L22 * k) * P->dx;
  double v = P->nu + P->a * P->z1 + P->b * z2;
  return P->base + P->y0 * v - P->n0 * lse(v) - 0.5 * z2 * z2;
}

/* Adds the lattice point (j, k) unless the integrand is negligible there.
 * Returns the log integrand relative to its maximum. */
static R_INLINE double pair_add(pair_t *P, int j, int k) {
  double p0, z1 = P->z1, z2 = P->zm2 + (P->L21 * j + P->L22 * k) * P->dx;
  double v = P->nu + P->a * z1 + P->b * z2;
  double e = P->base + P->y0 * v - P->n0 * lse_p(v, &p0) - 0.5 * z2 * z2;
  if (e < -CUT) return e;
  double w = exp(e), r0 = P->y0 - P->n0 * p0, wr0 = w * r0;
  P->sum += w;
  P->sg[0] += w; P->sg[1] += wr0;            /* column factors applied by the caller */
  P->sg[3] += wr0 * (v - P->nu);
  P->sg[4] += wr0 * P->t0 * (P->s * P->s * z1 - P->rho * P->s * z2);
  if (P->moments) { P->sv += w * v; P->svv += w * v * v; }
  return e;
}

/* Sum one column of the lattice. *k0 enters as a guess of the position of the
 * column maximum and leaves as that position. Returns the maximum of the log
 * integrand on the column. */
static double pair_col(pair_t *P, int j, int *k0) {
  pair_column(P, j);
  double e0 = pair_logf(P, j, *k0), e;
  int k = *k0, it, i;
  for (it = 0; it < MAXPTS; it++) {        /* climb to the maximum of the column */
    e = pair_logf(P, j, k + 1);
    if (e > e0) { k++; e0 = e; continue; }
    e = pair_logf(P, j, k - 1);
    if (e > e0) { k--; e0 = e; continue; }
    break;
  }
  *k0 = k;
  if (e0 < -CUT) return e0;
  double w0 = P->sg[0], sv0 = P->sv;
  pair_add(P, j, k);
  for (i = k + 1; i < k + MAXPTS; i++) if (pair_add(P, j, i) < -CUT) break;
  for (i = k - 1; i > k - MAXPTS; i--) if (pair_add(P, j, i) < -CUT) break;
  /* terms that are constant on the column: w = total weight of the column */
  double w = P->sg[0] - w0;
  P->sg[0] = w0 + w * P->r1;
  P->sg[2] += w * P->r1 * P->t1 * P->z1;
  if (P->moments) {
    P->su += w * P->u; P->suu += w * P->u * P->u; P->suv += P->u * (P->sv - sv0);
  }
  return e0;
}

static double pair2(double y1, double n1, double y0, double n0,
                    double mu, double nu, double t1, double t0, double rho,
                    double step, double *g, double *post)
{
  pair_t P;
  double s = sqrt(fmax(1.0 - rho * rho, 1e-300));
  double a = t0 * rho, b = t0 * s;
  double z1 = 0.0, z2 = 0.0, u = mu, v = nu, p1, p0, h, hn = 0.0, zn1 = 0.0, zn2 = 0.0;
  double g1, g2, H11, H12, H22, det, st1, st2, w1, w0;
  int it, k;
  h = y1 * u - n1 * lse(u) + y0 * v - n0 * lse(v);
  for (it = 0; it < 200; it++) {           /* Newton with step halving */
    p1 = expit(u); p0 = expit(v);
    double r1 = y1 - n1 * p1, r0 = y0 - n0 * p0;
    w1 = n1 * p1 * (1.0 - p1); w0 = n0 * p0 * (1.0 - p0);
    g1 = t1 * r1 + a * r0 - z1; g2 = b * r0 - z2;
    H11 = 1.0 + t1 * t1 * w1 + a * a * w0; H12 = a * b * w0; H22 = 1.0 + b * b * w0;
    det = H11 * H22 - H12 * H12;
    st1 = (H22 * g1 - H12 * g2) / det; st2 = (H11 * g2 - H12 * g1) / det;
    if (fabs(st1) + fabs(st2) < 1e-9) break;
    for (k = 0; k < 50; k++) {
      zn1 = z1 + st1; zn2 = z2 + st2;
      u = mu + t1 * zn1; v = nu + a * zn1 + b * zn2;
      hn = y1 * u - n1 * lse(u) + y0 * v - n0 * lse(v) - 0.5 * (zn1 * zn1 + zn2 * zn2);
      if (hn >= h) break;
      st1 *= 0.5; st2 *= 0.5;
    }
    if (k == 50) break;
    z1 = zn1; z2 = zn2; h = hn;
    u = mu + t1 * z1; v = nu + a * z1 + b * z2;
  }
  u = mu + t1 * z1; v = nu + a * z1 + b * z2;
  p1 = expit(u); p0 = expit(v);
  h = y1 * u - n1 * lse(u) + y0 * v - n0 * lse(v) - 0.5 * (z1 * z1 + z2 * z2);
  w1 = n1 * p1 * (1.0 - p1); w0 = n0 * p0 * (1.0 - p0);
  H11 = 1.0 + t1 * t1 * w1 + a * a * w0; H12 = a * b * w0; H22 = 1.0 + b * b * w0;
  /* z = mode + L x with L L' = H^{-1}: H = U U' with U upper triangular and
   * L = U^{-T}, lower triangular, so that z1 depends on x1 only */
  double u22 = sqrt(H22), u12 = H12 / u22, u11 = sqrt(H11 - u12 * u12);
  P.y1 = y1; P.n1 = n1; P.y0 = y0; P.n0 = n0; P.mu = mu; P.nu = nu; P.t1 = t1; P.t0 = t0;
  P.rho = rho; P.s = s; P.a = a; P.b = b; P.zm1 = z1; P.zm2 = z2; P.h = h;
  P.L11 = 1.0 / u11; P.L21 = -u12 / (u11 * u22); P.L22 = 1.0 / u22;
  /* rates of change of the two logits along the lattice directions */
  double du = t1 * P.L11;
  double dv1 = a * P.L11 + b * P.L21, dv2 = b * P.L22, dv = sqrt(dv1 * dv1 + dv2 * dv2);
  P.dx = step * fmin(STEP_PEAK, STEP_POLE / fmax(du, dv));
  P.moments = post != NULL;
  P.sum = 0; P.su = P.sv = P.suu = P.svv = P.suv = 0;
  for (k = 0; k < 5; k++) P.sg[k] = 0;
  int k0 = 0, kr;
  pair_col(&P, 0, &k0);
  kr = k0;
  for (k = 1; k < MAXPTS; k++) if (pair_col(&P, k, &kr) < -CUT) break;
  kr = k0;
  for (k = -1; k > -MAXPTS; k--) if (pair_col(&P, k, &kr) < -CUT) break;
  if (g) for (k = 0; k < 5; k++) g[k] = P.sg[k] / P.sum;
  if (post) {
    post[0] = P.su / P.sum; post[1] = P.sv / P.sum;
    post[2] = P.suu / P.sum - post[0] * post[0];
    post[3] = P.svv / P.sum - post[1] * post[1];
    post[4] = P.suv / P.sum - post[0] * post[1];
  }
  return lchoose2(n1, y1) + lchoose2(n0, y0) + h
    + log(P.sum * P.dx * P.dx * P.L11 * P.L22) - 2.0 * LN_SQRT_2PI;
}

/* ---- .Call entry -----------------------------------------------------------
 * par: 5 parameters. y1, n1, y0, n0: counts, n = 0 where a measure is not reported.
 * sh1, sh0: shifts of the logit sensitivity and specificity by study. A shift
 * is a design bias in the reported counts of an incomplete study, so the
 * posterior moments refer to the unshifted logits.
 * step: multiplier of the lattice spacing (1 = default accuracy).
 * what: 0 = value and gradient; 1 = also the posterior moments by study.
 */
SEXP C_mada2_loglik(SEXP par_, SEXP y1_, SEXP n1_, SEXP y0_, SEXP n0_,
                    SEXP sh1_, SEXP sh0_, SEXP step_, SEXP what_)
{
  const double *par = REAL(par_), *y1 = REAL(y1_), *n1 = REAL(n1_),
    *y0 = REAL(y0_), *n0 = REAL(n0_), *sh1 = REAL(sh1_), *sh0 = REAL(sh0_);
  int N = LENGTH(y1_), what = asInteger(what_), i, k;
  double step = asReal(step_);
  double mu = par[0], nu = par[1], t1 = exp(par[2]), t0 = exp(par[3]), rho = tanh(par[4]);
  double ll = 0.0, G[5] = {0, 0, 0, 0, 0}, g[5], post[5];
  SEXP ans, grad, lli, pm = R_NilValue;
  int np = 0;
  PROTECT(grad = allocVector(REALSXP, 5)); np++;
  PROTECT(lli = allocVector(REALSXP, N)); np++;
  if (what) {
    PROTECT(pm = allocMatrix(REALSXP, N, 5)); np++;
    for (i = 0; i < 5 * N; i++) REAL(pm)[i] = NA_REAL;
  }
  for (i = 0; i < N; i++) {
    double l;
    if (n1[i] > 0 && n0[i] > 0) {
      l = pair2(y1[i], n1[i], y0[i], n0[i], mu + sh1[i], nu + sh0[i], t1, t0, rho,
                step, g, what ? post : NULL);
      for (k = 0; k < 5; k++) G[k] += g[k];
      if (what) for (k = 0; k < 5; k++) REAL(pm)[i + k * N] = post[k];
    } else if (n1[i] > 0) {
      l = marg1(y1[i], n1[i], mu + sh1[i], t1, step, g, what ? post : NULL);
      G[0] += g[0]; G[2] += g[1];
      if (what) {  /* E and var of logit U, then of logit V by the regression on z1 */
        double ez = post[0], vz = post[1];
        REAL(pm)[i] = mu + t1 * ez;
        REAL(pm)[i + N] = nu + rho * t0 * ez;
        REAL(pm)[i + 2 * N] = t1 * t1 * vz;
        REAL(pm)[i + 3 * N] = t0 * t0 * (1.0 - rho * rho + rho * rho * vz);
        REAL(pm)[i + 4 * N] = rho * t1 * t0 * vz;
      }
    } else if (n0[i] > 0) {
      l = marg1(y0[i], n0[i], nu + sh0[i], t0, step, g, what ? post : NULL);
      G[1] += g[0]; G[3] += g[1];
      if (what) {
        double ez = post[0], vz = post[1];
        REAL(pm)[i] = mu + rho * t1 * ez;
        REAL(pm)[i + N] = nu + t0 * ez;
        REAL(pm)[i + 2 * N] = t1 * t1 * (1.0 - rho * rho + rho * rho * vz);
        REAL(pm)[i + 3 * N] = t0 * t0 * vz;
        REAL(pm)[i + 4 * N] = rho * t1 * t0 * vz;
      }
    } else {
      l = 0.0;
    }
    REAL(lli)[i] = l; ll += l;
  }
  for (k = 0; k < 5; k++) REAL(grad)[k] = G[k];
  PROTECT(ans = allocVector(VECSXP, 4)); np++;
  SET_VECTOR_ELT(ans, 0, ScalarReal(ll));
  SET_VECTOR_ELT(ans, 1, grad);
  SET_VECTOR_ELT(ans, 2, lli);
  SET_VECTOR_ELT(ans, 3, pm);
  UNPROTECT(np);
  return ans;
}

static const R_CallMethodDef CallEntries[] = {
  {"C_mada2_loglik", (DL_FUNC) &C_mada2_loglik, 9},
  {NULL, NULL, 0}
};

void R_init_mada2(DllInfo *dll)
{
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
