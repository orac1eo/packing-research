/*
 * Exact geometry kernel for unit semicircles.
 *
 * Mirrors semipack.geometry.pair_clearance and semipack.model's augmented
 * Lagrangian, with the same conventions and the same subgradient choices, so
 * that the compiled kernel and the NumPy reference agree to rounding error.
 * It also contains a compact L-BFGS (two-loop recursion, strong-Wolfe line
 * search with a bisecting zoom) so that a whole local minimisation runs
 * without leaving C.  Built on demand by semipack.fast and called via ctypes.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#ifdef SEMIPACK_DEBUG
#include <stdio.h>
#endif

#define HALF_PI 1.5707963267948966
#define PI 3.141592653589793
#define TWO_PI 6.283185307179586
#define KINK_TOL 1e-12
#define MAX_SHAPES 256
#define MAX_M 32

static double sgn(double v) { return v > 0.0 ? 1.0 : (v < 0.0 ? -1.0 : 0.0); }

/*
 * Signed clearance of one pair with one subgradient.
 *
 * phi(psi) is a piecewise sinusoid with six breakpoints; on each arc it is
 * Re[e^{i psi} W] - kappa with W = |W| e^{-i gamma}.  The arc maximum is the
 * unconstrained maximum gamma when that lies inside the arc, otherwise the
 * nearer endpoint.  All trigonometric values are obtained from the cosines and
 * sines of the six breakpoints, so no inverse trigonometric call is needed.
 */
static void pair_one(double xi, double yi, double thi, double xj, double yj, double thj,
                     double *sd_out, double *ux_out, double *uy_out, double *dti_out, double *dtj_out)
{
    double b[6], cb[6], sb[6];
    const double cti = cos(thi), sti = sin(thi);
    const double ctj = cos(thj), stj = sin(thj);
    const double dx = xj - xi, dy = yj - yi;

    b[0] = thi + HALF_PI;
    b[1] = thi - HALF_PI;
    b[2] = thi + PI;
    b[3] = thj + HALF_PI;
    b[4] = thj - HALF_PI;
    b[5] = thj;
    for (int k = 0; k < 6; ++k) {
        double a = fmod(b[k], TWO_PI);
        if (a < 0.0) a += TWO_PI;
        b[k] = a;
    }
    for (int a = 1; a < 6; ++a) {
        double v = b[a];
        int q = a - 1;
        while (q >= 0 && b[q] > v) { b[q + 1] = b[q]; --q; }
        b[q + 1] = v;
    }
    for (int k = 0; k < 6; ++k) { cb[k] = cos(b[k]); sb[k] = sin(b[k]); }

    double best = -1e300, best_c = 1.0, best_s = 0.0;
    for (int k = 0; k < 6; ++k) {
        const int kn = (k + 1) % 6;
        /* half arc length in [0, pi/2]: cosine from the half-angle identity */
        const double cd = cb[kn] * cb[k] + sb[kn] * sb[k];
        const double sd = sb[kn] * cb[k] - cb[kn] * sb[k];
        const double ch = sqrt(fmax(0.0, 0.5 * (1.0 + cd)));
        const double sh = ch > 1e-9 ? sd / (2.0 * ch) : 1.0;
        /* mid = lo + half */
        const double cm = cb[k] * ch - sb[k] * sh;
        const double sm = sb[k] * ch + cb[k] * sh;
        /* a_i = mid - theta_i, a_j = mid - theta_j */
        const double ci = cm * cti + sm * sti, si = sm * cti - cm * sti;
        const double cj = cm * ctj + sm * stj, sj = sm * ctj - cm * stj;
        const int front_i = ci >= 0.0, back_j = cj <= 0.0;
        const double sig_i = front_i ? 0.0 : sgn(si);
        const double sig_j = back_j ? 0.0 : sgn(sj);
        const double kap = (double)front_i + (double)back_j;
        /* W = (dx - i dy) - sig_i e^{-i(theta_i + pi/2)} - sig_j e^{-i(theta_j + pi/2)} */
        const double wr = dx + sig_i * sti + sig_j * stj;
        const double wi = -dy + sig_i * cti + sig_j * ctj;
        const double mag = sqrt(wr * wr + wi * wi);
        double cg = 1.0, sg = 0.0;
        if (mag > 0.0) { cg = wr / mag; sg = -wi / mag; }
        /* dg = gamma - mid */
        const double cdg = cg * cm + sg * sm;
        const double sdg = sg * cm - cg * sm;
        double val, cpsi, spsi;
        if (cdg >= ch) {          /* gamma inside the arc */
            val = mag - kap;
            cpsi = cg;
            spsi = sg;
        } else if (sdg > 0.0) {   /* nearer the upper endpoint */
            val = cb[kn] * wr - sb[kn] * wi - kap;
            cpsi = cb[kn];
            spsi = sb[kn];
        } else {                  /* nearer the lower endpoint */
            val = cb[k] * wr - sb[k] * wi - kap;
            cpsi = cb[k];
            spsi = sb[k];
        }
        if (val > best) { best = val; best_c = cpsi; best_s = spsi; }
    }

    /* a_i = psi* - theta_i, a_j = psi* - theta_j */
    const double cai = best_c * cti + best_s * sti, sai = best_s * cti - best_c * sti;
    const double caj = best_c * ctj + best_s * stj, saj = best_s * ctj - best_c * stj;
    const int kink_i = cai < 0.0 && fabs(sai) < KINK_TOL;
    const int kink_j = caj > 0.0 && fabs(saj) < KINK_TOL;
    const double gi = cai < 0.0 ? sgn(sai) * cai : 0.0;
    const double gj = caj > 0.0 ? sgn(saj) * caj : 0.0;
    const double lever = -dx * best_s + dy * best_c;
    double dti = kink_i ? lever - gj : gi;
    double dtj = kink_j ? lever - gi : gj;
    if (kink_i && kink_j) {
        const double mid_slope = 0.5 * (fmax(-1.0, lever - 1.0) + fmin(1.0, lever + 1.0));
        dti = mid_slope;
        dtj = mid_slope;
    }
    *sd_out = best;
    *ux_out = best_c;
    *uy_out = best_s;
    *dti_out = dti;
    *dtj_out = dtj;
}

/* Signed clearance of every pair i < j, row-major upper triangle. */
int pair_clearance_all(int n, const double *px, const double *py, const double *th,
                       double *sd, double *ux, double *uy, double *dti, double *dtj)
{
    if (n < 0 || n > MAX_SHAPES) return -1;
    int k = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j, ++k) {
            pair_one(px[i], py[i], th[i], px[j], py[j], th[j],
                     &sd[k], &ux[k], &uy[k], &dti[k], &dtj[k]);
        }
    }
    return 0;
}

/*
 * Smallest clearance of each candidate placement against the fixed shapes
 * (all except index skip).  Used to find the largest void for reinsertion.
 */
int candidate_clearance(int n, const double *px, const double *py, const double *th, int skip,
                        int n_cand, const double *cx, const double *cy, const double *cth, double *out)
{
    if (n < 0 || n > MAX_SHAPES || skip < 0 || skip >= n) return -1;
    for (int c = 0; c < n_cand; ++c) {
        double best = 1e300;
        for (int i = 0; i < n; ++i) {
            if (i == skip) continue;
            const double dx = px[i] - cx[c], dy = py[i] - cy[c];
            if (dx * dx + dy * dy > 16.0) continue;   /* farther than 4: clearance > 2 */
            double sd, ux, uy, dti, dtj;
            pair_one(cx[c], cy[c], cth[c], px[i], py[i], th[i], &sd, &ux, &uy, &dti, &dtj);
            if (sd < best) best = sd;
        }
        out[c] = best;
    }
    return 0;
}

/*
 * Augmented Lagrangian and gradient for the state
 * x = [px (n), py (n), theta (n), R], container centre at the origin.
 * Pairs whose centres are farther apart than 2 + margin + multiplier cannot be
 * active and are skipped.
 */
int al_objective(int n, const double *x, double mu, const double *lam_pair, const double *lam_cont,
                 const double *margin_pair, double *value, double *grad)
{
    if (n < 0 || n > MAX_SHAPES) return -1;
    const double *px = x, *py = x + n, *th = x + 2 * n;
    const double R = x[3 * n];
    double cth[MAX_SHAPES], sth[MAX_SHAPES];
    for (int i = 0; i < n; ++i) { cth[i] = cos(th[i]); sth[i] = sin(th[i]); }
    for (int k = 0; k < 3 * n; ++k) grad[k] = 0.0;

    double total = 0.0, lam_sq = 0.0;
    int k = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j, ++k) {
            const double lam = lam_pair[k];
            const double m = margin_pair[k];
            lam_sq += lam * lam;
            const double dx = px[j] - px[i], dy = py[j] - py[i];
            const double reach = 2.0 + m + lam;
            if (dx * dx + dy * dy >= reach * reach) continue;
            double sd, ux, uy, dti, dtj;
            pair_one(px[i], py[i], th[i], px[j], py[j], th[j], &sd, &ux, &uy, &dti, &dtj);
            const double y = lam + m - sd;
            if (y <= 0.0) continue;
            total += y * y;
            grad[i] += y * ux;
            grad[j] -= y * ux;
            grad[n + i] += y * uy;
            grad[n + j] -= y * uy;
            grad[2 * n + i] -= y * dti;
            grad[2 * n + j] -= y * dtj;
        }
    }

    double yc_sum = 0.0;
    for (int i = 0; i < n; ++i) {
        const double dx = px[i], dy = py[i];
        const double dist = sqrt(dx * dx + dy * dy);
        const double a = dx * cth[i] + dy * sth[i];
        const double b = -dx * sth[i] + dy * cth[i];
        const double lam = lam_cont[i];
        lam_sq += lam * lam;
        const int front = a >= 0.0;
        const double rho = front ? dist + 1.0 : sqrt(dist * dist + 1.0 + 2.0 * fabs(b));
        const double y = lam + rho - R;
        if (y <= 0.0) continue;
        total += y * y;
        yc_sum += y;
        double gx, gy;
        if (front) {
            if (dist > 0.0) { gx = dx / dist; gy = dy / dist; } else { gx = 0.0; gy = 0.0; }
        } else {
            const double sgb = sgn(b);
            gx = (dx - sgb * sth[i]) / rho;
            gy = (dy + sgb * cth[i]) / rho;
            grad[2 * n + i] -= y * a * sgb / rho;
        }
        grad[i] += y * gx;
        grad[n + i] += y * gy;
    }

    for (int q = 0; q < 3 * n; ++q) grad[q] *= mu;
    grad[3 * n] = 1.0 - mu * yc_sum;
    *value = R + 0.5 * mu * (total - lam_sq);
    return 0;
}

/* ------------------------------------------------------------------------- */
/* L-BFGS on the augmented Lagrangian                                        */
/* ------------------------------------------------------------------------- */

typedef struct {
    int n;
    const double *lam_pair;
    const double *lam_cont;
    const double *margin_pair;   /* required clearance of every pair (negative allows penetration) */
    double mu;
    long nfev;
} ALCtx;

static double dot(const double *a, const double *b, int n)
{
    double s = 0.0;
    for (int k = 0; k < n; ++k) s += a[k] * b[k];
    return s;
}

static void al_eval(ALCtx *c, const double *x, double *f, double *g)
{
    c->nfev++;
    al_objective(c->n, x, c->mu, c->lam_pair, c->lam_cont, c->margin_pair, f, g);
}

/*
 * Strong-Wolfe line search (Nocedal & Wright, Algorithms 3.5 and 3.6) with a
 * bisecting zoom.  Returns 1 when the Wolfe conditions hold, 0 when it falls
 * back to the best point satisfying sufficient decrease, or -1 when no
 * sufficient decrease was found (the returned point is then x itself).
 */
static int line_search(ALCtx *c, const double *x, double f, const double *g, const double *d, double dg,
                       double *xn, double *fn, double *gn, double *xb, double *fb, double *gb, int max_evals)
{
    const int n = 3 * c->n + 1;   /* dimension of the state vector */
    const double c1 = 1e-4, c2 = 0.9;
    const size_t bytes = (size_t)n * sizeof(double);
    double a_prev = 0.0, f_prev = f, dg_prev = dg;
    double alpha = 1.0;
    double lo = 0.0, flo = f, dglo = dg, hi = 0.0, fhi = f, dghi = dg;
    int have_best = 0, zoom = 0, used = 0;

    for (int i = 0; used < max_evals; ++i) {
        for (int k = 0; k < n; ++k) xn[k] = x[k] + alpha * d[k];
        al_eval(c, xn, fn, gn);
        used++;
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "  bracket alpha %.3e f %.9f (f0 %.9f dg %.3e)\n", alpha, *fn, f, dg);
#endif
        if (*fn <= f + c1 * alpha * dg && (!have_best || *fn < *fb)) {
            memcpy(xb, xn, bytes); *fb = *fn; memcpy(gb, gn, bytes); have_best = 1;
        }
        if (*fn > f + c1 * alpha * dg || (i > 0 && *fn >= f_prev)) {
            lo = a_prev; flo = f_prev; dglo = dg_prev;
            hi = alpha; fhi = *fn; dghi = dot(gn, d, n);
            zoom = 1;
            break;
        }
        const double dgn = dot(gn, d, n);
        if (fabs(dgn) <= -c2 * dg) return 1;
        if (dgn >= 0.0) {
            lo = alpha; flo = *fn; dglo = dgn;
            hi = a_prev; fhi = f_prev; dghi = dg_prev;
            zoom = 1;
            break;
        }
        a_prev = alpha; f_prev = *fn; dg_prev = dgn;
        alpha *= 2.0;
    }

    while (zoom && used < max_evals) {
        /* Minimiser of the cubic Hermite interpolant through lo and hi
         * (Nocedal & Wright, eq. 3.59), safeguarded inside the bracket. */
        const double width = hi - lo;
        double aj = lo + 0.5 * width;
        if (lo != hi) {
            const double d1 = dglo + dghi - 3.0 * (flo - fhi) / (lo - hi);
            const double disc = d1 * d1 - dglo * dghi;
            if (isfinite(disc) && disc >= 0.0) {
                const double d2 = copysign(sqrt(disc), width);
                const double denom = dghi - dglo + 2.0 * d2;
                if (denom != 0.0) {
                    const double trial = hi - width * (dghi + d2 - d1) / denom;
                    const double bound_lo = fmin(lo, hi) + 0.1 * fabs(width);
                    const double bound_hi = fmax(lo, hi) - 0.1 * fabs(width);
                    if (isfinite(trial) && trial >= bound_lo && trial <= bound_hi) aj = trial;
                }
            }
        }
        for (int k = 0; k < n; ++k) xn[k] = x[k] + aj * d[k];
        al_eval(c, xn, fn, gn);
        used++;
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "  zoom    alpha %.3e f %.9f (lo %.3e hi %.3e)\n", aj, *fn, lo, hi);
#endif
        if (*fn <= f + c1 * aj * dg && (!have_best || *fn < *fb)) {
            memcpy(xb, xn, bytes); *fb = *fn; memcpy(gb, gn, bytes); have_best = 1;
        }
        if (*fn > f + c1 * aj * dg || *fn >= flo) {
            hi = aj; fhi = *fn; dghi = dot(gn, d, n);
        } else {
            const double dgj = dot(gn, d, n);
            if (fabs(dgj) <= -c2 * dg) return 1;
            if (dgj * (hi - lo) >= 0.0) { hi = lo; fhi = flo; dghi = dglo; }
            lo = aj; flo = *fn; dglo = dgj;
        }
        if (fabs(hi - lo) < 1e-15 * fmax(1.0, fabs(lo))) break;
    }
    (void)fhi; (void)dghi;
    if (have_best) {
        memcpy(xn, xb, bytes); *fn = *fb; memcpy(gn, gb, bytes);
        return 0;
    }
    memcpy(xn, x, bytes); *fn = f; memcpy(gn, g, bytes);
    return -1;
}

/*
 * Minimise the augmented Lagrangian from x.  Returns 0 on gtol, 1 when the
 * line search fails, 2 on maxiter.
 */
static int lbfgs(ALCtx *c, double *x, double *f, double *g, int maxiter, int m, double gtol)
{
    const int n = 3 * c->n + 1;   /* dimension of the state vector */
    const size_t bytes = (size_t)n * sizeof(double);
    if (m < 1) m = 1;
    if (m > MAX_M) m = MAX_M;
    double *S = malloc(bytes * (size_t)m), *Y = malloc(bytes * (size_t)m);
    double *rho = malloc(sizeof(double) * (size_t)m), *alpha = malloc(sizeof(double) * (size_t)m);
    double *work = malloc(bytes * 6);
    double *q = work, *d = work + n, *xn = work + 2 * n, *gn = work + 3 * n, *xb = work + 4 * n, *gb = work + 5 * n;
    if (!S || !Y || !rho || !alpha || !work) {
        free(S); free(Y); free(rho); free(alpha); free(work);
        return -1;
    }
    int count = 0, status = 2;
    al_eval(c, x, f, g);

    for (int it = 0; it < maxiter; ++it) {
        double gmax = 0.0;
        for (int k = 0; k < n; ++k) gmax = fmax(gmax, fabs(g[k]));
        if (gmax <= gtol) { status = 0; break; }

        /* two-loop recursion */
        memcpy(q, g, bytes);
        for (int i = count - 1; i >= 0; --i) {
            const double *s = S + (size_t)i * n, *y = Y + (size_t)i * n;
            const double a = rho[i] * dot(s, q, n);
            alpha[i] = a;
            for (int k = 0; k < n; ++k) q[k] -= a * y[k];
        }
        double gamma;
        if (count > 0) {
            const double *sl = S + (size_t)(count - 1) * n, *yl = Y + (size_t)(count - 1) * n;
            const double yy = dot(yl, yl, n);
            gamma = yy > 0.0 ? dot(sl, yl, n) / yy : 1.0;
        } else {
            const double gn2 = sqrt(dot(g, g, n));
            gamma = 1.0 / (gn2 > 1.0 ? gn2 : 1.0);
        }
        for (int k = 0; k < n; ++k) d[k] = gamma * q[k];
        for (int i = 0; i < count; ++i) {
            const double *s = S + (size_t)i * n, *y = Y + (size_t)i * n;
            const double coef = alpha[i] - rho[i] * dot(y, d, n);
            for (int k = 0; k < n; ++k) d[k] += coef * s[k];
        }
        for (int k = 0; k < n; ++k) d[k] = -d[k];

        double dg = dot(g, d, n);
        if (!(dg < 0.0)) {
            count = 0;
            const double gn2 = sqrt(dot(g, g, n));
            const double sc = 1.0 / (gn2 > 1.0 ? gn2 : 1.0);
            for (int k = 0; k < n; ++k) d[k] = -sc * g[k];
            dg = -sc * dot(g, g, n);
        }

        double fn = 0.0, fb = 0.0;
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "iter %d f %.9f gmax %.3e dg %.3e count %d\n", it, *f, gmax, dg, count);
#endif
        const int ls = line_search(c, x, *f, g, d, dg, xn, &fn, gn, xb, &fb, gb, 25);
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "  line search -> %d, f %.9f\n", ls, fn);
#endif
        if (ls < 0) {
            if (count > 0) { count = 0; continue; }   /* retry with steepest descent */
            status = 1;
            break;
        }

        double sy = 0.0, ss = 0.0, yy = 0.0;
        for (int k = 0; k < n; ++k) {
            const double s = xn[k] - x[k], y = gn[k] - g[k];
            sy += s * y; ss += s * s; yy += y * y;
        }
        if (sy > 1e-12 * sqrt(ss * yy)) {
            if (count == m) {
                memmove(S, S + n, bytes * (size_t)(m - 1));
                memmove(Y, Y + n, bytes * (size_t)(m - 1));
                memmove(rho, rho + 1, sizeof(double) * (size_t)(m - 1));
                count = m - 1;
            }
            memcpy(S + (size_t)count * n, xn, bytes);
            memcpy(Y + (size_t)count * n, gn, bytes);
            for (int k = 0; k < n; ++k) {
                S[(size_t)count * n + k] -= x[k];
                Y[(size_t)count * n + k] -= g[k];
            }
            rho[count] = 1.0 / sy;
            count++;
        }
        memcpy(x, xn, bytes);
        *f = fn;
        memcpy(g, gn, bytes);
    }
    free(S); free(Y); free(rho); free(alpha); free(work);
    return status;
}

/* Quadratic-penalty relaxation with a rising penalty weight (zero multipliers). */
int soft_relax(int n, double *x, const double *schedule, int n_mu, int maxiter, int m,
                const double *margin_pair, long *nfev)
{
    if (n < 0 || n > MAX_SHAPES) return -1;
    const size_t npair = (size_t)n * (size_t)(n - 1) / 2;
    double *zp = calloc(npair ? npair : 1, sizeof(double));
    double *zc = calloc((size_t)n, sizeof(double));
    double *g = malloc(sizeof(double) * (size_t)(3 * n + 1));
    if (!zp || !zc || !g) { free(zp); free(zc); free(g); return -1; }
    ALCtx c = {n, zp, zc, margin_pair, 0.0, 0};
    double f = 0.0;
    for (int s = 0; s < n_mu; ++s) {
        c.mu = schedule[s];
        const long before = c.nfev;
        const int status = lbfgs(&c, x, &f, g, maxiter, m, 1e-9);
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "soft mu %.0e status %d nfev %ld f %.9f\n", c.mu, status, c.nfev - before, f);
#endif
    }
    *nfev = c.nfev;
    free(zp); free(zc); free(g);
    return 0;
}

/* Augmented-Lagrangian polishing: multiplier updates until violation <= tol. */
int al_polish(int n, double *x, double mu, int outer, int maxiter, int m,
                const double *margin_pair, double tol, long *nfev)
{
    if (n < 0 || n > MAX_SHAPES) return -1;
    const size_t npair = (size_t)n * (size_t)(n - 1) / 2;
    double *lp = calloc(npair ? npair : 1, sizeof(double));
    double *lc = calloc((size_t)n, sizeof(double));
    double *g = malloc(sizeof(double) * (size_t)(3 * n + 1));
    if (!lp || !lc || !g) { free(lp); free(lc); free(g); return -1; }
    ALCtx c = {n, lp, lc, margin_pair, mu, 0};
    double f = 0.0;
    for (int k = 0; k < outer; ++k) {
        const long before = c.nfev;
        const int status = lbfgs(&c, x, &f, g, maxiter, m, 1e-11);
#ifdef SEMIPACK_DEBUG
        fprintf(stderr, "polish outer %d status %d nfev %ld f %.9f\n", k, status, c.nfev - before, f);
#endif
        const double *px = x, *py = x + n, *th = x + 2 * n;
        const double R = x[3 * n];
        double viol = -1e300;
        size_t q = 0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j, ++q) {
                const double dx = px[j] - px[i], dy = py[j] - py[i];
                const double m = margin_pair[q];
                const double reach = 2.0 + m + lp[q];
                if (dx * dx + dy * dy >= reach * reach) continue;
                double sd, ux, uy, dti, dtj;
                pair_one(px[i], py[i], th[i], px[j], py[j], th[j], &sd, &ux, &uy, &dti, &dtj);
                const double y = lp[q] + m - sd;
                if (y > 0.0) lp[q] = y;
                if (m - sd > viol) viol = m - sd;
            }
        }
        for (int i = 0; i < n; ++i) {
            const double dx = px[i], dy = py[i];
            const double dist = sqrt(dx * dx + dy * dy);
            const double a = dx * cos(th[i]) + dy * sin(th[i]);
            const double b = -dx * sin(th[i]) + dy * cos(th[i]);
            const double rho = a >= 0.0 ? dist + 1.0 : sqrt(dist * dist + 1.0 + 2.0 * fabs(b));
            const double y = lc[i] + rho - R;
            if (y > 0.0) lc[i] = y;
            if (rho - R > viol) viol = rho - R;
        }
        if (viol <= tol) break;
    }
    *nfev = c.nfev;
    free(lp); free(lc); free(g);
    return 0;
}
