/** \file TEOBResumSPostAdiabEcc.c
 *  \brief Post-adiabatic dynamics for bound eccentric orbits, in equinoctial elements
 *
 *  Equations cited from eccpa paper as Eq. (number) [label]. Notation, code -> paper:
 *    J                 pphi
 *    U                 r_a^2 = alpha^2 + beta^2 (derivatives in width are taken in U)
 *    e_geo             r_a/r_c
 *    theta             Lambda = X + T and lambda = phi - V, Eq. (44) [eq:TV_maps]
 *    omega[th]         their frequencies n and (1 + k) n
 *    F, F_th           rates at one point, Eqs. (16), (41), App. A
 *    Fbar, Fbar_th     orbit averages, Eq. (B1); Fbar2, Fbar3, Fbarcorr: higher orders
 *    ctilde1, thtilde1 oscillating parts c~(1), theta~(1), Eqs. (26), (29)
 *    kappa_m           m-th Fourier coefficient in chi over r_a^m, Eq. (C6)
 *    nodes             X_j = w + 2 pi (j + 1/2)/N, Eq. (C4)
 *    checkpoints       points of LO evolution where corr2_*, corr3_* are computed (App. C)
 */
#include <string.h>
#include <stdlib.h>
#include "TEOBResumS.h"

/** PostAdDynamics: allocation and release */

/**
 * Function: PostAdDynamics_free
 * -----------------------------
 *   Free PostAdDynamics and its arrays.
 *
 *   @param[in,out] pa : struct, set to NULL
 */
void PostAdDynamics_free(PostAdDynamics **pa)
{
  PostAdDynamics *pad = *pa;
  if (pad == NULL) return;
  free(pad->evo_block);
  free(pad->evo_nharm);
  free(pad->fine_arrays);
  free(pad);
  *pa = NULL;
}

/**
 * Function: PostAdDynamics_alloc
 * ------------------------------
 *   Allocate PostAdDynamics (calloc'd), per-sample arrays in one block
 *
 *   @param[out] pa   : struct, NULL if out of memory
 *   @param[in]  size : number of evolution samples arrays can hold
 *   @return  0 on success, 1 if out of memory
 */
int PostAdDynamics_alloc(PostAdDynamics **pa, int size)
{
  *pa = (PostAdDynamics *) calloc(1, sizeof(PostAdDynamics));
  if (*pa == NULL) return 1;
  PostAdDynamics *pad = *pa;

  // largest number of nodes an orbit may be sampled at.
  // PA may use fewer, initial data keeps it at max
  pad->nmax = ECCPA_NODES_MAX;

  pad->size = size;
  const int narr = 1 + ECCPA_EVO_NVARS + (ECCPA_OSC_N + 2*ECCPA_TH_N)*2*(ECCPA_HARMONICS_MAX + 1);
  pad->evo_block = (double *) calloc((size_t) narr*size, sizeof(double));
  pad->evo_nharm = (int *) calloc(size, sizeof(int));
  if (!pad->evo_block || !pad->evo_nharm) {
    PostAdDynamics_free(pa);
    return 1;
  }
  double *cursor = pad->evo_block;
  pad->time = cursor;  cursor += size;
  for (int idx_var = 0; idx_var < ECCPA_EVO_NVARS; idx_var++) { pad->data[idx_var] = cursor;  cursor += size; }
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
    for (int idx_cs = 0; idx_cs < 2; idx_cs++)
      for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++)
        { pad->evo_osc1_coef[idx_osc][idx_cs][idx_harm] = cursor;  cursor += size; }
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    for (int idx_cs = 0; idx_cs < 2; idx_cs++)
      for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
        pad->evo_kappa[idx_th][idx_cs][idx_harm]    = cursor;  cursor += size;
        pad->evo_kappa_dra2[idx_th][idx_cs][idx_harm] = cursor;  cursor += size;
      }
  return 0;
}

/** Eight-point Gauss-Legendre rule on [-1, 1] (Abramowitz & Stegun, Table 25.4) */
static const double eccpa_gl8_x[8] = {
  -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
   0.1834346424956498,  0.5255324099163290,  0.7966664774136267,  0.9602898564975363
};
static const double eccpa_gl8_w[8] = {
   0.1012285362903763,  0.2223810344533745,  0.3137066458778873,  0.3626837833783620,
   0.3626837833783620,  0.3137066458778873,  0.2223810344533745,  0.1012285362903763
};

/** Helpers wrapping Hamiltonian calls */

/** dH/dr at (r, prstar = 0, pphi). */
static double eccpa_cons_Hr(double r, double pphi, Dynamics *dyn)
{
  double dH_dr;
  eob_ecc_ham(r, 0.0, pphi, dyn, NULL, &dH_dr, NULL, NULL, NULL, NULL, NULL,
              NULL, NULL, NULL, NULL, NULL, NULL);
  return dH_dr;
}

/** dH/d(prstar^2) = (dH/dprstar)/(2 prstar). prstar = 0 uses l'Hopital rule */
static double eccpa_cons_dH_dprs2(double r, double prstar, double pphi, Dynamics *dyn)
{
  if (prstar <= 0.0) {   /* callers pass a square root, so this is prstar = 0 exactly */
    double d2H0;
    eob_ecc_ham(r, 0.0, pphi, dyn, NULL, NULL, NULL, NULL, NULL, &d2H0, NULL,
                NULL, NULL, NULL, NULL, NULL, NULL);
    return 0.5*d2H0;
  }
  double dH_dprstar;
  eob_ecc_ham(r, prstar, pphi, dyn, NULL, NULL, &dH_dprstar, NULL, NULL, NULL, NULL,
              NULL, NULL, NULL, NULL, NULL, NULL);
  return dH_dprstar/(2.0*prstar);
}

/**
 * Function: eccpa_cons_deltaH
 * ---------------------------
 *   deltaH(r_c) of Eq. (C1) and its derivative H_r(r_c + r_a) - H_r(r_c - r_a).
 *   Direct difference of two H, or integral of H_r at small e (App. C).
 *
 *   @return  1 if inner turning point (or a node) is not above r = 1, 0 otherwise
 */
static int eccpa_cons_deltaH(double pphi, double r_c, double r_a, int use_direct, Dynamics *dyn,
                             double *deltaH, double *ddeltaH_drc)
{
  if (use_direct) {
    double H_p, H_m, Hrp, Hrm;
    if (!(r_c - r_a > 1.0)) return 1;
    eob_ecc_ham(r_c + r_a, 0.0, pphi, dyn, &H_p, &Hrp, NULL, NULL, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL, NULL);
    eob_ecc_ham(r_c - r_a, 0.0, pphi, dyn, &H_m, &Hrm, NULL, NULL, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL, NULL);
    *deltaH      = H_p - H_m;
    *ddeltaH_drc = Hrp - Hrm;
    return 0;
  }
  double sum = 0.0;
  for (int idx_gl = 0; idx_gl < 8; idx_gl++) {
    const double r_gl = r_c + r_a*eccpa_gl8_x[idx_gl];
    if (!(r_gl > 1.0)) return 1;
    sum += eccpa_gl8_w[idx_gl]*eccpa_cons_Hr(r_gl, pphi, dyn);
  }
  *deltaH      = sum*r_a;
  *ddeltaH_drc = eccpa_cons_Hr(r_c + r_a, pphi, dyn) - eccpa_cons_Hr(r_c - r_a, pphi, dyn);
  return 0;
}

/** Conservative orbit, set by (pphi, r_a) */

/** Direction w of periastron, z = r_a exp(i w); 0 at z = 0, where it is undefined and nothing
 *  depends on it. */
static double eccpa_peri_angle(double alpha, double beta)
{
  return (alpha*alpha + beta*beta > 0.0) ? atan2(beta, alpha) : 0.0;
}

/**
 * Function: eccpa_nnodes
 * ----------------------
 *   Nodes for a one-period average to reach a relative accuracy of 1e-11, Eq. (C5), capped at
 *   pa->nmax (stage uses a lower cap than initial data).
 *   For a Fourier series (series = 1) only N/2 - 1 harmonics are resolved.
 *
 *   @param[in] pa     : PostAdDynamics, for nmax
 *   @param[in] e_geo  : r_a/r_c
 *   @param[in] series : 0 for an average, 1 for a Fourier series
 *   @return  number of nodes
 */
static int eccpa_nnodes(const PostAdDynamics *pa, double e_geo, int series)
{
  const double avg_tol = 1e-11;   /* relative accuracy of an orbit average, error ~ C e^N */
  const int nodes_min = 4;        /* min nodes (m = 1 harmonic needed by z rates) */
  int nnodes = 1;
  if (!(e_geo > 0.0)) nnodes = series ? nodes_min : 1;
  else if (e_geo >= 1.0) nnodes = ECCPA_NODES_MAX;
  else {
    const double need = log(avg_tol/30.0)/log(e_geo);
    const double target = series ? 2.0*need + 2.0 : need;
    if (target > ECCPA_NODES_MAX) nnodes = ECCPA_NODES_MAX;   /* before doubling, which overflows as e -> 1 */
    else {
      while (nnodes < target) nnodes *= 2;
      if (nnodes < nodes_min) nnodes = nodes_min;
      if (nnodes > ECCPA_NODES_MAX) nnodes = ECCPA_NODES_MAX;
    }
  }
  return (nnodes > pa->nmax) ? pa->nmax : nnodes;
}

/**
 * Function: eob_eccpa_nper
 * ------------------------
 *   Samples per orbital period for reconstruction, Eq. (C9).
 *
 *   @param[in] e_geo : r_a/r_c of orbits being sampled
 *   @return  samples per orbital period
 */
int eob_eccpa_nper(double e_geo)
{
  if (!(e_geo > 0.0))  return ECCPA_NPER_MIN;
  if (e_geo >= 1.0)    return 1000000;
  const double nper_tol = 1e-7;   /* reconstruction sampling accuracy, sets samples per period */
  const double need = log(nper_tol)/log(e_geo);
  if (need > 1000000) return 1000000;   /* before cast, which overflows as e -> 1 */
  int nper_e = (int) ceil(need);
  if (nper_e < ECCPA_NPER_MIN) nper_e = ECCPA_NPER_MIN;
  if (nper_e > 1000000) nper_e = 1000000;
  return nper_e;
}

/**
 * Function: eccpa_cons_circular
 * -----------------------------
 *   Circular radius r_circ at this pphi (minimum of H(r, 0, pphi)) and H_rr, H_rrr, H_rJ there.
 *
 *   @return  0 on success, 1 if no minimum was found
 */
static int eccpa_cons_circular(PostAdDynamics *pa, double pphi, Dynamics *dyn, int oslot)
{
  /* Newtonian guess for r_circ */
  const double r_guess = (SQ(pphi) > 2.0) ? SQ(pphi) : 10.0;
  double r = r_guess;
  double Hrr = 0.0;

  /* Newton on H_r = 0 first, bisection if it fails */
  for (int attempt = 0; attempt < 2; attempt++) {
    int fail = 0;
    if (attempt == 0) {
      fail = 1;   /* unless Newton converges */
      for (int it = 0; it < 12; it++) {
        double Hr;
        eob_ecc_ham_rr(r, pphi, dyn, &Hr, NULL, &Hrr);
        if (!isfinite(Hr) || !isfinite(Hrr) || Hrr == 0.0) break;
        const double step = Hr/Hrr;
        r -= step;
        /* some potentials have second minimum at r ~ 1. Leave all r < 2 to bisect */
        if (!(r > 2.0) || !isfinite(r)) break;
        if (fabs(step) < ECCPA_NEWTON_RTOL*r) { fail = 0; break; }
      }
    } else {
      /* H_r > 0 outside minimum, and < 0 between minimum and peak of the
         potential. Step from seed until H_r changes sign, then bisect. */
      double lo = r_guess, hi = r_guess;
      double flo, fhi, dum;
      eob_ecc_ham_rr(lo, pphi, dyn, &flo, NULL, &dum);
      if (!isfinite(flo)) return 1;
      fhi = flo;
      for (int it = 0; ; it++) {
        if (flo < 0.0 && fhi > 0.0) break;
        /* 80 is a cap, should never be reached under normal circumstances... */
        if (it == 80) return 1;
        if (flo > 0.0) { hi = lo; fhi = flo; lo *= 0.9; eob_ecc_ham_rr(lo, pphi, dyn, &flo, NULL, &dum); }
        else           { lo = hi; flo = fhi; hi *= 1.1; eob_ecc_ham_rr(hi, pphi, dyn, &fhi, NULL, &dum); }
        if (!isfinite(flo) || !isfinite(fhi) || !(lo > 1.0)) return 1;
      }
      // Bisection
      for (int it = 0; it < 200; it++) {
        r = 0.5*(lo + hi);
        double Hr;
        eob_ecc_ham_rr(r, pphi, dyn, &Hr, NULL, &dum);
        if (!isfinite(Hr)) return 1;
        if (Hr < 0.0) lo = r; else hi = r;
        if (hi - lo < ECCPA_NEWTON_RTOL*r) break;
      }
    }
    if (!fail) {
      pa->cons_orb[oslot][ECCPA_ORB_R_CIRC] = r;

      /* H_rr analytic; H_rrr, H_r,pphi from differences of analytic H_rr, H_pphi at r_circ +- h */
      const double h = 1e-4*r;
      double Hrr_p, Hrr_m, Hpphi_p, Hpphi_m;
      eob_ecc_ham_rr(r, pphi, dyn, NULL, NULL, &pa->cons_orb[oslot][ECCPA_ORB_HRR]);
      eob_ecc_ham_rr(r + h, pphi, dyn, NULL, &Hpphi_p, &Hrr_p);
      eob_ecc_ham_rr(r - h, pphi, dyn, NULL, &Hpphi_m, &Hrr_m);
      pa->cons_orb[oslot][ECCPA_ORB_HRRR]    = (Hrr_p - Hrr_m)/(2.0*h);
      pa->cons_orb[oslot][ECCPA_ORB_HR_PPHI] = (Hpphi_p - Hpphi_m)/(2.0*h);
      if (pa->cons_orb[oslot][ECCPA_ORB_HRR] > 0.0) return 0;   /* a minimum of radial potential */
    }
  }
  return 1;
}

/**
 * Function: eccpa_cons_rc_newton
 * ------------------------------
 *   r_c by Newton on deltaH(r_c) = 0, Eq. (C1).
 *   Wide orbits restart from previous root in slot.
 *
 *   @param[in]     r_a : half-width of radial oscillation
 *   @param[in,out] r_c : seed in, root out
 *   @return  1 if r_c is trusted, 0 if bracket has to run
 */
static int eccpa_cons_rc_newton(PostAdDynamics *pa, double r_a, Dynamics *dyn, int oslot, double *r_c)
{
  const double pphi = pa->cons_orb[oslot][ECCPA_ORB_PPHI];
  const double r_circ = pa->cons_orb[oslot][ECCPA_ORB_R_CIRC];
  const double e_seed = r_a/(*r_c);   /* r_c is in/out, with seed in and root out */
  const double e_seed4     = e_seed*e_seed*e_seed*e_seed;
  int bad_fast = 0;

  /* Newton from seed, unless seed is good enough or orbit is wide */
  const double rc_seed_tol = 1e-10;   /* r_c seed taken as converged below this */
  const double rc_wide = 0.5;         /* r_a/r_circ above which r_c is bracketed */
  if (1.4*e_seed4 > rc_seed_tol && !(r_a > rc_wide*r_circ)) {
    const int use_direct = (e_seed > ECCPA_E_DIRECT);
    double step_prev = 0.0;
    int converged = 0;
    for (int it = 0; it < 12; it++) {
      double deltaH, ddeltaH_drc;
      if (eccpa_cons_deltaH(pphi, *r_c, r_a, use_direct, dyn, &deltaH, &ddeltaH_drc)
          || ddeltaH_drc == 0.0 || !isfinite(deltaH) || !isfinite(ddeltaH_drc)) {
        bad_fast = 1;
        break;
      }
      const double step = deltaH/ddeltaH_drc;
      *r_c -= step;
      if (!(*r_c - r_a > 1.0) || !isfinite(*r_c)) {
        bad_fast = 1;
        break;
      }
      /* Stop on next step we expect, step^2/step_prev, rather than on step just
         taken. */
      if ((step_prev > 0.0 && step*step < ECCPA_NEWTON_RTOL*(*r_c)*step_prev)
          || fabs(step) < ECCPA_NEWTON_RTOL*(*r_c)) { converged = 1; break; }
      step_prev = fabs(step);
    }
    if (!converged) bad_fast = 1;   /* out of iterations: bracket decides */
  }

  /* wide orbit: restart from previous root */
  const double seed = pa->cons_orb[oslot][ECCPA_ORB_R_C];
  if (!bad_fast && r_a > rc_wide*r_circ && isfinite(seed)
      && seed - r_a > 1.0 && seed > r_circ - r_a && seed < r_circ + r_a) {
    double rc_try = seed, step_prev = 0.0;
    for (int it = 0; it < 8; it++) {
      double deltaH, ddeltaH_drc;
      if (eccpa_cons_deltaH(pphi, rc_try, r_a, 1, dyn, &deltaH, &ddeltaH_drc)
          || !(ddeltaH_drc > 0.0) || !isfinite(deltaH)) break;
      const double step = deltaH/ddeltaH_drc;
      rc_try -= step;
      if (!(rc_try - r_a > 1.0) || !isfinite(rc_try)) break;
      if ((step_prev > 0.0 && step*step < ECCPA_NEWTON_RTOL*rc_try*step_prev)
          || fabs(step) < ECCPA_NEWTON_RTOL*rc_try) {
        if (fabs(rc_try - seed) < 0.01*r_a) { *r_c = rc_try; return 1; }
        break;
      }
      step_prev = fabs(step);
    }
  }

  /* Check that r_c lies within expected range (r_circ - r_a, r_circ + r_a). 
     if not return an error (and proceed with eccpa_cons_rc_bracket) */
  return !(bad_fast || !isfinite(*r_c) || !(*r_c - r_a > 1.0)
           || *r_c < r_circ - r_a || *r_c > r_circ + r_a
           || r_a > rc_wide*r_circ);
}

/**
 * Function: eccpa_cons_rc_bracket
 * -------------------------------
 *   r_c by bisection on deltaH in (r_circ - r_a, r_circ + r_a), with Newton steps when they stay inside.
 *   lower end is moved out if deltaH >= 0 there (large r_a).
 *
 *   @param[in]  r_a : half-width of radial oscillation
 *   @param[out] r_c : root
 *   @return  0 on success, 1 if no bound orbit of this width exists
 */
static int eccpa_cons_rc_bracket(PostAdDynamics *pa, double r_a, Dynamics *dyn, int oslot,
                                 double *r_c)
{
  const double pphi = pa->cons_orb[oslot][ECCPA_ORB_PPHI];
  const double r_circ = pa->cons_orb[oslot][ECCPA_ORB_R_CIRC];
  double lo = r_circ - r_a, hi = r_circ + r_a;
  if (lo < r_a + 2.0) lo = r_a + 2.0;
  double deltaH_lo = 0.0, deltaH_hi = 0.0, H_p = 0.0, H_m = 0.0, H_at_lo_out = 0.0;
  int lo_ok = 0;

  /* Go out by factors of 2 until inner turning point is outside potential peak.
     If too far out, bisect between last two radii */
  double r_in  = 0.0;   /* inside peak */
  double r_out = 0.0;   /* too far out for orbit this wide */
  for (int it = 0; it <= 20; it++) {
    const double r_try = lo - r_a;
    int inside_peak = 0;

    if (hi > lo) {
      double Hr_m;
      eob_ecc_ham(lo + r_a, 0.0, pphi, dyn, &H_p, NULL, NULL, NULL, NULL, NULL, NULL,
                  NULL, NULL, NULL, NULL, NULL, NULL);
      eob_ecc_ham(r_try, 0.0, pphi, dyn, &H_m, &Hr_m, NULL, NULL, NULL, NULL, NULL,
                  NULL, NULL, NULL, NULL, NULL, NULL);
      H_at_lo_out = H_p;   /* = H(r_circ) if lo was not moved */
      deltaH_lo   = H_p - H_m;
      if (isfinite(deltaH_lo) && deltaH_lo < 0.0) {
        lo_ok = 1;
        break;
      }
      inside_peak = !isfinite(H_m) || !(Hr_m < 0.0);
    }

    if (inside_peak) {
      r_in = r_try;
    } else if (r_in > 0.0) {
      r_out = r_try;
    } else if (!(hi > lo)) {
      return 1;   /* no room for orbit this wide */
    }

    if (r_out > 0.0) {
      lo = r_a + 0.5*(r_in + r_out);
    } else {
      lo = r_a + 2.0*r_try;
    }
  }
  if (!lo_ok) return 1;
  const int clamped = (r_circ - r_a < lo);   /* lower end was moved */
  eob_ecc_ham(hi + r_a, 0.0, pphi, dyn, &H_p, NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL);
  /* H(r_circ) already computed unless lo moved */
  if (clamped)
    eob_ecc_ham(hi - r_a, 0.0, pphi, dyn, &H_m, NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL,NULL);
  else
    H_m = H_at_lo_out;         /* same radius, carried over rather than recomputed */
  deltaH_hi = H_p - H_m;
  if (!isfinite(deltaH_hi) || !(deltaH_hi > 0.0)) return 1;
  *r_c = 0.5*(lo + hi);
  for (int it = 0; it < 80; it++) {
    /* r_c - r_a doesn't go below 2, so only a non-finite deltaH fails here */
    double deltaH, ddeltaH_drc;
    if (eccpa_cons_deltaH(pphi, *r_c, r_a, 1, dyn, &deltaH, &ddeltaH_drc) || !isfinite(deltaH))
      return 1;
    if (deltaH > 0.0) hi = *r_c; else lo = *r_c;
    double r_new = (ddeltaH_drc != 0.0 && isfinite(ddeltaH_drc)) ? *r_c - deltaH/ddeltaH_drc
                                                               : 0.5*(lo + hi);
    /* Newton inside bracket, bisection outside it */
    if (!isfinite(r_new) || !(r_new > lo) || !(r_new < hi)) r_new = 0.5*(lo + hi);
    const double move = fabs(r_new - *r_c);
    *r_c = r_new;
    if (move < ECCPA_NEWTON_RTOL*(*r_c)) break;
  }
  return (!isfinite(*r_c) || !(*r_c - r_a > 1.0)) ? 1 : 0;
}

/**
 * Function: eccpa_cons_rc
 * -----------------------
 *   r_c, e_geo, E and H_r at periastron (ECCPA_ORB_HR_M) of orbit (pphi, r_a), Eq. (C1).
 *   Newton from seed, or from expansion r_c = r_circ - H_rrr r_a^2/(6 H_rr) if seed <= 0;
 *   bracket if Newton fails.
 *
 *   @return  0 on success, 1 if no bound orbit of this width was found
 */
static int eccpa_cons_rc(PostAdDynamics *pa, double r_a, Dynamics *dyn, int oslot, double seed)
{
  const double pphi = pa->cons_orb[oslot][ECCPA_ORB_PPHI];

  /* At r_a = 0 seed is r_circ, two turning points coincide and there is nothing
     to solve, so we go straight to quantities below. */
  const double *orb = pa->cons_orb[oslot];
  double r_c = (seed > 0.0) ? seed : orb[ECCPA_ORB_R_CIRC] - orb[ECCPA_ORB_HRRR]*r_a*r_a/(6.0*orb[ECCPA_ORB_HRR]);
  if (seed > 0.0) pa->cons_orb[oslot][ECCPA_ORB_R_C] = seed;   /* wide orbit restarts from slot's root */

  if (r_a > 0.0
      && !eccpa_cons_rc_newton(pa, r_a, dyn, oslot, &r_c)
      && eccpa_cons_rc_bracket(pa, r_a, dyn, oslot, &r_c)) return 1;

  pa->cons_orb[oslot][ECCPA_ORB_R_C]   = r_c;
  pa->cons_orb[oslot][ECCPA_ORB_E_GEO] = r_a/r_c;
  pa->cons_orb[oslot][ECCPA_ORB_GAP_OK] = 0.0;

  /* E = H at periastron, and H_r there, from one call */
  double *slot = pa->cons_orb[oslot];
  eob_ecc_ham(r_c - r_a, 0.0, pphi, dyn, &slot[ECCPA_ORB_E], &slot[ECCPA_ORB_HR_M], NULL, NULL, NULL, NULL, NULL,
              NULL, NULL, NULL, NULL, NULL, NULL);
  if (!isfinite(slot[ECCPA_ORB_E])) return 1;
  return 0;
}

/**
 * Function: eob_eccpa_cons_orbit
 * ------------------------------
 *   Fill an orbit slot from (pphi, r_a). Returns immediately if slot already holds this orbit.
 *
 *   @param[in] pphi     : pphi
 *   @param[in] r_a   : |z|
 *   @param[in] dyn   : Dynamics structure
 *   @param[in] oslot : orbit slot to fill
 *   @return  0 on success
 */
int eob_eccpa_cons_orbit(PostAdDynamics *pa, double pphi, double r_a, Dynamics *dyn, int oslot)
{
  double *orb = pa->cons_orb[oslot];
  if (orb[ECCPA_ORB_FULL] == 1.0 && orb[ECCPA_ORB_PPHI] == pphi && orb[ECCPA_ORB_R_A] == r_a) return 0; // cache hit
  /* keep previous r_c: eccpa_cons_rc_newton restarts wide orbits from it */
  const double r_c_prev = orb[ECCPA_ORB_R_C];
  memset(orb, 0, sizeof pa->cons_orb[oslot]);
  orb[ECCPA_ORB_R_C] = r_c_prev;
  orb[ECCPA_ORB_PPHI] = pphi;
  orb[ECCPA_ORB_R_A]  = r_a;
  if (eccpa_cons_circular(pa, pphi, dyn, oslot)) return 1;
  if (eccpa_cons_rc(pa, r_a, dyn, oslot, 0.0)) return 1;

  /* c_ra from differentiating deltaH(r_c) = 0; below ECCPA_E_TAYLOR from seed, -H_rrr/(3 H_rr) */
  if (orb[ECCPA_ORB_E_GEO] > ECCPA_E_TAYLOR) {
    const double Hr_p = eccpa_cons_Hr(orb[ECCPA_ORB_R_C] + r_a, pphi, dyn), Hr_m = orb[ECCPA_ORB_HR_M];
    if (Hr_p == Hr_m) return 1;
    orb[ECCPA_ORB_C_RA] = -(Hr_p + Hr_m)/((Hr_p - Hr_m)*r_a);
  } else {
    orb[ECCPA_ORB_C_RA] = -orb[ECCPA_ORB_HRRR]/(3.0*orb[ECCPA_ORB_HRR]);
  }
  orb[ECCPA_ORB_FULL] = 1.0;
  return 0;
}

/** dr_c/dpphi, dr_c/dr_a and dE/dr_a, dE/dpphi, with E = H at periastron (for eccpa_osculate) */
static void eccpa_cons_dE(PostAdDynamics *pa, int oslot, double r_a,
                          Dynamics *dyn, double *c_ra, double *drc_dpphi, double *drc_dra,
                          double *dE_dra, double *dE_dpphi)
{
  const double *orb = pa->cons_orb[oslot];
  *c_ra = orb[ECCPA_ORB_C_RA];
  /* dr_c/dpphi at fixed r_a, -[H_pphi(r_+) - H_pphi(r_-)]/[H_r(r_+) - H_r(r_-)].
     Below ECCPA_E_TAYLOR e -> 0 limit -H_rJ/H_rr; 0 if orbit is degenerate */
  if (!(orb[ECCPA_ORB_E_GEO] > ECCPA_E_TAYLOR)) {
    *drc_dpphi = (orb[ECCPA_ORB_HRR] != 0.0) ? -orb[ECCPA_ORB_HR_PPHI]/orb[ECCPA_ORB_HRR] : 0.0;
  } else {
    const double pphi = orb[ECCPA_ORB_PPHI], r_c = orb[ECCPA_ORB_R_C], r_a0 = orb[ECCPA_ORB_R_A];
    double Hr_p, Hr_m, Hpphi_p, Hpphi_m;
    eob_ecc_ham(r_c + r_a0, 0.0, pphi, dyn, NULL, &Hr_p, NULL, &Hpphi_p, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL, NULL);
    eob_ecc_ham(r_c - r_a0, 0.0, pphi, dyn, NULL, &Hr_m, NULL, &Hpphi_m, NULL, NULL, NULL,
                NULL, NULL, NULL, NULL, NULL, NULL);
    *drc_dpphi = (Hr_p == Hr_m) ? 0.0 : -(Hpphi_p - Hpphi_m)/(Hr_p - Hr_m);
  }
  *drc_dra = (*c_ra)*r_a;
  double Hr = 0.0, Om = 0.0;
  eob_ecc_ham(orb[ECCPA_ORB_R_C] - r_a, 0.0, orb[ECCPA_ORB_PPHI], dyn, NULL, &Hr, NULL, &Om, NULL, NULL,
              NULL, NULL, NULL, NULL, NULL, NULL, NULL);
  *dE_dra = Hr*((*drc_dra) - 1.0);
  *dE_dpphi  = Hr*(*drc_dpphi) + Om;
}

/**
 * Function: eccpa_cons_gap_series
 * -------------------------------
 *   gap(chi) = E - H(r(chi), 0, pphi), Eq. (C2), as a Fourier series, from primitive of
 *   d(gap)/d(chi) = -H_r r_a sin(chi); gap = 0 at both turning points.
 */
static void eccpa_cons_gap_series(PostAdDynamics *pa, int oslot, Dynamics *dyn)
{
  double *orb = pa->cons_orb[oslot];
  EccSeries *series_gap = &pa->cons_gap[oslot];
  const double r_a = orb[ECCPA_ORB_R_A];
  int nnodes_gap = 2*eccpa_nnodes(pa, orb[ECCPA_ORB_E_GEO], 0);
  const int nodes_min_gap = 16;   /* min nodes of gap series */
  if (nnodes_gap < nodes_min_gap) nnodes_gap = nodes_min_gap;
  if (nnodes_gap > ECCPA_NODES_DIM) nnodes_gap = ECCPA_NODES_DIM;

  /* d(gap)/d(chi) = -H_r dr/dchi on nodes; j and Ng - 1 - j share r and have opposite sin,
     so only half are evaluated */
  double dgap[ECCPA_NODES_DIM];
  for (int idx_node = 0; idx_node < nnodes_gap/2; idx_node++) {
    const double chi_node = 2.0*Pi*(idx_node + 0.5)/nnodes_gap;
    dgap[idx_node] = -eccpa_cons_Hr(orb[ECCPA_ORB_R_C] - r_a*cos(chi_node), orb[ECCPA_ORB_PPHI], dyn)*r_a*sin(chi_node);
    dgap[nnodes_gap - 1 - idx_node] = -dgap[idx_node];
  }
  
  /* Fourier series, and its primitive */
  EccSeries series_dgap;
  eob_ecc_series_fit(dgap, nnodes_gap, &series_dgap);
  eob_ecc_series_prim(&series_dgap, series_gap);
  
  /* constant of integration makes gap(0) = 0 at periastron */
  double gap0 = -eob_ecc_series_eval(series_gap, 0.0);

  /* fix apastron residual with (g/2)(1 - cos chi): exact at both ends, no new harmonics */
  const double gap_peri = eob_ecc_series_eval(series_gap, Pi) + gap0;
  if (series_gap->nharm >= 1) {
    series_gap->a[1] += 0.5*gap_peri;
    gap0     -= 0.5*gap_peri;
  }
  orb[ECCPA_ORB_GAP0]   = gap0;
  orb[ECCPA_ORB_GAP_OK] = 1.0;
}

/**
 * Function: eccpa_cons_state_at_chi
 * ---------------------------------
 *   State at anomaly chi (from periastron), Eqs. (C2)-(C3); written to pa except pa->X.
 *   Uses psi = gap/(dr/dX)^2, finite at turning points and at r_a = 0.
 */
static void eccpa_cons_state_at_chi(PostAdDynamics *pa, int oslot, double chi,
                                    int with_flux, Dynamics *dyn)
{
  const double pphi = pa->cons_orb[oslot][ECCPA_ORB_PPHI], r_a = pa->cons_orb[oslot][ECCPA_ORB_R_A];
  const double gauss2_lo = 0.5 - 0.5/sqrt(3.0), gauss2_hi = 0.5 + 0.5/sqrt(3.0); /* 2-point Gauss on [0,1] */

  pa->r    = pa->cons_orb[oslot][ECCPA_ORB_R_C] - r_a*cos(chi);
  pa->drdX = r_a*sin(chi); /* dr/dchi = dr/dX since X = w + chi at fixed w */
  const double r = pa->r;

  /* psi. At r_a = 0 we use its limit. Elsewhere nodes keep sin(chi) >= sin(pi/N), so we
     don't divide by zero. */
  double psi;
  double H0 = 0.0, Hr0 = 0.0, d2H0_zero = 0.0;
  eob_ecc_ham(r, 0.0, pphi, dyn, &H0, &Hr0, NULL, NULL, NULL, &d2H0_zero, NULL,
              NULL, NULL, NULL, NULL, NULL, NULL);

  if (r_a > 0.0) {
    double gap;
    /* energy conservation above ECCPA_E_DIRECT, gap series below (E - H loses digits there) */
    if (pa->cons_orb[oslot][ECCPA_ORB_E_GEO] > ECCPA_E_DIRECT) {
      gap = pa->cons_orb[oslot][ECCPA_ORB_E] - H0;
    } else {
      if (pa->cons_orb[oslot][ECCPA_ORB_GAP_OK] != 1.0) eccpa_cons_gap_series(pa, oslot, dyn);
      gap = eob_ecc_series_eval(&pa->cons_gap[oslot], chi) + pa->cons_orb[oslot][ECCPA_ORB_GAP0];
    }
    /* Near a turning point both gap and (dr/dX)^2 go to zero, 
    so we switch on sin^2(chi), not on denominator being zero. */
    const double sinchi2 = (pa->drdX*pa->drdX)/(r_a*r_a);
    const double turning_point_tol = 1e-12;   /* sin^2(chi) below which a point is a turning point */
    if (sinchi2 > turning_point_tol && gap > 0.0) {
      psi = gap/(pa->drdX*pa->drdX);
    } else {
      /* At a turning point r_t, gap ~ -H_r(r_t)(r - r_t) and (dr/dX)^2 ~ 2 r_a |r - r_t|, so
         psi -> |H_r(r_t)|/(2 r_a). Also where E - H rounds to zero or below next to one. */
      psi = fabs(Hr0)/(2.0*r_a);
    }
  } else {
    /* at r_a = 0 (circular orbit) psi = H_rr/2 */
    psi = 0.5*pa->cons_orb[oslot][ECCPA_ORB_HRR];
  }
  if (!(psi > 0.0) || !isfinite(psi)) psi = 0.5*pa->cons_orb[oslot][ECCPA_ORB_HRR];

  /* Fixed-point iteration for Wstar (App. C), starting from Phi at prstar = 0, which is
     dH/d(prstar^2) there, half d2H/dprstar2. */
  double Phi = 0.5*d2H0_zero;
  /* dH/d(prstar^2) at prstar = 0 is positive for EOB Hamiltonian.*/
  if (!(Phi > 0.0)) Phi = 1.0;
  double Wstar = sqrt(psi/Phi);
  double move_prev = 0.0;
  const double prstar_direct = 1e-2;   /* |prstar| above which Phi is a difference of H */
  const double wstar_tol = 1e-13;      /* Wstar fixed point tolerance */
  for (int it = 0; it < 6; it++) {
    const double prs_abs = fabs(pa->drdX)*Wstar;
    if (!(prs_abs > 0.0)) break;
    const double prs2 = prs_abs*prs_abs;
    /* Phi of Eq. (C2): finite diff above prstar_direct, 2-pt Gauss below */
    double Phi_new;
    if (prs_abs > prstar_direct) {
      double H_prs;
      eob_ecc_ham(r, prs_abs, pphi, dyn, &H_prs, NULL, NULL, NULL, NULL, NULL, NULL,
                  NULL, NULL, NULL, NULL, NULL, NULL);
      Phi_new = (H_prs - H0)/prs2;
    } else {
      Phi_new = 0.5*(eccpa_cons_dH_dprs2(r, sqrt(gauss2_lo*prs2), pphi, dyn)
                   + eccpa_cons_dH_dprs2(r, sqrt(gauss2_hi*prs2), pphi, dyn));
    }
    if (!(Phi_new > 0.0)) break;
    const double W_new = sqrt(psi/Phi_new);
    const double move  = fabs(W_new - Wstar);
    Wstar = W_new;
    /* Stop on next move we expect, move^2/move_prev (iteration shrinks move by
       about same factor each pass). wstar_tol is accuracy Wstar needs. */
    if (move_prev > 0.0 && move*move < wstar_tol*Wstar*move_prev) break;
    if (move < ECCPA_NEWTON_RTOL*Wstar) break;
    move_prev = move;
  }
  pa->Wstar  = Wstar;
  pa->prstar = pa->drdX*Wstar;

  /* Compute various quantities at current phase-space point */
  double H, dH_dr, dH_dprstar, dH_dpphi, sqrtAbyB, d2H0, Heff, rc, drc, d2rc, A, dA, Heff_orb;
  eob_ecc_ham(r, pa->prstar, pphi, dyn, &H, &dH_dr, &dH_dprstar, &dH_dpphi,
              &sqrtAbyB, &d2H0, &Heff, &rc, &drc, &d2rc, &A, &dA, &Heff_orb);
  pa->H = H;  pa->Heff = Heff;  pa->Heff_orb = Heff_orb;  pa->Hr = dH_dr;
  pa->rc = rc;  pa->drc = drc;  pa->d2rc = d2rc;  pa->A = A;  pa->dA = dA;
  /* dH/d(prstar^2) for dt/dX; at prstar = 0 it is half d2H/dprstar2 */
  const double dH_dprs2 = (fabs(pa->prstar) > 0.0) ? dH_dprstar/(2.0*pa->prstar) : 0.5*d2H0;

  pa->dH_dprs2     = dH_dprs2;
  pa->sqrtAbyB = sqrtAbyB;
  pa->rdot  = sqrtAbyB*dH_dprstar;
  pa->Omg   = dH_dpphi;
  pa->ddotr = -sqrtAbyB*dH_dr*sqrtAbyB*d2H0;
  pa->dt_dX = 1.0/(2.0*sqrtAbyB*pa->Wstar*dH_dprs2);
  if (!isfinite(pa->dt_dX) || pa->dt_dX <= 0.0) pa->dt_dX = 0.0;

  if (!with_flux) {
    pa->Fr = pa->FE = pa->F[ECCPA_C_PPHI] = 0.0;
    return;
  }
  eob_ecc_flux_at(r, pa->prstar, pphi, pa->rdot, pa->Omg, pa->ddotr,
                  H, Heff, sqrtAbyB, dH_dr, dyn, rc, drc, d2rc, A, dA, &pa->F[ECCPA_C_PPHI], &pa->Fr);
  pa->FE = pa->rdot*pa->Fr + pa->Omg*pa->F[ECCPA_C_PPHI];
}

/**
 * Function: eccpa_osculate
 * ------------------------
 *   Rates (Fa, Fb) of (alpha, beta) from Eq. (41) at node j, or at point in pa if j < 0.
 *   Needs dWstar/dr_a and dWstar/dpphi at fixed r, from H = E.
 *
 *   @return  0 on success, 1 if 2x2 system is singular
 */
static int eccpa_osculate(PostAdDynamics *pa, int oslot,
                          double alpha, double beta,
                          int idx_node, double c_ra, double drc_dpphi, double drc_dra,
                          double dE_dra, double dE_dpphi, double *F_alpha, double *F_beta)
{
  /* node j, or point left in pa when j < 0 */
  const double nd_Wstar = (idx_node >= 0) ? pa->node[ECCPA_NODE_WSTAR][idx_node] : pa->Wstar;
  const double nd_drdX = (idx_node >= 0) ? pa->node[ECCPA_NODE_DRDX][idx_node] : pa->drdX;
  const double nd_r = (idx_node >= 0) ? pa->node[ECCPA_NODE_R][idx_node] : pa->r;
  const double nd_dH_dprs2 = (idx_node >= 0) ? pa->node[ECCPA_NODE_DH_DPRS2][idx_node] : pa->dH_dprs2;
  const double nd_Omg = (idx_node >= 0) ? pa->node[ECCPA_NODE_OMG][idx_node] : pa->Omg;
  const double nd_X = (idx_node >= 0) ? pa->node[ECCPA_NODE_X][idx_node] : pa->X;
  const double nd_F_pphi = (idx_node >= 0) ? pa->node[ECCPA_NODE_F + ECCPA_C_PPHI][idx_node] : pa->F[ECCPA_C_PPHI];
  const double nd_sqrtAbyB = (idx_node >= 0) ? pa->node[ECCPA_NODE_SQRTAB][idx_node] : pa->sqrtAbyB;
  const double nd_Fr = (idx_node >= 0) ? pa->node[ECCPA_NODE_FR][idx_node] : pa->Fr;
  const double r_a  = pa->cons_orb[oslot][ECCPA_ORB_R_A];
  const double Ws   = nd_Wstar;
  const double u2   = nd_drdX*nd_drdX;
  const double rcmr = pa->cons_orb[oslot][ECCPA_ORB_R_C] - nd_r;
  double dWs_dpphi = 0.0, dWs_dra = 0.0;
  if (Ws > 0.0 && u2 > 0.0 && nd_dH_dprs2 > 0.0) {
    const double du2_dra = 2.0*r_a - 2.0*rcmr*drc_dra;
    const double du2_dpphi  =         - 2.0*rcmr*drc_dpphi;
    const double den     = 2.0*Ws*u2;
    dWs_dra = (dE_dra/nd_dH_dprs2            - Ws*Ws*du2_dra)/den;
    dWs_dpphi  = ((dE_dpphi - nd_Omg)/nd_dH_dprs2 - Ws*Ws*du2_dpphi)/den;
  }
  /* q is eta of Eq. (42), (dr/dX)(1/r_a)(dWstar/dr_a)/Wstar = sin(chi) (dWstar/dr_a)/Wstar.
     At r_a = 0 it multiplies alpha and beta, which are zero, so we set it to 0. */
  const double sinchi = (r_a > 0.0) ? nd_drdX/r_a : 0.0;
  const double eta = (Ws != 0.0 && r_a > 0.0) ? sinchi*dWs_dra/Ws : 0.0;

  const double cosX = cos(nd_X), sinX = sin(nd_X);
  const double a11 = cosX - c_ra*alpha,  a12 = sinX - c_ra*beta;
  const double a21 = sinX + eta*alpha,     a22 = eta*beta - cosX;
  const double R1  = drc_dpphi*nd_F_pphi;
  const double R2  = (Ws != 0.0)
                   ? (nd_sqrtAbyB*nd_Fr - nd_drdX*dWs_dpphi*nd_F_pphi)/Ws : 0.0;
  const double det   = a11*a22 - a12*a21;
  if (!(fabs(det) > 0.0)) return 1;
  *F_alpha = (R1*a22 - a12*R2)/det;
  *F_beta = (a11*R2 - R1*a21)/det;
  return 0;
}

/**
 * Function: eob_eccpa_cons_sample_nodes
 * -------------------------------------
 *   Sample orbit on N nodes of Eq. (C4) into pa->node, with flux and rates if with_flux.
 *
 *   @param[in,out] pa          : struct
 *   @param[in]     oslot       : slot holding orbit
 *   @param[in]     alpha, beta : eccentricity vector
 *   @param[in]     nnodes      : number of nodes
 *   @param[in]     with_flux   : evaluate flux and rates
 *   @param[in]     dyn         : Dynamics structure
 *   @param[out]    out_dt, out_Omg : if not NULL, only dt/dX and Omega, there
 *   @return  0 on success, -1 on failure
 */
int eob_eccpa_cons_sample_nodes(PostAdDynamics *pa, int oslot, double alpha, double beta,
                                int nnodes, int with_flux, Dynamics *dyn,
                                double *out_dt, double *out_Omg)
{
  if (nnodes < 1 || nnodes > ECCPA_NODES_DIM) return -1;
  const double r_a = pa->cons_orb[oslot][ECCPA_ORB_R_A];
  const double peri   = eccpa_peri_angle(alpha, beta);
  const int rates = with_flux;
  double c_ra = 0.0, drc_dpphi = 0.0, drc_dra = 0.0, dE_dra = 0.0, dE_dpphi = 0.0;
  if (rates) eccpa_cons_dE(pa, oslot, r_a, dyn, &c_ra, &drc_dpphi, &drc_dra, &dE_dra, &dE_dpphi);

  /* H is even in prstar, so node N-1-j (chi -> 2 pi - chi) has the geometry of node j with
     prstar, dr/dX, rdot flipped; only the flux is evaluated there */
  const int half = (nnodes % 2 == 0) ? nnodes/2 : nnodes;
  double mH[ECCPA_NODES_DIM/2], mHeff[ECCPA_NODES_DIM/2], mHr[ECCPA_NODES_DIM/2], mrc[ECCPA_NODES_DIM/2],
         mdrc[ECCPA_NODES_DIM/2], md2rc[ECCPA_NODES_DIM/2], mA[ECCPA_NODES_DIM/2], mdA[ECCPA_NODES_DIM/2],
         mrdot[ECCPA_NODES_DIM/2], mddotr[ECCPA_NODES_DIM/2];
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    const double chi = 2.0*Pi*(idx_node + 0.5)/nnodes;
    if (idx_node >= half) {
      const int idx_mirror = nnodes - 1 - idx_node;
      pa->X = chi + peri;
      if (out_dt) {
        out_dt[idx_node]  = out_dt[idx_mirror];
        out_Omg[idx_node] = out_Omg[idx_mirror];
        continue;
      }
      pa->r = pa->node[ECCPA_NODE_R][idx_mirror];
      pa->drdX = -pa->node[ECCPA_NODE_DRDX][idx_mirror];
      pa->prstar = -pa->node[ECCPA_NODE_PRSTAR][idx_mirror];
      pa->Wstar = pa->node[ECCPA_NODE_WSTAR][idx_mirror];
      pa->dt_dX = pa->node[ECCPA_NODE_DTDX][idx_mirror];
      pa->dH_dprs2 = pa->node[ECCPA_NODE_DH_DPRS2][idx_mirror];
      pa->sqrtAbyB = pa->node[ECCPA_NODE_SQRTAB][idx_mirror];  pa->Omg = pa->node[ECCPA_NODE_OMG][idx_mirror];
      pa->rdot = -mrdot[idx_mirror];
      pa->ddotr = mddotr[idx_mirror];
      pa->H = mH[idx_mirror];
      pa->rc = mrc[idx_mirror];
      pa->A = mA[idx_mirror];
      if (with_flux) {
        /* flux reads f-mode dressing from dyn: set it at this node's r */
        if (EOBPars->use_tidal && EOBPars->use_tidal_fmode_model) {
          fmode_resonance_dressing_factors(pa->r, dyn);
          fmode_resonance_dress_QOH(dyn);
        }
        eob_ecc_flux_at(pa->r, pa->prstar, pa->cons_orb[oslot][ECCPA_ORB_PPHI], pa->rdot, pa->Omg, pa->ddotr,
                        mH[idx_mirror], mHeff[idx_mirror], pa->sqrtAbyB, mHr[idx_mirror], dyn,
                        mrc[idx_mirror], mdrc[idx_mirror], md2rc[idx_mirror], mA[idx_mirror], mdA[idx_mirror],
                        &pa->F[ECCPA_C_PPHI], &pa->Fr);
        pa->FE = pa->rdot*pa->Fr + pa->Omg*pa->F[ECCPA_C_PPHI];
      } else {
        pa->Fr = pa->FE = pa->F[ECCPA_C_PPHI] = 0.0;
      }
    } else {
      eccpa_cons_state_at_chi(pa, oslot, chi, with_flux, dyn);
      pa->X = chi + peri;
      if (half < nnodes) {
        mH[idx_node] = pa->H;  mHeff[idx_node] = pa->Heff;  mHr[idx_node] = pa->Hr;  mrc[idx_node] = pa->rc;  mdrc[idx_node] = pa->drc;
        md2rc[idx_node] = pa->d2rc;
        mA[idx_node] = pa->A;
        mdA[idx_node] = pa->dA;
        mrdot[idx_node] = pa->rdot;
        mddotr[idx_node] = pa->ddotr;
      }
    }
    if (out_dt) {
      /* only dt/dX and Omega are wanted, and pa->node[][] must not be overwritten */
      out_dt[idx_node]  = pa->dt_dX;
      out_Omg[idx_node] = pa->Omg;
      continue;
    }
    pa->node[ECCPA_NODE_X][idx_node]       = pa->X;
    pa->node[ECCPA_NODE_R][idx_node]       = pa->r;
    pa->node[ECCPA_NODE_DRDX][idx_node]    = pa->drdX;
    pa->node[ECCPA_NODE_PRSTAR][idx_node]  = pa->prstar;
    pa->node[ECCPA_NODE_WSTAR][idx_node]   = pa->Wstar;
    pa->node[ECCPA_NODE_DTDX][idx_node]    = pa->dt_dX;
    pa->node[ECCPA_NODE_DH_DPRS2][idx_node]    = pa->dH_dprs2;
    pa->node[ECCPA_NODE_SQRTAB][idx_node]  = pa->sqrtAbyB;
    pa->node[ECCPA_NODE_OMG][idx_node]     = pa->Omg;
    pa->node[ECCPA_NODE_FR][idx_node]      = pa->Fr;
    pa->node[ECCPA_NODE_FE][idx_node]    = pa->FE;
    pa->node[ECCPA_NODE_F + ECCPA_C_PPHI][idx_node]    = pa->F[ECCPA_C_PPHI];
    if (rates && eccpa_osculate(pa, oslot, alpha, beta, idx_node, c_ra, drc_dpphi, drc_dra, dE_dra, dE_dpphi,
                                &pa->node[ECCPA_NODE_F + ECCPA_C_ALPHA][idx_node], &pa->node[ECCPA_NODE_F + ECCPA_C_BETA][idx_node]))
      return -1;
  }
  if (!out_dt) pa->nnodes = nnodes;
  return 0;
}

/**
 * Function: eob_eccpa_cons_sample_point
 * -------------------------------------
 *   Like eob_eccpa_cons_sample_nodes, at one anomaly X, results left in pa.
 *
 *   @param[in,out] pa          : struct
 *   @param[in]     oslot       : slot holding orbit
 *   @param[in]     alpha, beta : eccentricity vector
 *   @param[in]     X           : anomaly
 *   @param[in]     with_flux   : evaluate flux and rates
 *   @param[in]     dyn         : Dynamics structure
 *   @return  0 on success, 1 if eccpa_osculate fails
 */
int eob_eccpa_cons_sample_point(PostAdDynamics *pa, int oslot, double alpha, double beta,
                                double X, int with_flux, Dynamics *dyn)
{
  const double peri = eccpa_peri_angle(alpha, beta);
  eccpa_cons_state_at_chi(pa, oslot, X - peri, with_flux, dyn);
  pa->X = X;
  if (!with_flux) return 0;
  double c_ra, drc_dpphi, drc_dra, dE_dra, dE_dpphi;
  eccpa_cons_dE(pa, oslot, pa->cons_orb[oslot][ECCPA_ORB_R_A], dyn, &c_ra, &drc_dpphi, &drc_dra, &dE_dra, &dE_dpphi);
  return eccpa_osculate(pa, oslot, alpha, beta, -1, c_ra, drc_dpphi, drc_dra, dE_dra, dE_dpphi,
                        &pa->F[ECCPA_C_ALPHA], &pa->F[ECCPA_C_BETA]);
}

static double eccpa_tp_f(double r, void *params)
{
  EccTpPar *tp_par = (EccTpPar *) params;
  double H;
  eob_ecc_ham(r, 0.0, tp_par->pphi, tp_par->dyn, &H, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
  return H - tp_par->E;
}

/**
 * Function: eob_eccpa_cons_turning_points
 * ---------------------------------------
 *   Turning points of orbit (E, pphi), roots of H(r, 0, pphi) = E.
 *
 *   @param[in,out] pa      : orbit written to pa->cons_orb[slot]
 *   @param[in]     E, pphi : constants
 *   @param[in]     rseed   : a radius between turning points
 *   @param[in]     dyn     : Dynamics structure
 *   @param[in]     slot    : orbit slot
 *   @return  0 on success, 1 if no bound orbit
 */
int eob_eccpa_cons_turning_points(PostAdDynamics *pa, double E, double pphi, double rseed,
                                  Dynamics *dyn, int slot)
{
  PROF_START(PROF_ECCPA_ORBIT);
  int status = 0;   /* one exit, so timer is always stopped */
  pa->cons_orb[slot][ECCPA_ORB_FULL] = pa->cons_orb[slot][ECCPA_ORB_GAP_OK] = 0.0;

  EccTpPar par = { pphi, E, dyn };

  /* seed must be strictly between turning points (H < E there). If it sits on a
     turning point, brackets below don't give right roots. */
  double f_seed = eccpa_tp_f(rseed, &par);
  if (!isfinite(f_seed)) { status = 1; goto out; }
  if (f_seed >= -1e-12 * fabs(E)) {
    /* seed is not inside, so use r_circ instead: minimum of H(r, 0, pphi), which is
       between turning points if a bound orbit with this E exists. */
    if (eccpa_cons_circular(pa, pphi, dyn, slot)) {
      status = 1;
      goto out;
    }
    const double r_circ = pa->cons_orb[slot][ECCPA_ORB_R_CIRC];

    /* H at circular radius is minimum: above E means no bound orbit here. */
    if (eccpa_tp_f(r_circ, &par) >= 0.0) {
      status = 1;
      goto out;
    }
    rseed = r_circ;
  }

  /* Bracket two turning points by stepping out from seed for apastron and in for
     periastron, stopping at first radius where H(r, 0, pphi) > E. */
  double rb[2] = { rseed, rseed };   /* outer, inner */
  int ok[2] = { 0, 0 };
  for (int side = 0; side < 2; side++) {
    for (int idx_try = 0; idx_try < 60; idx_try++) {
      if (side == 0) rb[0] *= 1.6;
      else { rb[1] /= 1.6; if (rb[1] < 1.0) break; }
      const double fval = eccpa_tp_f(rb[side], &par);
      if (!isfinite(fval)) break;
      if (fval > 0.0) { ok[side] = 1; break; }
    }
  }
  if (!ok[0] || !ok[1]) { status = 1; goto out; }   /* no outer (unbound) or inner (plunging) turning point */
  const double r_hi = rb[0], r_lo = rb[1];

  gsl_function gsl_fun;
  gsl_fun.function = &eccpa_tp_f;
  gsl_fun.params   = &par;
  gsl_root_fsolver *solver = gsl_root_fsolver_alloc(gsl_root_fsolver_brent);

  double rmax = 0.0, rmin = 0.0;
  for (int side = 0; side < 2; side++) {
    double r_brk_lo = (side == 0) ? rseed : r_lo;
    double r_brk_hi = (side == 0) ? r_hi  : rseed;
    if (gsl_root_fsolver_set(solver, &gsl_fun, r_brk_lo, r_brk_hi) != GSL_SUCCESS) {
      gsl_root_fsolver_free(solver);
      status = 1;
      goto out;
    }
    int gsl_status = GSL_CONTINUE;
    for (int it = 0; it < 100 && gsl_status == GSL_CONTINUE; it++) {
      if (gsl_root_fsolver_iterate(solver) != GSL_SUCCESS) break;
      r_brk_lo = gsl_root_fsolver_x_lower(solver);
      r_brk_hi = gsl_root_fsolver_x_upper(solver);
      gsl_status = gsl_root_test_interval(r_brk_lo, r_brk_hi, 0.0, 1e-13);
    }
    const double root = gsl_root_fsolver_root(solver);
    if (side == 0) rmax = root;
    else           rmin = root;
  }
  gsl_root_fsolver_free(solver);

  if (!(rmax > rmin)) { status = 1; goto out; }

  /* Newton steps on H - E: Brent's 1e-13 -> roundoff */
  for (int side = 0; side < 2; side++) {
    double *root = (side == 0) ? &rmax : &rmin;
    for (int it = 0; it < 3; it++) {
      double H, dH_dr;
      eob_ecc_ham(*root, 0.0, pphi, dyn, &H, &dH_dr, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
      if (dH_dr == 0.0 || !isfinite(dH_dr)) break;
      const double step = (H - E) / dH_dr;
      if (!isfinite(step)) break;
      *root -= step;
      if (fabs(step) < 1e-15 * fabs(*root)) break;
    }
  }
  if (!(rmax > rmin)) { status = 1; goto out; }

  pa->cons_orb[slot][ECCPA_ORB_E]     = E;
  pa->cons_orb[slot][ECCPA_ORB_PPHI]  = pphi;
  pa->cons_orb[slot][ECCPA_ORB_R_C]   = 0.5 * (rmax + rmin);
  pa->cons_orb[slot][ECCPA_ORB_R_A]   = 0.5 * (rmax - rmin);
  pa->cons_orb[slot][ECCPA_ORB_E_GEO] = pa->cons_orb[slot][ECCPA_ORB_R_A] / pa->cons_orb[slot][ECCPA_ORB_R_C];

out:
  PROF_STOP(PROF_ECCPA_ORBIT);
  return status;
}

/** Averaged rates and maps M_theta (T and -V); coefficients stored divided by r_a^m */

/**
 * Function: eccpa_kappa
 * ---------------------
 *   kappa_m of dt/dX, Eq. (C6). Below ECCPA_PROBE_RA r_c taken on probe orbit.
 *
 *   @return  0 on success, 1 if probe orbit could not be built
 */
static int eccpa_kappa(PostAdDynamics *pa, int oslot, const double *base,
                       int nnodes, Dynamics *dyn,
                       double *kappa_re, double *kappa_im)
{
  const double probe = ECCPA_PROBE_RA*pa->cons_orb[oslot][ECCPA_ORB_R_C];
  const double r_a_use = (pa->cons_orb[oslot][ECCPA_ORB_R_A] > probe) ? pa->cons_orb[oslot][ECCPA_ORB_R_A] : probe;

  const double *src;
  double probe_dtdX[ECCPA_NODES_DIM], probe_Omg[ECCPA_NODES_DIM];
  if (r_a_use == pa->cons_orb[oslot][ECCPA_ORB_R_A]) {
    /* dt/dX depends only on chi, so caller's nodes will do, whatever their w */
    src = base;
  } else {
    /* probe orbit, in aux slot; no flux */
    if (eob_eccpa_cons_orbit(pa, pa->cons_orb[oslot][ECCPA_ORB_PPHI], r_a_use, dyn, ECCPA_ORB_AUX)) return 1;
    if (eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_AUX, r_a_use, 0.0, nnodes, 0, dyn,
                                    probe_dtdX, probe_Omg) < 0) return 1;
    src = probe_dtdX;
  }

  EccSeries series;
  eob_ecc_series_fit(src, nnodes, &series);

  /* eob_ecc_series_fit returns real series f = a_0 + sum_m (a_m cos + b_m sin), whose
     complex coefficient of exp(i m chi) is (a_m - i b_m)/2 for m >= 1. */
  double r_a_pow = 1.0;
  kappa_re[0] = series.a[0];
  kappa_im[0] = 0.0;
  for (int idx_harm = 1; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
    r_a_pow *= r_a_use;
    if (idx_harm > series.nharm) {
      kappa_re[idx_harm] = kappa_im[idx_harm] = 0.0;
      continue;
    }
    kappa_re[idx_harm] =  0.5*series.a[idx_harm]/r_a_pow;
    kappa_im[idx_harm] = -0.5*series.b[idx_harm]/r_a_pow;
  }
  return 0;
}

/** Powers r_a^0 to r_a^M, to multiply harmonic m by r_a^m. */
static void eccpa_rapow(double *rap, int nharm, double r_a)
{
  rap[0] = 1.0;
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) rap[idx_harm] = rap[idx_harm-1]*r_a;
}

/** c[m] = cos(m chi), s[m] = sin(m chi) for m = 0..nharm, by angle-addition recurrence: two
 *  library calls instead of 2M. drift over M steps is a few epsilon. */
static void eccpa_trig(double chi, int nharm, double *cosm, double *sinm)
{
  const double c1 = cos(chi), s1 = sin(chi);
  cosm[0] = 1.0; sinm[0] = 0.0;
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) {
    cosm[idx_harm] = cosm[idx_harm-1]*c1 - sinm[idx_harm-1]*s1;
    sinm[idx_harm] = sinm[idx_harm-1]*c1 + cosm[idx_harm-1]*s1;
  }
}

/** sum_m r_a^m Re[kappa_m exp(i m chi)], and its chi derivative if dsum != NULL */
static double eccpa_ksum(const double *kappa_re, const double *kappa_im, int nharm,
                         double r_a, double chi, double *dsum)
{
  double sum = 0.0, dsum_acc = 0.0, r_a_pow = 1.0, cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
  eccpa_trig(chi, nharm, cosm, sinm);
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) {
    r_a_pow *= r_a;
    sum += r_a_pow*(kappa_re[idx_harm]*cosm[idx_harm] - kappa_im[idx_harm]*sinm[idx_harm]);
    if (dsum) dsum_acc += r_a_pow*idx_harm*(-kappa_re[idx_harm]*sinm[idx_harm] - kappa_im[idx_harm]*cosm[idx_harm]);
  }
  if (dsum) *dsum = dsum_acc;
  return sum;
}

/** <zdot>, Eq. (C6), from node rates Fa, Fb and kappa_m of dt/dX */
static void eccpa_convolve(const double *F_alpha, const double *F_beta, const double *X, int nnodes,
                           const double *kappa_re, const double *kappa_im,
                           double alpha, double beta, double n_rad,
                           double *Fbar_alpha, double *Fbar_beta)
{
  const double r_a = sqrt(alpha*alpha + beta*beta);
  double Cre[ECCPA_NODES_DIM], Cim[ECCPA_NODES_DIM];
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    const double cosX = cos(X[idx_node]), sinX = sin(X[idx_node]);
    Cre[idx_node] =  F_alpha[idx_node]*cosX + F_beta[idx_node]*sinX;
    Cim[idx_node] = -F_alpha[idx_node]*sinX + F_beta[idx_node]*cosX;
  }
  EccSeries Cs_re, Cs_im;
  eob_ecc_series_fit(Cre, nnodes, &Cs_re);
  eob_ecc_series_fit(Cim, nnodes, &Cs_im);

  /* r_a^m for hat tau_m = kappa_|m| r_a^|m| */
  double rap[ECCPA_HARMONICS_MAX+2];
  eccpa_rapow(rap, ECCPA_HARMONICS_MAX+1, r_a);

  /* hat C_m, m in [-M, M], from two real fits */
  double totr = 0.0, toti = 0.0;
  for (int idx_harm = -ECCPA_HARMONICS_MAX; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
    const int abs_idx_harm = (idx_harm < 0) ? -idx_harm : idx_harm;
    if (abs_idx_harm > Cs_re.nharm) continue;
    double cr, ci;
    if (idx_harm == 0) {
      cr = Cs_re.a[0];
      ci = Cs_im.a[0];
    }
    else if (idx_harm > 0)  { cr = 0.5*(Cs_re.a[abs_idx_harm] + Cs_im.b[abs_idx_harm]);
                       ci = 0.5*(Cs_im.a[abs_idx_harm] - Cs_re.b[abs_idx_harm]); }
    else             { cr = 0.5*(Cs_re.a[abs_idx_harm] - Cs_im.b[abs_idx_harm]);
                       ci = 0.5*(Cs_im.a[abs_idx_harm] + Cs_re.b[abs_idx_harm]); }

    /* kappa at harmonic -(1 + m); dt/dX is real, so a negative harmonic is conjugate */
    const int kharm = -(1 + idx_harm);
    const int abs_kharm = (kharm < 0) ? -kharm : kharm;
    if (abs_kharm > ECCPA_HARMONICS_MAX) continue;
    const double wr = kappa_re[abs_kharm];
    const double wi = (kharm >= 0) ? kappa_im[abs_kharm] : -kappa_im[abs_kharm];

    /* r_a^(|1 + m| - 1), because one r_a of hat tau goes into z below. At m = -1 this is 1/r_a,
       which is fine because hat C_{-1} = O(r_a). */
    double fac;
    if (idx_harm == -1) {
      if (!(r_a > 0.0)) continue;
      fac = 1.0/r_a;
    } else {
      fac = rap[abs_kharm - 1];
    }
    totr += (cr*wr - ci*wi)*fac;
    toti += (cr*wi + ci*wr)*fac;
  }
  /* n r_a exp(i w) = n z times sum */
  *Fbar_alpha = n_rad*(alpha*totr - beta*toti);
  *Fbar_beta  = n_rad*(alpha*toti + beta*totr);
}

/**
 * Function: eob_eccpa_rates
 * -------------------------
 *   First-order averaged rates Fbar^(1) of (pphi, alpha, beta) and E, Eq. (B1), with n, k, omega
 *   and adiabaticity, Eq. (C8). z average is convolution of Eq. (C6).
 *
 *   @param[in]     pphi, alpha, beta : state
 *   @param[in]     nnodes_min : at least this many nodes; 0 = eccpa_nnodes
 *   @param[in]     dyn  : Dynamics structure
 *   @param[in,out] pa   : struct
 *   @return  0 on success
 */
int eob_eccpa_rates(PostAdDynamics *pa, double pphi, double alpha, double beta, int nnodes_min,
                    Dynamics *dyn)
{
  pa->FbarE = pa->Fbar[ECCPA_C_PPHI] = pa->Fbar[ECCPA_C_ALPHA] = pa->Fbar[ECCPA_C_BETA] = 0.0;
  pa->dc_dpphi[ECCPA_C_ALPHA] = pa->dc_dpphi[ECCPA_C_BETA] = pa->adiab = 0.0;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->omega[idx_th] = 0.0;
  pa->P_r = 0.0;
  const double r_a = sqrt(alpha*alpha + beta*beta);
  if (eob_eccpa_cons_orbit(pa, pphi, r_a, dyn, ECCPA_ORB_CUR)) return 1;
  int nnodes = eccpa_nnodes(pa, pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO], 0);
  if (nnodes_min > nnodes) nnodes = (nnodes_min > ECCPA_NODES_DIM) ? ECCPA_NODES_DIM : nnodes_min;
  pa->nnodes = nnodes;

  /* Sample orbit on N nodes, with flux and three F_mu. This is only flux
     evaluation here, and everything below reuses node values. */
  if (eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_CUR, alpha, beta, nnodes, 1, dyn, NULL, NULL) < 0) {
    return 1;
  }

  /* sums of Eq. (C4) for P_r, azimuth advance, F_E and F_pphi */
  const double node_spacing = 2.0*Pi/nnodes;
  double P_r = 0.0, dphi = 0.0, sum_FE = 0.0, sum_F_pphi = 0.0;

  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    const double dt = pa->node[ECCPA_NODE_DTDX][idx_node]*node_spacing;
    P_r  += dt;
    // sum to avg at end
    dphi += pa->node[ECCPA_NODE_OMG][idx_node]*dt;
    sum_FE += pa->node[ECCPA_NODE_FE][idx_node]*dt;
    sum_F_pphi += pa->node[ECCPA_NODE_F + ECCPA_C_PPHI][idx_node]*dt;
  }

  if (!(P_r > 0.0)) {
    return 1;
  }
  pa->P_r  = P_r;
  pa->omega[ECCPA_TH_LAMBDA_MEAN]    = 2.0*Pi/P_r;
  const double k_prec = dphi/(2.0*Pi) - 1.0;   /* periastron advance */
  pa->omega[ECCPA_TH_AZIMUTH]  = (1.0 + k_prec)*pa->omega[ECCPA_TH_LAMBDA_MEAN];
  pa->FbarE = sum_FE/P_r;
  pa->Fbar[ECCPA_C_PPHI] = sum_F_pphi/P_r;

  /* convolution. C and dt/dX are on same nodes, so both fits give harmonics in chi, and
     exp(i w) is put back once at end. */
  if (eccpa_kappa(pa, ECCPA_ORB_CUR, pa->node[ECCPA_NODE_DTDX], nnodes, dyn, pa->kappa_re, pa->kappa_im)) {
    return 1;
  }
  eccpa_convolve(pa->node[ECCPA_NODE_F + ECCPA_C_ALPHA], pa->node[ECCPA_NODE_F + ECCPA_C_BETA], pa->node[ECCPA_NODE_X], nnodes, pa->kappa_re, pa->kappa_im,
                 alpha, beta, pa->omega[ECCPA_TH_LAMBDA_MEAN], &pa->Fbar[ECCPA_C_ALPHA], &pa->Fbar[ECCPA_C_BETA]);
  pa->dc_dpphi[ECCPA_C_ALPHA] = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_ALPHA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;
  pa->dc_dpphi[ECCPA_C_BETA] = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_BETA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;

  const double Ebind = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E] - 1.0/EOBPars->nu;
  pa->adiab = fabs(pa->FbarE)*P_r/fabs(Ebind);
  return 0;
}

/**
 * Function: eccpa_mean_freqs
 * --------------------------
 *   n = 2 pi/P_r and omega = <Omega> from dt/dX and Omega on N nodes
 *   (2 pi of n cancels against node spacing 2 pi/N).
 *
 *   @param[in]  dt, Omg : dt/dX and Omega on nodes
 *   @param[in]  nnodes  : number of nodes
 *   @param[out] n_rad, omg : radial and azimuthal mean frequencies
 *   @return  0 on success, 1 if P_r is not positive
 */
static int eccpa_mean_freqs(const double *dt, const double *Omg, int nnodes,
                            double *n_rad, double *omg)
{
  double sum_f = 0.0, sum_Of = 0.0;
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    sum_f  += dt[idx_node];
    sum_Of += Omg[idx_node]*dt[idx_node];
  }
  if (!(sum_f > 0.0)) return 1;
  *n_rad   = (double) nnodes/sum_f;
  *omg = sum_Of/sum_f;
  return 0;
}

/**
 * Function: eccpa_cons_map_coefs
 * -------------------------------
 *   omega[th] and kappa_m of M_theta = T, -V, Eq. (44), from dT/dX = n dt/dX - 1 and
 *   dV/dX = (Omega - omega) dt/dX. Probe orbit below ECCPA_PROBE_RA.
 *
 *   @param[in]  base_dt, base_Omg : dt/dX and Omega on N nodes
 *   @param[out] map_coefs         : omega[th] and kappa_m
 *   @return  0 on success
 */
static int eccpa_cons_map_coefs(PostAdDynamics *pa, int oslot,
                                const double *base_dt, const double *base_Omg, int nnodes, Dynamics *dyn,
                                EccMapCoefs *map_coefs)
{
  memset(map_coefs, 0, sizeof *map_coefs);

  /* n and omega always from this orbit, never from probe, which would be off by
     O(ECCPA_PROBE_RA^2) */
  if (eccpa_mean_freqs(base_dt, base_Omg, nnodes, &map_coefs->omega[ECCPA_TH_LAMBDA_MEAN],
                       &map_coefs->omega[ECCPA_TH_AZIMUTH])) return 1;

  const double probe  = ECCPA_PROBE_RA*pa->cons_orb[oslot][ECCPA_ORB_R_C];
  const double r_a_use = (pa->cons_orb[oslot][ECCPA_ORB_R_A] > probe) ? pa->cons_orb[oslot][ECCPA_ORB_R_A] : probe;

  double intg_T[ECCPA_NODES_DIM], intg_V[ECCPA_NODES_DIM];
  double probe_dtdX[ECCPA_NODES_DIM], probe_Omg[ECCPA_NODES_DIM];
  const double *nd_dt = base_dt, *nd_Omg = base_Omg;
  /* integrands use n and omega of orbit they are sampled on (probe, if used) */
  double n_h = map_coefs->omega[ECCPA_TH_LAMBDA_MEAN], omg_h = map_coefs->omega[ECCPA_TH_AZIMUTH];
  if (r_a_use != pa->cons_orb[oslot][ECCPA_ORB_R_A]) {
    if (eob_eccpa_cons_orbit(pa, pa->cons_orb[oslot][ECCPA_ORB_PPHI], r_a_use, dyn, ECCPA_ORB_AUX)) return 1;
    if (eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_AUX, r_a_use, 0.0, nnodes, 0, dyn,
                                    probe_dtdX, probe_Omg) < 0) {
      return 1;
    }
    nd_dt = probe_dtdX; nd_Omg = probe_Omg;
    if (eccpa_mean_freqs(nd_dt, nd_Omg, nnodes, &n_h, &omg_h)) return 1;
  }

  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    intg_T[idx_node] = n_h*nd_dt[idx_node] - 1.0;
    intg_V[idx_node] = (nd_Omg[idx_node] - omg_h)*nd_dt[idx_node];
  }

  EccSeries series_T, series_V;
  eob_ecc_series_fit(intg_T, nnodes, &series_T);
  eob_ecc_series_fit(intg_V, nnodes, &series_V);
  map_coefs->nharm = (series_T.nharm > ECCPA_HARMONICS_MAX) ? ECCPA_HARMONICS_MAX : series_T.nharm;

  /* harmonic m divided by i m: (-b_m, -a_m)/m, times 1/r_a^m */
  double r_a_pow = 1.0;
  for (int idx_harm = 1; idx_harm <= map_coefs->nharm; idx_harm++) {
    r_a_pow *= r_a_use;
    const double m_r_a_pow = idx_harm*r_a_pow;
    map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][0][idx_harm] = -series_T.b[idx_harm]/m_r_a_pow;
    map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][1][idx_harm] = -series_T.a[idx_harm]/m_r_a_pow;
    /* M_lambda = -V, so opposite sign */
    map_coefs->kappa[ECCPA_TH_AZIMUTH][0][idx_harm] = series_V.b[idx_harm]/m_r_a_pow;
    map_coefs->kappa[ECCPA_TH_AZIMUTH][1][idx_harm] = series_V.a[idx_harm]/m_r_a_pow;
  }
  return 0;
}


/**
 * Function: eccpa_cons_map_coefs_of_orbit
 * ---------------------------------------
 *   eccpa_cons_map_coefs on orbit (pphi, r_a) with periastron along (alpha, beta).
 *
 *   @param[in,out] pa          : orbit left in oslot
 *   @param[in]     pphi, r_a      : orbit
 *   @param[in]     alpha, beta : z, for periastron direction
 *   @param[in]     oslot, nnodes : orbit slot, number of nodes
 *   @param[in]     dyn         : Dynamics structure
 *   @param[out]    map_coefs   : map coefficients
 *   @return  0 on success, 1 on failure
 */
static int eccpa_cons_map_coefs_of_orbit(PostAdDynamics *pa, double pphi, double r_a, double alpha, double beta,
                                         int oslot, int nnodes, Dynamics *dyn, EccMapCoefs *map_coefs)
{
  double dtdX[ECCPA_NODES_DIM], Omg[ECCPA_NODES_DIM];
  if (eob_eccpa_cons_orbit(pa, pphi, r_a, dyn, oslot)) return 1;
  if (eob_eccpa_cons_sample_nodes(pa, oslot, alpha, beta, nnodes, 0, dyn, dtdX, Omg) < 0) return 1;
  return eccpa_cons_map_coefs(pa, oslot, dtdX, Omg, nnodes, dyn, map_coefs);
}

/** change of U = alpha^2 + beta^2 for a change (dalpha, dbeta) of z: 2 (alpha dalpha + beta dbeta). */
static double eccpa_dra2(double alpha, double beta, double dalpha, double dbeta)
{
  return 2.0*(alpha*dalpha + beta*dbeta);
}

/** change of a quantity f(pphi, U) for a change (dpphi, dalpha, dbeta) of elements. 
 *  Used for frequencies, omega_,mu c~_mu in Eq. (B5). */
static double eccpa_dfreq(double f_pphi, double f_ra2, double alpha, double beta,
                          double dpphi, double dalpha, double dbeta)
{
  return f_pphi*dpphi + f_ra2*eccpa_dra2(alpha, beta, dalpha, dbeta);
}

/**
 * Function: eccpa_phase_forcing
 * -----------------------------
 *   F_theta = M_theta,mu F_mu at one point (App. A). kappa_m derivatives are one-sided
 *   differences against map_coefs_pphi_nbr, map_coefs_ra2_nbr; conj(z)^m is differentiated exactly.
 *   If ct_pphi != NULL, also M_Lambda,mu c~(1)_mu into M_ct_out.
 */
static void eccpa_phase_forcing(const EccMapCoefs *map_coefs, const EccMapCoefs *map_coefs_pphi_nbr,
                                const EccMapCoefs *map_coefs_ra2_nbr, double h_pphi, double dra2, double r_a,
                                double chi, double X, double alpha, double beta,
                                double F_pphi, double F_alpha, double F_beta,
                                const double *ct_pphi, double cta, double ctb,
                                double *F_th_out, double *M_ct_out)
{
  const int nharm = map_coefs->nharm;
  double rap[ECCPA_HARMONICS_MAX+2];
  eccpa_rapow(rap, ECCPA_HARMONICS_MAX+1, r_a);
  /* map_coefs_ra2_nbr is a difference in U, so it is multiplied by rate of U,
     ra2_dot = 2 (alpha Fa + beta Fb), or by change of U along c~(1) */
  const double ra2_dot = eccpa_dra2(alpha, beta, F_alpha, F_beta);
  const double dU_ct = ct_pphi ? eccpa_dra2(alpha, beta, cta, ctb) : 0.0;
  double F_th[ECCPA_TH_N] = { 0.0, 0.0 }, M_ct = 0.0;
  const double cX = cos(X), sX = sin(X);
  double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
  eccpa_trig(chi, nharm, cosm, sinm);
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) {
    /* conj(z)^m exp(i m X) = r_a^m exp(i m chi) = Pr + i Pi_, and
       conj(z)^(m-1) exp(i m X) = r_a^(m-1) exp(i (m-1) chi) exp(i X) = qr + i qi */
    const double Pr = rap[idx_harm]*cosm[idx_harm],  Pi_ = rap[idx_harm]*sinm[idx_harm];
    const double qr = rap[idx_harm-1]*(cosm[idx_harm-1]*cX - sinm[idx_harm-1]*sX);
    const double qi = rap[idx_harm-1]*(cosm[idx_harm-1]*sX + sinm[idx_harm-1]*cX);
    /* conj(zdot) = Fa - i Fb, and Re[ (gr + i gi)(qr + i qi)(Fa - i Fb) ] = gr ur - gi ui */
    const double ur = qr*F_alpha + qi*F_beta, ui = qi*F_alpha - qr*F_beta;

    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      const double *kap_re = map_coefs->kappa[idx_th][0], *kap_im = map_coefs->kappa[idx_th][1];
      /* first part: change of kappa_m, by finite differences */
      const double kr = (map_coefs_pphi_nbr->kappa[idx_th][0][idx_harm] - kap_re[idx_harm])/h_pphi*F_pphi
                      + (map_coefs_ra2_nbr->kappa[idx_th][0][idx_harm] - kap_re[idx_harm])/dra2*ra2_dot;
      const double ki = (map_coefs_pphi_nbr->kappa[idx_th][1][idx_harm] - kap_im[idx_harm])/h_pphi*F_pphi
                      + (map_coefs_ra2_nbr->kappa[idx_th][1][idx_harm] - kap_im[idx_harm])/dra2*ra2_dot;
      F_th[idx_th] += kr*Pr - ki*Pi_;
      /* second part: change of conj(z)^m, m conj(z)^(m-1) conj(zdot) */
      const double gr = kap_re[idx_harm]*idx_harm, gi = kap_im[idx_harm]*idx_harm;
      F_th[idx_th] += gr*ur - gi*ui;
    }

    if (ct_pphi) {
      const double *kap_re = map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][0], *kap_im = map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][1];
      const double kr = (map_coefs_pphi_nbr->kappa[ECCPA_TH_LAMBDA_MEAN][0][idx_harm] - kap_re[idx_harm])/h_pphi*(*ct_pphi)
                      + (map_coefs_ra2_nbr->kappa[ECCPA_TH_LAMBDA_MEAN][0][idx_harm] - kap_re[idx_harm])/dra2*dU_ct;
      const double ki = (map_coefs_pphi_nbr->kappa[ECCPA_TH_LAMBDA_MEAN][1][idx_harm] - kap_im[idx_harm])/h_pphi*(*ct_pphi)
                      + (map_coefs_ra2_nbr->kappa[ECCPA_TH_LAMBDA_MEAN][1][idx_harm] - kap_im[idx_harm])/dra2*dU_ct;
      const double gr = kap_re[idx_harm]*idx_harm, gi = kap_im[idx_harm]*idx_harm;
      const double uYr = qr*cta + qi*ctb;
      const double uYi = qi*cta - qr*ctb;
      M_ct += kr*Pr - ki*Pi_ + gr*uYr - gi*uYi;
    }
  }
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) F_th_out[idx_th] = F_th[idx_th];
  if (M_ct_out) *M_ct_out = M_ct;
}

/** T and dT/dX at anomaly chi, for an orbit of width r_a. */
static void eccpa_Tmap(const EccMapCoefs *map_coefs, double r_a, double chi, double *T, double *dT)
{
  *T = eccpa_ksum(map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][0], map_coefs->kappa[ECCPA_TH_LAMBDA_MEAN][1], map_coefs->nharm,
                  r_a, chi, dT);
}

/** X with X + T(X) = Lambda: Newton from X0, bisection on [Lambda - pi, Lambda + pi] if it doesn't settle */
static double eccpa_X_of_Lam(const EccMapCoefs *map_coefs, double r_a, double peri,
                             double Lam, double X0)
{
  double X = X0, step = 1.0;
  for (int it = 0; it < 8; it++) {
    double T, dT;
    eccpa_Tmap(map_coefs, r_a, X - peri, &T, &dT);
    const double dLam_dX = 1.0 + dT;
    if (!(fabs(dLam_dX) > 0.0)) break;
    step = (X + T - Lam)/dLam_dX;
    X -= step;
    if (fabs(step) < 1e-14) break;
  }
  if (fabs(step) < 1e-10*(1.0 + fabs(X))) return X;
  double lo = Lam - Pi, hi = Lam + Pi;
  for (int it = 0; it < 64; it++) {
    double T;
    X = 0.5*(lo + hi);
    eccpa_Tmap(map_coefs, r_a, X - peri, &T, NULL);
    if (X + T > Lam) hi = X; else lo = X;
  }
  return X;
}

/** Primitive of Eq. (C7) on nodes, with zero time average */
static void eccpa_osc_primitive(const double *src, const double *dtdX, int nnodes, double P_r, double *out)
{
  double src_dtdX[ECCPA_NODES_DIM];
  for (int idx_node = 0; idx_node < nnodes; idx_node++) src_dtdX[idx_node] = src[idx_node]*dtdX[idx_node];
  EccSeries qs, Gs;
  eob_ecc_series_fit(src_dtdX, nnodes, &qs);
  eob_ecc_series_prim(&qs, &Gs);
  const double node_spacing = 2.0*Pi/nnodes;
  double tav = 0.0;
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    out[idx_node] = eob_ecc_series_eval(&Gs, 2.0*Pi*(idx_node + 0.5)/nnodes);
    tav += out[idx_node]*dtdX[idx_node]*node_spacing;
  }
  tav /= P_r;
  for (int idx_node = 0; idx_node < nnodes; idx_node++) out[idx_node] -= tav;
}

/** Rotate z parts by -w, i.e. measure them from periastron (smooth along evolution) */
static void eccpa_to_peri(const double *z_alpha, const double *z_beta, int nnodes,
                          double alpha, double beta, double *z_re, double *z_im)
{
  const double peri  = eccpa_peri_angle(alpha, beta);
  const double cw = cos(peri), sw = sin(peri);
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    z_re[idx_node] =  z_alpha[idx_node]*cw + z_beta[idx_node]*sw;
    z_im[idx_node] = -z_alpha[idx_node]*sw + z_beta[idx_node]*cw;
  }
}

/** Inverse of eccpa_to_peri for one value; cw, sw = cos w, sin w */
static void eccpa_from_peri(double z_re, double z_im, double cw, double sw, double *z_alpha, double *z_beta)
{
  *z_alpha = z_re*cw - z_im*sw;
  *z_beta = z_re*sw + z_im*cw;
}

/** Lagrange weights at X on m points x[i0 .. i0+m-1] */
static void eccpa_lagrange(const double *xs, int idx_start, int npts, double X, double *wgt)
{
  for (int idx_st = 0; idx_st < npts; idx_st++) {
    double wgt_a = 1.0;
    for (int idx_st2 = 0; idx_st2 < npts; idx_st2++)
      if (idx_st2 != idx_st) wgt_a *= (X - xs[idx_start+idx_st2])/(xs[idx_start+idx_st] - xs[idx_start+idx_st2]);
    wgt[idx_st] = wgt_a;
  }
}

/** a[0] + sum_m a[m] cos(m chi) + b[m] sin(m chi), up to M. For maps, which are stored
 *  divided by r_a^m, use eccpa_ksum. */
static double eccpa_csum(const double *coef_cos, const double *coef_sin, int nharm, double chi)
{
  double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1], val = coef_cos[0];
  eccpa_trig(chi, nharm, cosm, sinm);
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) val += coef_cos[idx_harm]*cosm[idx_harm] + coef_sin[idx_harm]*sinm[idx_harm];
  return val;
}

/** first-order oscillating parts at anomaly chi, from their Fourier coefficients in pa->osc1_coef
 *  (z parts measured from periastron, see eccpa_to_peri). */
static void eccpa_osc1_at(const PostAdDynamics *pa, double chi, double *osc1)
{
  double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
  eccpa_trig(chi, ECCPA_HARMONICS_MAX, cosm, sinm);
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) {
    osc1[idx_osc] = pa->osc1_coef[idx_osc].a[0];
    for (int idx_harm = 1; idx_harm <= pa->osc1_coef[idx_osc].nharm; idx_harm++)
      osc1[idx_osc] += pa->osc1_coef[idx_osc].a[idx_harm]*cosm[idx_harm] + pa->osc1_coef[idx_osc].b[idx_harm]*sinm[idx_harm];
  }
}

/**
 * Function: eccpa_osc_coefs
 * -------------------------
 *   Fourier coefficients in chi of one oscillating-part component from its node values,
 *   up to ECCPA_HARMONICS_MAX.
 *
 *   @param[in]  vals : values on nodes
 *   @param[in]  nnodes : number of nodes
 *   @param[out] coef_cos, coef_sin : cos and sin coefficients
 *   @return  harmonics kept
 */
static int eccpa_osc_coefs(const double *vals, int nnodes, double *coef_cos, double *coef_sin)
{
  EccSeries series;
  eob_ecc_series_fit(vals, nnodes, &series);
  for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
    coef_cos[idx_harm] = (idx_harm <= series.nharm) ? series.a[idx_harm] : 0.0;
    coef_sin[idx_harm] = (idx_harm <= series.nharm) ? series.b[idx_harm] : 0.0;
  }
  return (series.nharm > ECCPA_HARMONICS_MAX) ? ECCPA_HARMONICS_MAX : series.nharm;
}

/** eccpa_osc_coefs of one quantity on nodes, written to checkpoint k of corr. */
static void eccpa_osc_coefs_to_corr(const double *vals, int nnodes,
                                    double corr[2][ECCPA_HARMONICS_MAX+1][ECCPA_CKPT_MAX], int idx_ckpt)
{
  double coef_cos[ECCPA_HARMONICS_MAX+1], coef_sin[ECCPA_HARMONICS_MAX+1];
  eccpa_osc_coefs(vals, nnodes, coef_cos, coef_sin);
  for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
    corr[0][idx_harm][idx_ckpt] = coef_cos[idx_harm];
    corr[1][idx_harm][idx_ckpt] = coef_sin[idx_harm];
  }
}

/** One component of a higher-order oscillating part, from its values on N nodes, at
 *  anomaly chi. */
static double eccpa_osc2_col(const double *col, int nnodes, double chi)
{
  double coef_cos[ECCPA_HARMONICS_MAX+1], coef_sin[ECCPA_HARMONICS_MAX+1];
  eccpa_osc_coefs(col, nnodes, coef_cos, coef_sin);
  return eccpa_csum(coef_cos, coef_sin, ECCPA_HARMONICS_MAX, chi);
}

/**
 * Function: eob_eccpa_osc1
 * ------------------------
 *   First-order oscillating parts c~(1) and theta~(1), Eqs. (C7), (B2), and averaged angle
 *   rates Fbar^(1)_theta, Eq. (B1), on mean orbit. Fourier coefficients into pa->osc1_coef.
 *   Also leaves in pa map_coefs (and U neighbour), domega_dpphi/dU, F_th and M_ctilde1.
 *
 *   @param[in]     pphi, alpha, beta : state
 *   @param[in]     nnodes_fix : node count to use; 0 = from eccentricity
 *   @param[in]     dyn   : Dynamics structure
 *   @param[in,out] pa    : struct
 *   @return  0 on success
 */
int eob_eccpa_osc1(PostAdDynamics *pa, double pphi, double alpha, double beta, int nnodes_fix,
                   Dynamics *dyn)
{
  memset(pa->ctilde1, 0, sizeof pa->ctilde1);
  memset(pa->thtilde1,  0, sizeof pa->thtilde1);
  memset(pa->M_ctilde1,   0, sizeof pa->M_ctilde1);
  memset(pa->osc1_coef, 0, sizeof pa->osc1_coef);
  memset(&pa->map_coefs, 0, sizeof pa->map_coefs);
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->Fbar_th[idx_th] = 0.0;
  pa->osc1_nnodes = 0;
  const double r_a = sqrt(alpha*alpha + beta*beta);
  if (eob_eccpa_cons_orbit(pa, pphi, r_a, dyn, ECCPA_ORB_CUR)) return 1;

  /* Nodes for oscillating parts (see eccpa_nnodes). This is only a request, since
     eob_eccpa_rates may raise it; N below is what was used. */
  const int nnodes_osc = (nnodes_fix > 0) ? nnodes_fix : eccpa_nnodes(pa, pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO], 1);
  if (eob_eccpa_rates(pa, pphi, alpha, beta, nnodes_osc, dyn)) return 1;
  const int nnodes = pa->nnodes;
  pa->osc1_nnodes = nnodes;

  const double node_spacing   = 2.0*Pi/nnodes;
  const double P_r = pa->P_r;

  /* c~(1), primitive of F_mu - Fbar_mu */
  for (int mu = 0; mu < ECCPA_C_N; mu++) {
    double src_dtdX[ECCPA_NODES_DIM];
    for (int idx_node = 0; idx_node < nnodes; idx_node++) src_dtdX[idx_node] = pa->node[ECCPA_NODE_F + mu][idx_node] - pa->Fbar[mu];
    eccpa_osc_primitive(src_dtdX, pa->node[ECCPA_NODE_DTDX], nnodes, P_r, pa->ctilde1[mu]);
  }

  /* Fourier coefficients, z parts measured from periastron */
  {
    double z_re[ECCPA_NODES_DIM], z_im[ECCPA_NODES_DIM];
    eccpa_to_peri(pa->ctilde1[ECCPA_C_ALPHA], pa->ctilde1[ECCPA_C_BETA], nnodes, alpha, beta, z_re, z_im);
    const double *src[3] = { pa->ctilde1[ECCPA_C_PPHI], z_re, z_im };
    EccOscCoefs *dst[3] = { &pa->osc1_coef[ECCPA_OSC_PPHI], &pa->osc1_coef[ECCPA_OSC_Z_RE], &pa->osc1_coef[ECCPA_OSC_Z_IM] };
    for (int idx_comp = 0; idx_comp < 3; idx_comp++)
      dst[idx_comp]->nharm = eccpa_osc_coefs(src[idx_comp], nnodes, dst[idx_comp]->a, dst[idx_comp]->b);
  }

  /* map coefs here and at pphi + h_pphi, U + dU (one-sided diffs) */
  if (eccpa_cons_map_coefs(pa, ECCPA_ORB_CUR, pa->node[ECCPA_NODE_DTDX], pa->node[ECCPA_NODE_OMG], nnodes, dyn, &pa->map_coefs)) return 1;

  const double h_pphi    = ECCPA_DPPHI_REL*fabs(pphi);
  const double ra2     = r_a*r_a;
  const double ra2_nbr = ra2 + SQ(ECCPA_DU_RA*pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C]);
  EccMapCoefs  map_coefs_pphi_nbr, map_coefs_ra2_nbr;
  if (eccpa_cons_map_coefs_of_orbit(pa, pphi + h_pphi, r_a, alpha, beta, ECCPA_ORB_AUX, nnodes, dyn, &map_coefs_pphi_nbr)) return 1;
  /* U neighbour: same pphi and z direction, longer z */
  {
    const double scale = (r_a > 0.0) ? sqrt(ra2_nbr)/r_a : 0.0;
    const double alpha_nbr = (r_a > 0.0) ? alpha*scale : sqrt(ra2_nbr);
    const double beta_nbr = (r_a > 0.0) ? beta*scale  : 0.0;
    if (eccpa_cons_map_coefs_of_orbit(pa, pphi, sqrt(ra2_nbr), alpha_nbr, beta_nbr, ECCPA_ORB_AUX, nnodes, dyn, &map_coefs_ra2_nbr))
      return 1;
  }

  /* width derivatives in U; dU = exact diff of two U */
  const double dra2 = SQ(sqrt(ra2_nbr)) - ra2;
  pa->map_coefs_ra2_nbr = map_coefs_ra2_nbr;
  pa->map_coefs_ra2_step = dra2;
  /* frequencies differentiated in pphi and U; higher-order rates use them too */
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    pa->domega_dpphi[idx_th] = (map_coefs_pphi_nbr.omega[idx_th] - pa->map_coefs.omega[idx_th])/h_pphi;
    pa->domega_dra2[idx_th] = (map_coefs_ra2_nbr.omega[idx_th] - pa->map_coefs.omega[idx_th])/dra2;
  }

  double sum_domega1[ECCPA_TH_N] = { 0.0, 0.0 }, sum_F_th[ECCPA_TH_N] = { 0.0, 0.0 };
  double domega1[ECCPA_TH_N][ECCPA_NODES_DIM];
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    const double chi = 2.0*Pi*(idx_node + 0.5)/nnodes;
    const double X   = pa->node[ECCPA_NODE_X][idx_node];
    const double dt  = pa->node[ECCPA_NODE_DTDX][idx_node]*node_spacing;
    /* instantaneous rates at node */
    const double F_pphi = pa->node[ECCPA_NODE_F + ECCPA_C_PPHI][idx_node];
    const double F_alpha = pa->node[ECCPA_NODE_F + ECCPA_C_ALPHA][idx_node];
    const double F_beta = pa->node[ECCPA_NODE_F + ECCPA_C_BETA][idx_node];

    /* domega^(1) at node, Eq. (B5); angle parts below need it at every node */
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      domega1[idx_th][idx_node] = eccpa_dfreq(pa->domega_dpphi[idx_th], pa->domega_dra2[idx_th], alpha, beta,
                                              pa->ctilde1[ECCPA_C_PPHI][idx_node], pa->ctilde1[ECCPA_C_ALPHA][idx_node],
                                              pa->ctilde1[ECCPA_C_BETA][idx_node]);
      sum_domega1[idx_th] += domega1[idx_th][idx_node]*dt;
    }

    double F_th[ECCPA_TH_N], M_ct;
    eccpa_phase_forcing(&pa->map_coefs, &map_coefs_pphi_nbr, &map_coefs_ra2_nbr, h_pphi, dra2, r_a, chi, X, alpha, beta,
                        F_pphi, F_alpha, F_beta, &pa->ctilde1[ECCPA_C_PPHI][idx_node],
                        pa->ctilde1[ECCPA_C_ALPHA][idx_node], pa->ctilde1[ECCPA_C_BETA][idx_node],
                        F_th, &M_ct);
    pa->M_ctilde1[idx_node] = M_ct;
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      pa->F_th[idx_th][idx_node] = F_th[idx_th];
      sum_F_th[idx_th] += F_th[idx_th]*dt;
    }
  }

  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    const double mean_domega1 = sum_domega1[idx_th]/P_r;   /* zero up to roundoff */
    pa->Fbar_th[idx_th] = mean_domega1 + sum_F_th[idx_th]/P_r;
  }

  /* theta~(1), primitive of S^(1) - Fbar^(1), Eq. (B2) */
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    double src_dtdX[ECCPA_NODES_DIM];
    for (int idx_node = 0; idx_node < nnodes; idx_node++)
      src_dtdX[idx_node] = domega1[idx_th][idx_node] + pa->F_th[idx_th][idx_node] - pa->Fbar_th[idx_th];
    eccpa_osc_primitive(src_dtdX, pa->node[ECCPA_NODE_DTDX], nnodes, P_r, pa->thtilde1[idx_th]);
    EccOscCoefs *dst = &pa->osc1_coef[ECCPA_OSC_TH + idx_th];
    dst->nharm = eccpa_osc_coefs(pa->thtilde1[idx_th], nnodes, dst->a, dst->b);
  }
  return 0;
}

/**
 * Function: eob_eccpa_phases
 * --------------------------
 *   t, Lambda and lambda at samples by quadratures of Eq. (45), on a fine grid kept in pa.
 *
 *   @param[in,out] pa : samples
 *   @param[in]     nsamples : number of samples
 *   @param[in]     n_sub_per_interval : subdivisions per interval; <= 0 = 16
 *   @param[in]     dyn : Dynamics structure
 *   @return  0 on success
 */
int eob_eccpa_phases(PostAdDynamics *pa, int nsamples, int n_sub_per_interval, Dynamics *dyn)
{
  if (nsamples < 4) return 1;
  if (n_sub_per_interval <= 0) n_sub_per_interval = 16;   /* subdivisions per interval of the phase quadrature */
  const int fine_n = (nsamples - 1)*n_sub_per_interval + 1;

  /* seven arrays of length fine_n in one allocation, kept in pa->fine_arrays at end */
  double *fine_arrays = (double *) malloc(7*fine_n*sizeof *fine_arrays);
  if (!fine_arrays) return 1;
  double *pphi_fine = fine_arrays;
  double *dt_dpphi  = fine_arrays + fine_n;
  double *t_fine    = fine_arrays + 4*fine_n;
  double *dth_dpphi[ECCPA_TH_N], *th_fine[ECCPA_TH_N];
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    dth_dpphi[idx_th] = fine_arrays + (2 + idx_th)*fine_n;
    th_fine[idx_th]   = fine_arrays + (5 + idx_th)*fine_n;
  }

  const int interp_freqs = EOBPars->postadiabatic_dynamics_ecc_interp_freqs;

  /* stencil width (Lagrange points of the phase quadrature), max number of samples */
  int n_stencil = 6;
  if (n_stencil > nsamples) n_stencil = nsamples;

  int bad = 0;
  for (int i_interval = 0; i_interval < nsamples - 1 && !bad; i_interval++) {
    const double pphi_a = pa->data[ECCPA_EVO_PPHI][i_interval], pphi_b = pa->data[ECCPA_EVO_PPHI][i_interval+1];
    const double dpphi = pphi_b - pphi_a;                      /* negative: pphi decreases */
    for (int idx_sub = 0; idx_sub < n_sub_per_interval; idx_sub++) {
      const int    idx_fine  = i_interval*n_sub_per_interval + idx_sub;
      const double frac_in_interval = (double) idx_sub/n_sub_per_interval;
      const double pphi  = pphi_a + frac_in_interval*dpphi;
      pphi_fine[idx_fine] = pphi;
      /* n, omega interpolated from samples; interp_freqs off (debug): solved on orb */
      double omega[ECCPA_TH_N] = { 0.0, 0.0 };
      if (!interp_freqs) {
        /* cubic Hermite in pphi, exact at both ends */
        const double alpha_f = herm_cubic(frac_in_interval, dpphi, pa->data[ECCPA_EVO_ALPHA][i_interval],
                                          pa->data[ECCPA_EVO_DALPHA_DPPHI][i_interval],
                                          pa->data[ECCPA_EVO_ALPHA][i_interval+1], pa->data[ECCPA_EVO_DALPHA_DPPHI][i_interval+1]);
        const double beta_f = herm_cubic(frac_in_interval, dpphi, pa->data[ECCPA_EVO_BETA][i_interval],
                                         pa->data[ECCPA_EVO_DBETA_DPPHI][i_interval],
                                         pa->data[ECCPA_EVO_BETA][i_interval+1], pa->data[ECCPA_EVO_DBETA_DPPHI][i_interval+1]);
        if (eob_eccpa_cons_orbit(pa, pphi, sqrt(alpha_f*alpha_f + beta_f*beta_f), dyn, ECCPA_ORB_CUR)) {
          bad = 1;
          break;
        }
        const int nnodes = eccpa_nnodes(pa, pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO], 0);
        if (eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_CUR, alpha_f, beta_f, nnodes, 0, dyn, NULL, NULL) < 0) {
          bad = 1;
          break;
        }
        if (eccpa_mean_freqs(pa->node[ECCPA_NODE_DTDX], pa->node[ECCPA_NODE_OMG], nnodes,
                             &omega[ECCPA_TH_LAMBDA_MEAN], &omega[ECCPA_TH_AZIMUTH])) {
          bad = 1;
          break;
        }
      }

      /* Fbar[ECCPA_C_PPHI] (Fbar_pphi here), Fbar_th (and frequencies) by Lagrange on n_stencil
         samples, stencil moved inwards at two ends */
      int idx_start = i_interval - (n_stencil/2 - 1);
      if (idx_start < 0) idx_start = 0;
      if (idx_start > nsamples - n_stencil) idx_start = nsamples - n_stencil;
      double Fbar_pphi = 0.0, Fbar_th[ECCPA_TH_N] = { 0.0, 0.0 };
      double wgt_lag[n_stencil];
      eccpa_lagrange(pa->data[ECCPA_EVO_PPHI], idx_start, n_stencil, pphi, wgt_lag);
      for (int idx_st = 0; idx_st < n_stencil; idx_st++) {
        const double wgt_a = wgt_lag[idx_st];
        Fbar_pphi += wgt_a*pa->data[ECCPA_EVO_FBAR_PPHI][idx_start+idx_st];
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
          Fbar_th[idx_th] += wgt_a*pa->data[ECCPA_EVO_FBAR_TH + idx_th][idx_start+idx_st];
          if (interp_freqs) omega[idx_th] += wgt_a*pa->data[ECCPA_EVO_OMEGA + idx_th][idx_start+idx_st];
        }
      }
      if (!(Fbar_pphi < 0.0)) {
        bad = 1;
        break;
      }
      dt_dpphi[idx_fine] = 1.0/Fbar_pphi;
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) dth_dpphi[idx_th][idx_fine] = (omega[idx_th] + Fbar_th[idx_th])/Fbar_pphi;
    }
  }
  if (!bad) {
    /* last point of fine grid is last sample */
    const int idx_fine = fine_n - 1;
    pphi_fine[idx_fine] = pa->data[ECCPA_EVO_PPHI][nsamples-1];
    dt_dpphi[idx_fine] = 1.0/pa->data[ECCPA_EVO_FBAR_PPHI][nsamples-1];
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      dth_dpphi[idx_th][idx_fine] = (pa->data[ECCPA_EVO_OMEGA + idx_th][nsamples-1] + pa->data[ECCPA_EVO_FBAR_TH + idx_th][nsamples-1])
                         /pa->data[ECCPA_EVO_FBAR_PPHI][nsamples-1];

    cumint3(dt_dpphi, pphi_fine, fine_n, t_fine);
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) cumint3(dth_dpphi[idx_th], pphi_fine, fine_n, th_fine[idx_th]);
    for (int idx_sample = 0; idx_sample < nsamples; idx_sample++) {
      const int k_sample = idx_sample*n_sub_per_interval;
      pa->time[idx_sample] = t_fine[k_sample];
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->data[ECCPA_EVO_TH + idx_th][idx_sample] = th_fine[idx_th][k_sample];
    }
    /* Kept for reconstruction, which reads angles on this grid; integrands are the
       derivatives its cubic Hermite needs. */
    free(pa->fine_arrays);
    pa->fine_arrays = fine_arrays;  pa->fine_n = fine_n;
    pa->fine_pphi = pphi_fine;  pa->fine_t = t_fine;  pa->fine_dt_dpphi = dt_dpphi;
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      pa->fine_th[idx_th] = th_fine[idx_th];
      pa->fine_dth_dpphi[idx_th] = dth_dpphi[idx_th];
    }
    return 0;
  }
  free(fine_arrays);
  return bad;
}

/** Cubic Lagrange of col[i0 .. i0+3] with weights w from eccpa_lagrange */
static double eccpa_lag(const double *wgt, int idx_start, const double *col)
{
  double val = 0.0;
  for (int idx_st = 0; idx_st < 4; idx_st++) val += wgt[idx_st] * col[idx_start+idx_st];
  return val;
}

/**
 * Function: eccpa_corr_weights
 * ----------------------------
 *   Cubic Lagrange weights in pphi on checkpoints; with fewer than four checkpoints,
 *   linear between two nearest.
 *
 *   @param[in]  corr : PostAdDynamics holding checkpoints
 *   @param[in]  pphi    : pphi
 *   @param[out] wgt  : weights
 *   @return  index of first checkpoint weights apply to
 */
static int eccpa_corr_weights(const PostAdDynamics *corr, double pphi, double *wgt)
{
  int idx_start = 0;                        /* ckpt_pphi decreases; find interval holding pphi */
  while (idx_start < corr->ckpt_n - 2 && corr->ckpt_pphi[idx_start+1] > pphi) idx_start++;
  if (corr->ckpt_n < 4) {
    const double dpphi_ckpt = corr->ckpt_pphi[idx_start+1] - corr->ckpt_pphi[idx_start];
    const double u = (dpphi_ckpt != 0.0) ? (pphi - corr->ckpt_pphi[idx_start])/dpphi_ckpt : 0.0;
    wgt[0] = 1.0 - u;  wgt[1] = u;  wgt[2] = 0.0;  wgt[3] = 0.0;
    return idx_start;
  }
  idx_start--;
  if (idx_start < 0) idx_start = 0;
  if (idx_start > corr->ckpt_n - 4) idx_start = corr->ckpt_n - 4;
  eccpa_lagrange(corr->ckpt_pphi, idx_start, 4, pphi, wgt);
  return idx_start;
}

/** Second- or third-order oscillating parts at (pphi, chi), interpolated from checkpoints */
static void eccpa_osc2_at(const PostAdDynamics *corr, int ord, double pphi, double chi, double *out)
{
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) out[idx_osc] = 0.0;
  /* at NLO checkpoints hold only rate corrections */
  if (corr->ckpt_n < 2 || EOBPars->postadiabatic_dynamics_ecc_map < ord
      || (ord >= 3 && corr->corr3_n < 2)) return;
  /* third order uses same checkpoints as second */
  const double (*coef_tab)[2][ECCPA_HARMONICS_MAX+1][ECCPA_CKPT_MAX] = (ord >= 3) ? corr->corr3_osc_coef : corr->corr2_osc_coef;
  double wgt[4];
  const int idx_start = eccpa_corr_weights(corr, pphi, wgt);

  /* m = 0 is not zero, because eccpa_osc_primitive makes time average zero, not average
     in chi */
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
    out[idx_osc] = eccpa_lag(wgt, idx_start, coef_tab[idx_osc][0][0]);

  double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
  eccpa_trig(chi, ECCPA_HARMONICS_MAX, cosm, sinm);
  for (int idx_harm = 1; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++)
    for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) {
      const double coef_cos_m = eccpa_lag(wgt, idx_start, coef_tab[idx_osc][0][idx_harm]);
      const double coef_sin_m = eccpa_lag(wgt, idx_start, coef_tab[idx_osc][1][idx_harm]);
      out[idx_osc] += coef_cos_m*cosm[idx_harm] + coef_sin_m*sinm[idx_harm];
    }
}

/**
 * Function: eccpa_at_time
 * -----------------------
 *   Step (a) of reconstruction: mean pphi and angles at time t, on fine grid.
 *
 *   @param[in]  pa     : PostAdDynamics with fine grid
 *   @param[in]  t      : time
 *   @param[out] pphi      : mean pphi
 *   @param[out] th_bar : mean angles
 *   @return  0 on success, 1 if no grid
 */
static int eccpa_at_time(const PostAdDynamics *pa, double t, double *pphi, double *th_bar)
{
  if (pa->fine_n < 2) return 1;
  /* last fine point with t_k <= t (fine_t increases) */
  const int idx_fine = find_point_bisection(t, pa->fine_n, pa->fine_t, 1);
  const double dpphi = pa->fine_pphi[idx_fine+1] - pa->fine_pphi[idx_fine];
  double frac_in_interval = (pa->fine_t[idx_fine+1] > pa->fine_t[idx_fine])
                          ? (t - pa->fine_t[idx_fine])/(pa->fine_t[idx_fine+1] - pa->fine_t[idx_fine]) : 0.0;
  for (int it = 0; it < 4; it++) {
    const double frac2 = frac_in_interval*frac_in_interval;
    const double t_at  = herm_cubic(frac_in_interval, dpphi, pa->fine_t[idx_fine], pa->fine_dt_dpphi[idx_fine],
                                    pa->fine_t[idx_fine+1], pa->fine_dt_dpphi[idx_fine+1]) - t;
    const double dt_dfrac = ( 6*frac2 - 6*frac_in_interval)*pa->fine_t[idx_fine]
                    + (3*frac2 - 4*frac_in_interval + 1)*dpphi*pa->fine_dt_dpphi[idx_fine]
                    + (-6*frac2 + 6*frac_in_interval)*pa->fine_t[idx_fine+1]
                    + (3*frac2 - 2*frac_in_interval)*dpphi*pa->fine_dt_dpphi[idx_fine+1];
    if (!(fabs(dt_dfrac) > 0.0)) break;
    const double step = t_at/dt_dfrac;
    frac_in_interval -= step;
    if (frac_in_interval < -0.5) frac_in_interval = -0.5;
    if (frac_in_interval >  1.5) frac_in_interval =  1.5;
    if (fabs(step) < 1e-14) break;
  }
  *pphi   = pa->fine_pphi[idx_fine] + frac_in_interval*dpphi;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    th_bar[idx_th] = herm_cubic(frac_in_interval, dpphi, pa->fine_th[idx_th][idx_fine], pa->fine_dth_dpphi[idx_th][idx_fine],
                                pa->fine_th[idx_th][idx_fine+1], pa->fine_dth_dpphi[idx_th][idx_fine+1]);
  return 0;
}

/** Map coefficients of osculating orbit, times ra^m, moved from mean U with one Taylor term
 *  (dropped term is O(epsilon^2)). */
static void eccpa_osc_map(const PostAdDynamics *pa, int idx_start, const double *wgt_osc, int nharm,
                          double r_a_osc, EccMapCoefs *map_coefs_osc)
{
  double rap[ECCPA_HARMONICS_MAX+1];
  eccpa_rapow(rap, nharm, r_a_osc);
  const double alpha_mean = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_ALPHA]);
  const double beta_mean = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_BETA]);
  const double dra2 = r_a_osc*r_a_osc - (alpha_mean*alpha_mean + beta_mean*beta_mean);
  memset(map_coefs_osc, 0, sizeof *map_coefs_osc);
  map_coefs_osc->nharm = nharm;
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++)
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      for (int idx_cs = 0; idx_cs < 2; idx_cs++)
        map_coefs_osc->kappa[idx_th][idx_cs][idx_harm] =
          rap[idx_harm]*(eccpa_lag(wgt_osc, idx_start, pa->evo_kappa[idx_th][idx_cs][idx_harm])
                         + dra2*eccpa_lag(wgt_osc, idx_start, pa->evo_kappa_dra2[idx_th][idx_cs][idx_harm]));
}

/**
 * Function: eob_eccpa_recon
 * -------------------------
 *   Phase-space point at time t, steps (a)-(d) of reconstruction (App. C).
 *   Meant to be called in increasing t; pa->rec_nseed = 0 resets seeds.
 *
 *   @param[in,out] pa  : evolution; point is written to pa
 *   @param[in]     nsamples : number of samples
 *   @param[in]     t   : time, in [pa->time[0], pa->time[n-1]]
 *   @param[in]     dyn : Dynamics structure
 *   @return  0 on success
 */
int eob_eccpa_recon(PostAdDynamics *pa, int nsamples, double t, Dynamics *dyn)
{
  pa->t_at = pa->phi = pa->pphi = pa->X = 0.0;
  if (nsamples < 4) return 1;
  pa->t_at = t;

  /* (a) */
  double th_bar[ECCPA_TH_N], pphi_mean;
  if (eccpa_at_time(pa, t, &pphi_mean, th_bar)) return 1;
  const double Lam = th_bar[ECCPA_TH_LAMBDA_MEAN];

  /* (b) zbar, cubic Hermite in pphi */
  /* first interval whose lower end is at or below pphi_mean (pphi decreases along samples) */
  int idx_interval = 0, i_hi = nsamples - 2;
  while (idx_interval < i_hi) {
    const int mid = (idx_interval + i_hi)/2;
    if (pa->data[ECCPA_EVO_PPHI][mid+1] > pphi_mean) idx_interval = mid + 1; else i_hi = mid;
  }
  const double dpphi = pa->data[ECCPA_EVO_PPHI][idx_interval+1] - pa->data[ECCPA_EVO_PPHI][idx_interval];
  const double frac_in_interval = (dpphi != 0.0) ? (pphi_mean - pa->data[ECCPA_EVO_PPHI][idx_interval])/dpphi : 0.0;
  const double alpha_mean = herm_cubic(frac_in_interval, dpphi, pa->data[ECCPA_EVO_ALPHA][idx_interval],
                                       pa->data[ECCPA_EVO_DALPHA_DPPHI][idx_interval],
                                       pa->data[ECCPA_EVO_ALPHA][idx_interval+1], pa->data[ECCPA_EVO_DALPHA_DPPHI][idx_interval+1]);
  const double beta_mean = herm_cubic(frac_in_interval, dpphi, pa->data[ECCPA_EVO_BETA][idx_interval],
                                      pa->data[ECCPA_EVO_DBETA_DPPHI][idx_interval],
                                      pa->data[ECCPA_EVO_BETA][idx_interval+1], pa->data[ECCPA_EVO_DBETA_DPPHI][idx_interval+1]);

  int idx_start = idx_interval - 1;
  if (idx_start < 0) idx_start = 0;
  if (idx_start > nsamples - 4) idx_start = nsamples - 4;
  /* cubic weights at mean pphi */
  double wgt_mean[4];
  eccpa_lagrange(pa->data[ECCPA_EVO_PPHI], idx_start, 4, pphi_mean, wgt_mean);

  const double r_a_mean = sqrt(alpha_mean*alpha_mean + beta_mean*beta_mean);
  const double peri_mean = eccpa_peri_angle(alpha_mean, beta_mean);
  /* Use largest M of four samples. Where node count goes up, a neighbour has
     harmonics this sample doesn't, and dropping them would make T and V jump */
  int nharm = pa->evo_nharm[idx_start];
  for (int idx_st = 1; idx_st < 4; idx_st++) if (pa->evo_nharm[idx_start+idx_st] > nharm) nharm = pa->evo_nharm[idx_start+idx_st];

  /* (c) X_m: oscillating parts read on mean orb, Eq. (50) */
  EccMapCoefs map_coefs_mean;
  memset(&map_coefs_mean, 0, sizeof map_coefs_mean);
  map_coefs_mean.nharm = nharm;
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++) {
    map_coefs_mean.kappa[ECCPA_TH_LAMBDA_MEAN][0][idx_harm] = eccpa_lag(wgt_mean, idx_start,
                                                                        pa->evo_kappa[ECCPA_TH_LAMBDA_MEAN][0][idx_harm]);
    map_coefs_mean.kappa[ECCPA_TH_LAMBDA_MEAN][1][idx_harm] = eccpa_lag(wgt_mean, idx_start,
                                                                        pa->evo_kappa[ECCPA_TH_LAMBDA_MEAN][1][idx_harm]);
  }
  /* seed is a linear extrapolation in Lambda from last two points; after a jump of more
     than a radian, Lambda itself */
  double Xseed = Lam;
  if (pa->rec_nseed >= 2 && fabs(Lam - pa->rec_L1) < 1.0 && pa->rec_L1 != pa->rec_L2) {
    Xseed = pa->rec_X1 + (pa->rec_X1 - pa->rec_X2)*(Lam - pa->rec_L1)/(pa->rec_L1 - pa->rec_L2);
  }
  const double X_mean = eccpa_X_of_Lam(&map_coefs_mean, r_a_mean, peri_mean, Lam, Xseed);
  pa->rec_L2 = pa->rec_L1;
  pa->rec_X2 = pa->rec_X1;
  pa->rec_L1 = Lam;
  pa->rec_X1 = X_mean;
  pa->rec_nseed++;
  const double chi = X_mean - peri_mean;

  /* first-order oscillating parts at this pphi and chi, then second and third order
     from checkpoints */
  double osc1_coef[ECCPA_OSC_N][2][ECCPA_HARMONICS_MAX+1];
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
    for (int idx_harm = 0; idx_harm <= nharm; idx_harm++) {
      osc1_coef[idx_osc][0][idx_harm] = eccpa_lag(wgt_mean, idx_start, pa->evo_osc1_coef[idx_osc][0][idx_harm]);
      osc1_coef[idx_osc][1][idx_harm] = eccpa_lag(wgt_mean, idx_start, pa->evo_osc1_coef[idx_osc][1][idx_harm]);
    }
  double acc[ECCPA_OSC_N], cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
  eccpa_trig(chi, nharm, cosm, sinm);
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) acc[idx_osc] = osc1_coef[idx_osc][0][0];
  for (int idx_harm = 1; idx_harm <= nharm; idx_harm++)
    for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
      acc[idx_osc] += osc1_coef[idx_osc][0][idx_harm]*cosm[idx_harm] + osc1_coef[idx_osc][1][idx_harm]*sinm[idx_harm];
  double osc2[ECCPA_OSC_N], osc3[ECCPA_OSC_N];
  eccpa_osc2_at(pa, 2, pphi_mean, chi, osc2);
  eccpa_osc2_at(pa, 3, pphi_mean, chi, osc3);   /* zero below map order 3 */

  /* (d) osculating elements; z parts are rotated back by peri_mean */
  const double ct_zr = acc[ECCPA_OSC_Z_RE] + osc2[ECCPA_OSC_Z_RE] + osc3[ECCPA_OSC_Z_RE];
  const double ct_zi = acc[ECCPA_OSC_Z_IM] + osc2[ECCPA_OSC_Z_IM] + osc3[ECCPA_OSC_Z_IM];
  double ct_za, ct_zb;
  eccpa_from_peri(ct_zr, ct_zi, cos(peri_mean), sin(peri_mean), &ct_za, &ct_zb);
  const double alpha = alpha_mean + ct_za;
  const double beta  = beta_mean + ct_zb;
  const double pphi  = pphi_mean + acc[ECCPA_OSC_PPHI] + osc2[ECCPA_OSC_PPHI] + osc3[ECCPA_OSC_PPHI];
  double th_osc[ECCPA_TH_N];
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    th_osc[idx_th] = th_bar[idx_th] + acc[ECCPA_OSC_TH + idx_th] + osc2[ECCPA_OSC_TH + idx_th] + osc3[ECCPA_OSC_TH + idx_th];
  const double Lam_osc = th_osc[ECCPA_TH_LAMBDA_MEAN];
  const double r_a_osc = sqrt(alpha*alpha + beta*beta);
  const double peri_osc = eccpa_peri_angle(alpha, beta);
  /* X from T of osculating orbit, where point is; T of mean orbit would leave an
     O(epsilon) error in X */
  double wgt_osc[4];
  eccpa_lagrange(pa->data[ECCPA_EVO_PPHI], idx_start, 4, pphi, wgt_osc);
  EccMapCoefs map_coefs_osc;
  eccpa_osc_map(pa, idx_start, wgt_osc, nharm, r_a_osc, &map_coefs_osc);
  const double X = eccpa_X_of_Lam(&map_coefs_osc, 1.0, peri_osc, Lam_osc, X_mean + (Lam_osc - Lam));
  pa->X = X;
  const double M_lam = eccpa_ksum(map_coefs_osc.kappa[ECCPA_TH_AZIMUTH][0], map_coefs_osc.kappa[ECCPA_TH_AZIMUTH][1], nharm,
                                  1.0, X - peri_osc, NULL);
  /* r_circ, H_rr, H_rrr interpolated at osculating pphi. r_c solved, seeded by samples' r_c
     to first order in U = r_a^2 (dr_c/dU = c_ra/2) */
  {
    double *orb = pa->cons_orb[ECCPA_ORB_CUR];
    memset(orb, 0, sizeof pa->cons_orb[ECCPA_ORB_CUR]);
    orb[ECCPA_ORB_PPHI]   = pphi;
    orb[ECCPA_ORB_R_A]    = r_a_osc;
    orb[ECCPA_ORB_R_CIRC] = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_RCIRC]);
    orb[ECCPA_ORB_HRR]    = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_HRR]);
    orb[ECCPA_ORB_HRRR]   = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_HRRR]);
    if (!(orb[ECCPA_ORB_HRR] > 0.0)) return 1;   /* no minimum of radial potential */
    double ra2_mean = 0.0;
    for (int idx_st = 0; idx_st < 4; idx_st++)
      ra2_mean += wgt_osc[idx_st]*(SQ(pa->data[ECCPA_EVO_ALPHA][idx_start+idx_st]) + SQ(pa->data[ECCPA_EVO_BETA][idx_start+idx_st]));
    const double r_c_seed = eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_RC])
                         + 0.5*eccpa_lag(wgt_osc, idx_start, pa->data[ECCPA_EVO_C_RA])*(r_a_osc*r_a_osc - ra2_mean);
    if (eccpa_cons_rc(pa, r_a_osc, dyn, ECCPA_ORB_CUR, r_c_seed)) return 1;
  }
  eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, alpha, beta, X, 0, dyn);

  /* r, prstar, Omg, rdot and ddotr are in pa already, from eob_eccpa_cons_sample_point */
  pa->pphi     = pphi;
  pa->phi      = th_osc[ECCPA_TH_AZIMUTH] - M_lam;
  return 0;
}

/** One map coefficient at a displaced state by Taylor expansion on six-orbit stencil */
static double eccpa_map_tay(double f00, double f_pphi_p, double f_pphi_m, double f_ra2_p, double f_ra2_m,
                            double f_corner, double hst_pphi, double hst_ra2, double dpphi, double dra2,
                            double *df_dpphi, double *df_dra2)
{
  const double grad_pphi  = 0.5*(f_pphi_p - f_pphi_m)/hst_pphi;
  const double grad_ra2  = 0.5*(f_ra2_p - f_ra2_m)/hst_ra2;
  const double hess_pphi = (f_pphi_p - 2.0*f00 + f_pphi_m)/(hst_pphi*hst_pphi);
  const double hess_ra2 = (f_ra2_p - 2.0*f00 + f_ra2_m)/(hst_ra2*hst_ra2);
  const double hess_mixed = (f_corner - f_pphi_p - f_ra2_p + f00)/(hst_pphi*hst_ra2);   /* from one corner of stencil */
  if (df_dpphi) *df_dpphi = grad_pphi + hess_pphi*dpphi + hess_mixed*dra2;
  if (df_dra2) *df_dra2 = grad_ra2 + hess_mixed*dpphi + hess_ra2*dra2;
  return f00 + grad_pphi*dpphi + grad_ra2*dra2 + 0.5*(hess_pphi*dpphi*dpphi + hess_ra2*dra2*dra2) + hess_mixed*dpphi*dra2;
}

/** Map coefficients at a displaced state and at its two neighbours for eccpa_phase_forcing */
static void eccpa_maps_tay(const PostAdDynamics *pa, double pphi, double pphi_disp, double r_a,
                           double r_c, EccMapCoefs *map_coefs, EccMapCoefs *map_coefs_pphi_nbr, EccMapCoefs *map_coefs_ra2_nbr,
                           double *h_pphi, double *dra2)
{
  const double ra2     = r_a*r_a;
  const double ra2_nbr = ra2 + SQ(ECCPA_DU_RA*r_c);
  *h_pphi = ECCPA_DPPHI_REL*fabs(pphi_disp);
  *dra2 = SQ(sqrt(ra2_nbr)) - ra2;
  const double dpphi_st = pphi_disp - pphi, dra2_st = ra2 - pa->map_coefs_fd_ra2;
  double slope_pphi, slope_ra2;
  const EccMapCoefs *stencil = pa->map_coefs_fd;
  const double hst_pphi = pa->map_coefs_fd_h_pphi, hst_ra2 = pa->map_coefs_fd_h_ra2;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    map_coefs->omega[idx_th] = eccpa_map_tay(stencil[ECCPA_MAPFD_00].omega[idx_th], stencil[ECCPA_MAPFD_PPHI_P].omega[idx_th],
                                             stencil[ECCPA_MAPFD_PPHI_M].omega[idx_th],
                                             stencil[ECCPA_MAPFD_RA2_P].omega[idx_th], stencil[ECCPA_MAPFD_RA2_M].omega[idx_th],
                                             stencil[ECCPA_MAPFD_CORNER].omega[idx_th],
                                             hst_pphi, hst_ra2, dpphi_st, dra2_st, &slope_pphi, &slope_ra2);
    map_coefs_pphi_nbr->omega[idx_th] = map_coefs->omega[idx_th] + *h_pphi*slope_pphi;
    map_coefs_ra2_nbr->omega[idx_th] = map_coefs->omega[idx_th] + *dra2*slope_ra2;
  }
  map_coefs->nharm = map_coefs_pphi_nbr->nharm = map_coefs_ra2_nbr->nharm = stencil[ECCPA_MAPFD_00].nharm;
  for (int idx_harm = 0; idx_harm <= map_coefs->nharm; idx_harm++)
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      for (int idx_cs = 0; idx_cs < 2; idx_cs++) {
        double *coef = &map_coefs->kappa[idx_th][idx_cs][idx_harm];
        *coef = eccpa_map_tay(stencil[ECCPA_MAPFD_00].kappa[idx_th][idx_cs][idx_harm],
                              stencil[ECCPA_MAPFD_PPHI_P].kappa[idx_th][idx_cs][idx_harm],
                              stencil[ECCPA_MAPFD_PPHI_M].kappa[idx_th][idx_cs][idx_harm],
                              stencil[ECCPA_MAPFD_RA2_P].kappa[idx_th][idx_cs][idx_harm],
                              stencil[ECCPA_MAPFD_RA2_M].kappa[idx_th][idx_cs][idx_harm],
                              stencil[ECCPA_MAPFD_CORNER].kappa[idx_th][idx_cs][idx_harm],
                              hst_pphi, hst_ra2, dpphi_st, dra2_st, &slope_pphi, &slope_ra2);
        map_coefs_pphi_nbr->kappa[idx_th][idx_cs][idx_harm] = *coef + *h_pphi*slope_pphi;
        map_coefs_ra2_nbr->kappa[idx_th][idx_cs][idx_harm] = *coef + *dra2*slope_ra2;
      }
}

/**
 * Function: eob_eccpa_dF_order2
 * -----------------------------
 *   Second-order pass, F and frequencies at cbar + c~(1) and at cbar - c~(1) on each node.
 *   dF^(2) = [F(+) - F(-)]/2. domega^(2) gets [omega(+) + omega(-)]/2 - omega, its part
 *   quadratic in c~(1).
 *
 *   @param[in,out] pa       : struct, mean orbit with first-order parts and stencil
 *   @param[in,out] pa_nbr   : scratch struct for displaced states
 *   @param[in]     pphi, alpha, beta : mean state
 *   @param[in]     nnodes   : number of nodes
 *   @param[in]     dyn      : Dynamics structure
 *   @param[out]    dX1      : dX^(1) on nodes, Eq. (B6)
 *   @param[out]    dF, domega, dF_th : [2] gets dF^(2) of rates, of frequencies, of angle rates on nodes
 *   @param[out]    mean_dF, Fbar_th  : [2] gets time average of dF^(2), and Fbar^(2)_theta of Eq. (B1)
 *   @return  0 on success
 */
int eob_eccpa_dF_order2(PostAdDynamics *pa, PostAdDynamics *pa_nbr, double pphi, double alpha, double beta,
                        int nnodes, Dynamics *dyn, double *dX1,
                        double dF[][ECCPA_C_N][ECCPA_NODES_DIM], double domega[][ECCPA_TH_N][ECCPA_NODES_DIM],
                        double dF_th[][ECCPA_TH_N][ECCPA_NODES_DIM], double mean_dF[][ECCPA_C_N], double Fbar_th[][ECCPA_TH_N])
{
  const double node_spacing = 2.0*Pi/nnodes;
  const double P_r = pa->P_r, n_rad = pa->omega[ECCPA_TH_LAMBDA_MEAN];
  const double cbar[ECCPA_C_N] = { pphi, alpha, beta };
  double sum_dF[ECCPA_C_N] = { 0.0, 0.0, 0.0 }, sum_th[ECCPA_TH_N] = { 0.0, 0.0 };

  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    /* dX^(1), Eq. (B6) [eq:dX_eq] */
    const double dX = (pa->node[ECCPA_NODE_DTDX][idx_node] > 0.0)
                    ? (pa->thtilde1[ECCPA_TH_LAMBDA_MEAN][idx_node] - pa->M_ctilde1[idx_node])
                      /(n_rad*pa->node[ECCPA_NODE_DTDX][idx_node]) : 0.0;
    dX1[idx_node] = dX;
    double F_pm[ECCPA_C_N][2], omega_pm[ECCPA_TH_N][2], F_th_pm[ECCPA_TH_N][2];
    for (int sg = 0; sg < 2; sg++) {
      const double sign = sg ? -1.0 : 1.0;
      double c_disp[ECCPA_C_N];
      for (int mu = 0; mu < ECCPA_C_N; mu++) c_disp[mu] = cbar[mu] + sign*pa->ctilde1[mu][idx_node];
      const double X_disp = pa->node[ECCPA_NODE_X][idx_node] + sign*dX;
      if (eob_eccpa_cons_orbit(pa_nbr, c_disp[ECCPA_C_PPHI],
                               sqrt(c_disp[ECCPA_C_ALPHA]*c_disp[ECCPA_C_ALPHA] + c_disp[ECCPA_C_BETA]*c_disp[ECCPA_C_BETA]),
                               dyn, ECCPA_ORB_CUR)
          || eob_eccpa_cons_sample_point(pa_nbr, ECCPA_ORB_CUR, c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA],
                                         X_disp, 1, dyn)) return 1;
      for (int mu = 0; mu < ECCPA_C_N; mu++) F_pm[mu][sg] = pa_nbr->F[mu];

      /* n, omega and F_Lambda, F_lambda at this state, from stencil */
      EccMapCoefs mc, mc_pphi_nbr, mc_ra2_nbr;
      const double r_a_disp = pa_nbr->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_A];
      const double r_c_disp = pa_nbr->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C];
      double h_pphi_mc, dra2_mc;
      const double peri_disp = eccpa_peri_angle(c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA]);
      eccpa_maps_tay(pa, pphi, c_disp[ECCPA_C_PPHI], r_a_disp, r_c_disp, &mc, &mc_pphi_nbr, &mc_ra2_nbr, &h_pphi_mc, &dra2_mc);
      double F_th[ECCPA_TH_N];
      eccpa_phase_forcing(&mc, &mc_pphi_nbr, &mc_ra2_nbr, h_pphi_mc, dra2_mc, r_a_disp, X_disp - peri_disp, X_disp,
                          c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA],
                          F_pm[ECCPA_C_PPHI][sg], F_pm[ECCPA_C_ALPHA][sg], F_pm[ECCPA_C_BETA][sg], NULL, 0.0, 0.0, F_th, NULL);
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
        omega_pm[idx_th][sg] = mc.omega[idx_th];
        F_th_pm[idx_th][sg]  = F_th[idx_th];
      }
    }

    const double dt = pa->node[ECCPA_NODE_DTDX][idx_node]*node_spacing;
    for (int mu = 0; mu < ECCPA_C_N; mu++) {
      dF[2][mu][idx_node] = 0.5*(F_pm[mu][0] - F_pm[mu][1]);
      sum_dF[mu] += dF[2][mu][idx_node]*dt;
    }
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      domega[2][idx_th][idx_node] = 0.5*(omega_pm[idx_th][0] + omega_pm[idx_th][1]) - pa->omega[idx_th];
      dF_th[2][idx_th][idx_node]  = 0.5*(F_th_pm[idx_th][0] - F_th_pm[idx_th][1]);
      sum_th[idx_th] += (domega[2][idx_th][idx_node] + dF_th[2][idx_th][idx_node])*dt;
    }
  }
  for (int mu = 0; mu < ECCPA_C_N; mu++) mean_dF[2][mu] = sum_dF[mu]/P_r;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) Fbar_th[2][idx_th] = sum_th[idx_th]/P_r;
  return 0;
}

/**
 * Function: eob_eccpa_dF_order3
 * -----------------------------
 *   Third-order pass, F and frequencies at cbar + c~(1) + c~(2) on each node.
 *   dF^(3) = F there - F on mean orbit - dF^(2).
 *   domega^(3) = omega there - omega on mean orbit - domega^(1) - domega^(2).
 *
 *   @param[in,out] pa       : struct, mean orbit with first- and second-order parts and stencil
 *   @param[in,out] pa_nbr   : scratch struct for displaced states
 *   @param[in]     pphi, alpha, beta : mean state
 *   @param[in]     nnodes   : number of nodes
 *   @param[in]     want_th  : also domega, dF_th, which S^(3) needs
 *   @param[in]     dyn      : Dynamics structure
 *   @param[in]     dX1      : dX^(1) on nodes
 *   @param[in,out] dF, domega, dF_th : [3] gets third order on nodes, lower orders are read
 *   @param[out]    mean_dF, Fbar_th  : [3] gets time average of dF^(3), and Fbar^(3)_theta
 *   @return  0 on success
 */
int eob_eccpa_dF_order3(PostAdDynamics *pa, PostAdDynamics *pa_nbr, double pphi, double alpha, double beta,
                        int nnodes, int want_th, Dynamics *dyn, const double *dX1,
                        double dF[][ECCPA_C_N][ECCPA_NODES_DIM], double domega[][ECCPA_TH_N][ECCPA_NODES_DIM],
                        double dF_th[][ECCPA_TH_N][ECCPA_NODES_DIM], double mean_dF[][ECCPA_C_N], double Fbar_th[][ECCPA_TH_N])
{
  const double node_spacing = 2.0*Pi/nnodes;
  const double P_r = pa->P_r;
  const double cbar[ECCPA_C_N] = { pphi, alpha, beta };
  const double r_a = sqrt(alpha*alpha + beta*beta);
  const double r_c_mean = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C], peri_mean = eccpa_peri_angle(alpha, beta);
  double sum_dF[ECCPA_C_N] = { 0.0, 0.0, 0.0 }, sum_th[ECCPA_TH_N] = { 0.0, 0.0 };
  /* for third order: maps on mean orbit, same at every node */
  EccMapCoefs mc_mean, mc_mean_pphi_nbr, mc_mean_ra2_nbr;
  double h_pphi_mean = 0.0, dra2_mean = 0.0;
  if (want_th) eccpa_maps_tay(pa, pphi, pphi, r_a, r_c_mean, &mc_mean, &mc_mean_pphi_nbr, &mc_mean_ra2_nbr, &h_pphi_mean, &dra2_mean);

  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    double c_disp[ECCPA_C_N];
    for (int mu = 0; mu < ECCPA_C_N; mu++)
      c_disp[mu] = cbar[mu] + pa->ctilde1[mu][idx_node] + pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + mu][idx_node];
    const double r_a_disp = sqrt(c_disp[ECCPA_C_ALPHA]*c_disp[ECCPA_C_ALPHA] + c_disp[ECCPA_C_BETA]*c_disp[ECCPA_C_BETA]);
    const double peri_disp = eccpa_peri_angle(c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA]);
    if (eob_eccpa_cons_orbit(pa_nbr, c_disp[ECCPA_C_PPHI], r_a_disp, dyn, ECCPA_ORB_CUR)) return 1;

    /* X that carries Lambdabar + Lambda~(1) + Lambda~(2), on displaced orbit's own T from
       stencil's Taylor map, so nonlinear terms of map are kept to second order */
    double h_pphi_mc, dra2_mc;
    EccMapCoefs mc, mc_pphi_nbr, mc_ra2_nbr;
    eccpa_maps_tay(pa, pphi, c_disp[ECCPA_C_PPHI], r_a_disp, pa_nbr->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C],
                   &mc, &mc_pphi_nbr, &mc_ra2_nbr, &h_pphi_mc, &dra2_mc);
    const double X_disp = eccpa_X_of_Lam(&mc, r_a_disp, peri_disp,
                                         pa->mean_node[ECCPA_MEAN_NODE_LAM][idx_node] + pa->thtilde1[ECCPA_TH_LAMBDA_MEAN][idx_node]
                                         + pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + ECCPA_TH_LAMBDA_MEAN][idx_node],
                                         pa->node[ECCPA_NODE_X][idx_node] + dX1[idx_node]);
    if (eob_eccpa_cons_sample_point(pa_nbr, ECCPA_ORB_CUR, c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA], X_disp, 1, dyn)) return 1;

    /* F_E and F_pphi are averaged with mean orbit's dt/dX, Fa and Fb go to convolution */
    const double dt = pa->node[ECCPA_NODE_DTDX][idx_node]*node_spacing;
    for (int mu = 0; mu < ECCPA_C_N; mu++) {
      dF[3][mu][idx_node] = pa_nbr->F[mu] - pa->node[ECCPA_NODE_F + mu][idx_node] - dF[2][mu][idx_node];
      sum_dF[mu] += dF[3][mu][idx_node]*dt;
    }
    if (!want_th) continue;

    /* third order: F, n, omega, F_theta at this state, from stencil as on mean orbit */
    double F_th_disp[ECCPA_TH_N], F_th_mean[ECCPA_TH_N];
    eccpa_phase_forcing(&mc, &mc_pphi_nbr, &mc_ra2_nbr, h_pphi_mc, dra2_mc, r_a_disp, X_disp - peri_disp, X_disp,
                        c_disp[ECCPA_C_ALPHA], c_disp[ECCPA_C_BETA],
                        pa_nbr->F[ECCPA_C_PPHI], pa_nbr->F[ECCPA_C_ALPHA], pa_nbr->F[ECCPA_C_BETA], NULL, 0.0, 0.0, F_th_disp, NULL);
    /* mean orbit, with maps computed once before loop */
    const double X0 = pa->node[ECCPA_NODE_X][idx_node];
    eccpa_phase_forcing(&mc_mean, &mc_mean_pphi_nbr, &mc_mean_ra2_nbr, h_pphi_mean, dra2_mean, r_a, X0 - peri_mean, X0,
                        alpha, beta, pa->node[ECCPA_NODE_F + ECCPA_C_PPHI][idx_node],
                        pa->node[ECCPA_NODE_F + ECCPA_C_ALPHA][idx_node], pa->node[ECCPA_NODE_F + ECCPA_C_BETA][idx_node],
                        NULL, 0.0, 0.0, F_th_mean, NULL);
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
      domega[3][idx_th][idx_node] = mc.omega[idx_th] - pa->omega[idx_th] - domega[1][idx_th][idx_node] - domega[2][idx_th][idx_node];
      dF_th[3][idx_th][idx_node]  = (F_th_disp[idx_th] - F_th_mean[idx_th]) - dF_th[2][idx_th][idx_node];
      sum_th[idx_th] += (domega[3][idx_th][idx_node] + dF_th[3][idx_th][idx_node])*dt;
    }
  }
  for (int mu = 0; mu < ECCPA_C_N; mu++) mean_dF[3][mu] = sum_dF[mu]/P_r;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) Fbar_th[3][idx_th] = sum_th[idx_th]/P_r;
  return 0;
}

/**
 * Function: eob_eccpa_rates_higher
 * --------------------------------
 *   Higher-order rates and oscillating parts of App. B on mean orbit, up to orders needed.
 *   Each order ord takes a displaced pass for dF^(ord) and Fbar^(ord), then D^(ord-1) of
 *   first-order parts, Eq. (B3), then sources S^(ord), Eq. (B2).
 *   S^(3) terms that need neighbouring checkpoints are added in eob_eccpa_corr_build.
 *   With rates, pa->Fbar = Fbar^(1) + Fbarcorr; c~(2), theta~(2), S^(3) go to pa->mean_node.
 *
 *   @param[in]     pphi, alpha, beta : state
 *   @param[in]     rates : 1 for rates, 0 for c~(2) and theta~(2) only
 *   @param[in]     dyn   : Dynamics structure
 *   @param[in,out] pa    : struct
 *   @return  0 on success
 */
int eob_eccpa_rates_higher(PostAdDynamics *pa, double pphi, double alpha, double beta, int rates,
                           Dynamics *dyn)
{
  const double dpphi_rel_osc = 1e-4;   /* relative step of D^(1), D^(2) */
  for (int mu = 0; mu < ECCPA_C_N; mu++) pa->Fbarcorr[mu] = pa->Fbar2[mu] = 0.0;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->Fbar2_th[idx_th] = 0.0;
  pa->s3_ok = 0;
  /* needed by map and rate orders */
  const int map = EOBPars->postadiabatic_dynamics_ecc_map, rate = EOBPars->postadiabatic_dynamics_ecc_rate;
  const int ord_max = (rates && (rate >= 3 || map >= 3)) ? 3 : 2;
  /* want_S[ord] = 1 if S^(ord) is needed; S^(3) is dropped if a third-order piece can't be built */
  int want_S[ECCPA_ORDER_MAX+1] = { 0, 0, !rates || map >= 2 || rate >= 3, rates && map >= 3 };
  if (eob_eccpa_osc1(pa, pphi, alpha, beta, 0, dyn)) return 1;
  const int nnodes = pa->osc1_nnodes;
  if (nnodes < 4) return 0;                       /* nothing to displace against */

  const double P_r = pa->P_r, n_rad = pa->omega[ECCPA_TH_LAMBDA_MEAN];
  const double r_a = sqrt(alpha*alpha + beta*beta);
  const double cbar[ECCPA_C_N] = { pphi, alpha, beta };
  /* Fbar[ord] = Fbar^(ord) */
  double Fbar[ECCPA_ORDER_MAX+1][ECCPA_C_N] = {{ 0.0 }};
  for (int mu = 0; mu < ECCPA_C_N; mu++) Fbar[1][mu] = pa->Fbar[mu];

  /* neighbours and displaced states in pa_nbr, pa keeps mean state */
  PostAdDynamics *pa_nbr = NULL;
  if (PostAdDynamics_alloc(&pa_nbr, 1)) return 1;
  pa_nbr->nmax = pa->nmax;
  int status = 1;

  /* Lambdabar at each node; neighbours are compared at same Lambdabar */
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    double T;
    eccpa_Tmap(&pa->map_coefs, r_a, 2.0*Pi*(idx_node + 0.5)/nnodes, &T, NULL);
    pa->mean_node[ECCPA_MEAN_NODE_LAM][idx_node] = pa->node[ECCPA_NODE_X][idx_node] + T;
  }

  /* map coefs of displaced states from a 6-orb stencil in (pphi, U) */
  double hst_pphi = 0.0, hst_ra2 = 0.0;
  pa->map_coefs_fd_ra2 = r_a*r_a;
  for (int idx_node = 0; idx_node < nnodes; idx_node++) {
    const double abs_dpphi = fabs(pa->ctilde1[ECCPA_C_PPHI][idx_node]);
    const double abs_dz = fabs(pa->ctilde1[ECCPA_C_ALPHA][idx_node])
                    + fabs(pa->ctilde1[ECCPA_C_BETA][idx_node]);
    if (abs_dpphi > hst_pphi) hst_pphi = abs_dpphi;
    if (abs_dz > hst_ra2) hst_ra2 = abs_dz;
  }
  hst_ra2 = 2.0*r_a*hst_ra2 + hst_ra2*hst_ra2;                       /* largest change of U, not of |z| */
  if (!(hst_pphi > 0.0)) hst_pphi = dpphi_rel_osc*fabs(pphi);
  if (!(hst_ra2 > 0.0)) hst_ra2 = dpphi_rel_osc*pa->map_coefs_fd_ra2;
  /* r_a < displacements: centre stencil at U0 = hst_ra2 */
  if (!(pa->map_coefs_fd_ra2 - hst_ra2 > 0.0)) {
    pa->map_coefs_fd_ra2 = hst_ra2;
    hst_ra2 *= 0.5;
  }
  if (!(hst_ra2 > 0.0)) goto out;                     /* nothing to build a stencil on */
  const double r_a_centre = sqrt(pa->map_coefs_fd_ra2);          /* r_a at centre of stencil */
  pa->map_coefs_fd_h_pphi = hst_pphi; pa->map_coefs_fd_h_ra2 = hst_ra2;
  /* six orbits in order of MAPFD_*; periastron along alpha, since coefficients
     don't depend on w */
  const double pphi_stencil[ECCPA_MAPFD_N]  = { pphi, pphi + hst_pphi, pphi - hst_pphi, pphi, pphi, pphi + hst_pphi };
  const double r_a_stencil[ECCPA_MAPFD_N] = { r_a_centre, r_a_centre, r_a_centre, sqrt(pa->map_coefs_fd_ra2 + hst_ra2),
                                  sqrt(pa->map_coefs_fd_ra2 - hst_ra2), sqrt(pa->map_coefs_fd_ra2 + hst_ra2) };
  for (int idx_st = 0; idx_st < ECCPA_MAPFD_N; idx_st++)
    if (eccpa_cons_map_coefs_of_orbit(pa, pphi_stencil[idx_st], r_a_stencil[idx_st], r_a_stencil[idx_st], 0.0, ECCPA_ORB_AUX, nnodes, dyn,
                                      &pa->map_coefs_fd[idx_st]))
      goto out;

  /* [ord] of dF of rates, of frequencies, of angle rates, and of sources of Eq. (B2), on nodes */
  double dF[ECCPA_ORDER_MAX+1][ECCPA_C_N][ECCPA_NODES_DIM], S[ECCPA_ORDER_MAX+1][ECCPA_C_N][ECCPA_NODES_DIM];
  double domega[ECCPA_ORDER_MAX+1][ECCPA_TH_N][ECCPA_NODES_DIM], dF_th[ECCPA_ORDER_MAX+1][ECCPA_TH_N][ECCPA_NODES_DIM];
  double S_th[ECCPA_ORDER_MAX+1][ECCPA_TH_N][ECCPA_NODES_DIM];
  /* [ord] of time average of dF and of Fbar^(ord)_theta */
  double mean_dF[ECCPA_ORDER_MAX+1][ECCPA_C_N], Fbar_th[ECCPA_ORDER_MAX+1][ECCPA_TH_N];
  /* first order written as higher ones, S^(1) = F - Fbar^(1), domega^(1) = omega_,mu c~(1) */
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
    Fbar_th[1][idx_th] = pa->Fbar_th[idx_th];
    for (int idx_node = 0; idx_node < nnodes; idx_node++) {
      domega[1][idx_th][idx_node] = eccpa_dfreq(pa->domega_dpphi[idx_th], pa->domega_dra2[idx_th], alpha, beta,
                                            pa->ctilde1[ECCPA_C_PPHI][idx_node],
                                            pa->ctilde1[ECCPA_C_ALPHA][idx_node],
                                            pa->ctilde1[ECCPA_C_BETA][idx_node]);
      S_th[1][idx_th][idx_node] = domega[1][idx_th][idx_node] + pa->F_th[idx_th][idx_node] - Fbar_th[1][idx_th];
    }
  }
  for (int mu = 0; mu < ECCPA_C_N; mu++)
    for (int idx_node = 0; idx_node < nnodes; idx_node++) S[1][mu][idx_node] = pa->node[ECCPA_NODE_F + mu][idx_node] - Fbar[1][mu];

  const double scale[ECCPA_C_N] = { fabs(pphi), pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C], pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C] };
  double dX1[ECCPA_NODES_DIM];

  for (int ord = 2; ord <= ord_max; ord++) {
    /* displaced pass gives dF^(ord), domega^(ord) on nodes and Fbar^(ord)_theta, Eq. (B1) */
    if (ord == 2) {
      if (eob_eccpa_dF_order2(pa, pa_nbr, pphi, alpha, beta, nnodes, dyn, dX1, dF, domega, dF_th, mean_dF, Fbar_th)) goto out;
    } else {
      if (eob_eccpa_dF_order3(pa, pa_nbr, pphi, alpha, beta, nnodes, want_S[ord], dyn, dX1,
                              dF, domega, dF_th, mean_dF, Fbar_th)) goto out;
    }
    /* Fbar^(ord), z part by same convolution as first order */
    Fbar[ord][ECCPA_C_PPHI] = mean_dF[ord][ECCPA_C_PPHI];
    if (rates)
      eccpa_convolve(dF[ord][ECCPA_C_ALPHA], dF[ord][ECCPA_C_BETA], pa->node[ECCPA_NODE_X], nnodes, pa->kappa_re, pa->kappa_im,
                     alpha, beta, n_rad, &Fbar[ord][ECCPA_C_ALPHA], &Fbar[ord][ECCPA_C_BETA]);
    if (!want_S[ord]) continue;

    /* D^(ord-1) of first-order parts, Eq. (B3), centred diffs along Fbar^(ord-1).
       D^(1) steps pphi by dpphi_rel_osc; D^(2)'s step: largest relative change of three
       elements is dpphi_rel_osc */
    double Dc[ECCPA_C_N][ECCPA_NODES_DIM] = {{ 0.0 }}, Dth[ECCPA_TH_N][ECCPA_NODES_DIM] = {{ 0.0 }};
    double h = 0.0;
    if (ord == 2) {
      if (Fbar[1][ECCPA_C_PPHI] != 0.0) h = dpphi_rel_osc*fabs(pphi)/Fbar[1][ECCPA_C_PPHI];
    } else {
      double rel = 0.0;
      for (int mu = 0; mu < ECCPA_C_N; mu++)
        if (fabs(Fbar[ord-1][mu])/scale[mu] > rel) rel = fabs(Fbar[ord-1][mu])/scale[mu];
      if (rel > 0.0) h = dpphi_rel_osc/rel;
    }
    for (int sg = 0; h != 0.0 && sg < 2; sg++) {
      /* neighbour state */
      const double sign = sg ? -1.0 : 1.0;
      double c_nbr[ECCPA_C_N];
      for (int mu = 0; mu < ECCPA_C_N; mu++) c_nbr[mu] = cbar[mu] + sign*h*Fbar[ord-1][mu];
      /* its first-order parts on same N nodes, checked because a wrong derivative gives a
         plausible higher-order rate, not an error */
      if (eob_eccpa_osc1(pa_nbr, c_nbr[ECCPA_C_PPHI], c_nbr[ECCPA_C_ALPHA], c_nbr[ECCPA_C_BETA], nnodes, dyn)
          || pa_nbr->osc1_nnodes != nnodes) {
        if (ord == 2) goto out;
        want_S[ord] = 0;
        break;
      }
      const double r_a_nbr = sqrt(c_nbr[ECCPA_C_ALPHA]*c_nbr[ECCPA_C_ALPHA] + c_nbr[ECCPA_C_BETA]*c_nbr[ECCPA_C_BETA]);
      const double peri_nbr  = eccpa_peri_angle(c_nbr[ECCPA_C_ALPHA], c_nbr[ECCPA_C_BETA]);
      const double cw = cos(peri_nbr), sw = sin(peri_nbr);
      for (int idx_node = 0; idx_node < nnodes; idx_node++) {
        /* at node's Lambdabar */
        const double X_nbr = eccpa_X_of_Lam(&pa_nbr->map_coefs, r_a_nbr, peri_nbr, pa->mean_node[ECCPA_MEAN_NODE_LAM][idx_node],
                                            pa->node[ECCPA_NODE_X][idx_node]);
        double osc1_nbr[ECCPA_OSC_N];
        eccpa_osc1_at(pa_nbr, X_nbr - peri_nbr, osc1_nbr);
        double ctilde1_nbr[ECCPA_C_N];
        ctilde1_nbr[ECCPA_C_PPHI] = osc1_nbr[ECCPA_OSC_PPHI];
        eccpa_from_peri(osc1_nbr[ECCPA_OSC_Z_RE], osc1_nbr[ECCPA_OSC_Z_IM], cw, sw, &ctilde1_nbr[ECCPA_C_ALPHA], &ctilde1_nbr[ECCPA_C_BETA]);
        /* centred difference */
        for (int mu = 0; mu < ECCPA_C_N; mu++) Dc[mu][idx_node] += sign*ctilde1_nbr[mu]/(2.0*h);
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) Dth[idx_th][idx_node] += sign*osc1_nbr[ECCPA_OSC_TH + idx_th]/(2.0*h);
      }
    }
    if (!want_S[ord]) continue;

    /* S^(ord), Eq. (B2). Derivative of an oscillating part along Lambdabar is its source
       over n, so lower sources come with Fbar_Lambda of complementary order */
    for (int mu = 0; mu < ECCPA_C_N; mu++)
      for (int idx_node = 0; idx_node < nnodes; idx_node++) {
        S[ord][mu][idx_node] = dF[ord][mu][idx_node] - mean_dF[ord][mu] - Dc[mu][idx_node];
        for (int low = 1; low < ord; low++)
          S[ord][mu][idx_node] -= S[low][mu][idx_node]/n_rad*Fbar_th[ord-low][ECCPA_TH_LAMBDA_MEAN];
      }
    /* c~(2) and with it omega_,mu c~(2), rest of domega^(2), Eq. (B5).
       sources average to zero by construction, so primitive only removes roundoff. */
    if (ord == 2) {
      for (int mu = 0; mu < ECCPA_C_N; mu++)
        eccpa_osc_primitive(S[2][mu], pa->node[ECCPA_NODE_DTDX], nnodes, P_r, pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + mu]);
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
        for (int idx_node = 0; idx_node < nnodes; idx_node++)
          domega[2][idx_th][idx_node] += eccpa_dfreq(pa->domega_dpphi[idx_th], pa->domega_dra2[idx_th], alpha, beta,
                                                 pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_PPHI][idx_node],
                                                 pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_ALPHA][idx_node],
                                                 pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_BETA][idx_node]);
    }
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      for (int idx_node = 0; idx_node < nnodes; idx_node++) {
        S_th[ord][idx_th][idx_node] = domega[ord][idx_th][idx_node] + dF_th[ord][idx_th][idx_node] - Fbar_th[ord][idx_th]
                                      - Dth[idx_th][idx_node];
        for (int low = 1; low < ord; low++)
          S_th[ord][idx_th][idx_node] -= S_th[low][idx_th][idx_node]/n_rad*Fbar_th[ord-low][ECCPA_TH_LAMBDA_MEAN];
      }

    /* theta~(2), Eq. (B5); S^(3) is kept, its primitive is taken at checkpoints */
    if (ord == 2) {
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
        eccpa_osc_primitive(S_th[2][idx_th], pa->node[ECCPA_NODE_DTDX], nnodes, P_r, pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + idx_th]);
    } else {
      for (int idx_node = 0; idx_node < nnodes; idx_node++) {
        for (int mu = 0; mu < ECCPA_C_N; mu++) pa->mean_node[ECCPA_MEAN_NODE_S3_C + mu][idx_node] = S[3][mu][idx_node];
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
          pa->mean_node[ECCPA_MEAN_NODE_S3_TH + idx_th][idx_node] = S_th[3][idx_th][idx_node];
      }
      pa->s3_ok = 1;
    }
  }

  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->Fbar2_th[idx_th] = Fbar_th[2][idx_th];
  if (rates)
    for (int mu = 0; mu < ECCPA_C_N; mu++) pa->Fbar2[mu] = Fbar[2][mu];
  /* add to first-order rates */
  for (int mu = 0; mu < ECCPA_C_N; mu++) {
    for (int ord = 2; ord <= ord_max; ord++) pa->Fbarcorr[mu] += rates ? Fbar[ord][mu] : 0.0;
    pa->Fbar[mu] = Fbar[1][mu] + pa->Fbarcorr[mu];
  }
  pa->dc_dpphi[ECCPA_C_ALPHA] = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_ALPHA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;
  pa->dc_dpphi[ECCPA_C_BETA] = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_BETA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;
  status = 0;
out:
  PostAdDynamics_free(&pa_nbr);
  return status;
}

/**
 * Function: eob_eccpa_corr_build
 * ------------------------------
 *   Higher-order corrections at checkpoints of LO evolution (App. C); at map order 3,
 *   a second loop builds c~(3).
 *
 *   @param[in,out] pa  : first evolution; corrections into pa->ckpt_*, corr2_*, corr3_*
 *   @param[in]     nsamples : number of samples
 *   @param[in]     dyn : Dynamics structure
 *   @return  0 if enough checkpoints were built
 */
int eob_eccpa_corr_build(PostAdDynamics *pa, int nsamples, Dynamics *dyn)
{
  pa->ckpt_n = 0;
  pa->corr3_n = 0;
  if (nsamples < 2) return 1;
  const int ckpt_every = 16;   /* evolution samples per checkpoint */
  int n_ckpt = nsamples/ckpt_every;
  if (n_ckpt < 12) n_ckpt = 12;
  if (n_ckpt > ECCPA_CKPT_MAX) n_ckpt = ECCPA_CKPT_MAX;
  if (n_ckpt > nsamples) n_ckpt = nsamples;

  int nckpt3 = 0;                                /* checkpoints that carry third order */
  for (int idx_ckpt = 0; idx_ckpt < n_ckpt; idx_ckpt++) {
    const int idx_sample = (n_ckpt == 1) ? 0 : (int) ((double) idx_ckpt*(nsamples - 1)/(n_ckpt - 1) + 0.5);
    const double pphi  = pa->data[ECCPA_EVO_PPHI][idx_sample];
    const double alpha_k = pa->data[ECCPA_EVO_ALPHA][idx_sample], beta_k = pa->data[ECCPA_EVO_BETA][idx_sample];
    /* first-order rates = Fbar - Fbarcorr; first failed checkpoint ends list */
    if (eob_eccpa_rates_higher(pa, pphi, alpha_k, beta_k, 1, dyn)) break;   /* rest of evolution uses last checkpoint */
    const double Fbar1_pphi = pa->Fbar[ECCPA_C_PPHI] - pa->Fbarcorr[ECCPA_C_PPHI];
    /* Rate order 3 stores whole correction, rate order 2 second order alone */
    const double *corr = (EOBPars->postadiabatic_dynamics_ecc_rate >= 3) ? pa->Fbarcorr : pa->Fbar2;

    pa->ckpt_pphi[pa->ckpt_n]    = pphi;
    pa->corr2_rel_pphi[pa->ckpt_n] = (Fbar1_pphi != 0.0) ? corr[ECCPA_C_PPHI]/Fbar1_pphi : 0.0;
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      pa->corr2_relth[idx_th][pa->ckpt_n] = (pa->omega[idx_th] != 0.0) ? pa->Fbar2_th[idx_th]/pa->omega[idx_th] : 0.0;
    /* z correction divided by z (times conj(z)/|z|^2), so it can be interpolated and is
       proportional to z when multiplied back. */
    {
      const double corr_alpha = corr[ECCPA_C_ALPHA], corr_beta = corr[ECCPA_C_BETA];
      const double ra2 = alpha_k*alpha_k + beta_k*beta_k;
      pa->corr2_zr[pa->ckpt_n] = (ra2 > 0.0) ? ( corr_alpha*alpha_k + corr_beta*beta_k)/ra2 : 0.0;
      pa->corr2_zi[pa->ckpt_n] = (ra2 > 0.0) ? (-corr_alpha*beta_k + corr_beta*alpha_k)/ra2 : 0.0;
    }
    /* Fourier coefficients of c~(2), Lambda~(2), lambda~(2) at this checkpoint, z parts measured
       from periastron; only a map of order 2 or more reads them */
    if (EOBPars->postadiabatic_dynamics_ecc_map >= 2) {
      const int nnodes = pa->nnodes;
      double z_re[ECCPA_NODES_DIM], z_im[ECCPA_NODES_DIM];
      eccpa_to_peri(pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_ALPHA], pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_BETA], nnodes, alpha_k, beta_k,
                    z_re, z_im);
      const double *src[ECCPA_OSC_N] = { pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_PPHI], z_re, z_im,
                                   pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + ECCPA_TH_LAMBDA_MEAN],
                                   pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + ECCPA_TH_AZIMUTH] };
      for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
        eccpa_osc_coefs_to_corr(src[idx_osc], nnodes, pa->corr2_osc_coef[idx_osc], pa->ckpt_n);
    }
    if (EOBPars->postadiabatic_dynamics_ecc_map >= 3 && pa->s3_ok) {
      const int idx_ckpt_new = pa->ckpt_n, nnodes = pa->nnodes;
      pa->corr3_nnodes[idx_ckpt_new] = nnodes;  pa->corr3_isample[idx_ckpt_new] = idx_sample;
      pa->corr3_Fbar1_pphi[idx_ckpt_new] = Fbar1_pphi;  pa->corr3_Pr[idx_ckpt_new] = pa->P_r;
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) {
        pa->corr3_domega_dpphi[idx_th][idx_ckpt_new] = pa->domega_dpphi[idx_th];
        pa->corr3_domega_dra2[idx_th][idx_ckpt_new] = pa->domega_dra2[idx_th];
      }
      for (int idx_node = 0; idx_node < nnodes; idx_node++) {
        for (int mu = 0; mu < ECCPA_C_N; mu++)
          pa->corr3_src_c[mu][idx_ckpt_new][idx_node] = pa->mean_node[ECCPA_MEAN_NODE_S3_C + mu][idx_node];
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
          pa->corr3_src_th[idx_th][idx_ckpt_new][idx_node] = pa->mean_node[ECCPA_MEAN_NODE_S3_TH + idx_th][idx_node];
        pa->corr3_X[idx_ckpt_new][idx_node]    = pa->node[ECCPA_NODE_X][idx_node];
        pa->corr3_dtdX[idx_ckpt_new][idx_node] = pa->node[ECCPA_NODE_DTDX][idx_node];
        pa->corr3_Lam[idx_ckpt_new][idx_node]  = pa->mean_node[ECCPA_MEAN_NODE_LAM][idx_node];
      }
      nckpt3++;
    }
    pa->ckpt_n++;
  }

  /* At least three quarters of checkpoints must have been built; with fewer, cubic
     interpolation would span too much of inspiral. */
  const int ok2 = (pa->ckpt_n >= 2 && pa->ckpt_n >= (3*n_ckpt + 3)/4);

  /* third-order map: second loop over checkpoints */
  if (ok2 && EOBPars->postadiabatic_dynamics_ecc_map >= 3 && nckpt3 == pa->ckpt_n && pa->ckpt_n >= 3) {
    const int nckpt = pa->ckpt_n, nstencil = (nckpt >= 4) ? 4 : nckpt;
    for (int idx_ckpt = 0; idx_ckpt < nckpt; idx_ckpt++) {
      const int nnodes_k = pa->corr3_nnodes[idx_ckpt], idx_sample_k = pa->corr3_isample[idx_ckpt];
      int idx_ckpt0 = idx_ckpt - 1;
      if (idx_ckpt0 < 0) idx_ckpt0 = 0;
      if (idx_ckpt0 > nckpt - nstencil) idx_ckpt0 = nckpt - nstencil;
      double dwgt[4];
      for (int idx_st = 0; idx_st < nstencil; idx_st++) {                     /* d/dJ of q-th Lagrange weight at J_k */
        double sum = 0.0;
        for (int idx_st2 = 0; idx_st2 < nstencil; idx_st2++) {
          if (idx_st2 == idx_st) continue;
          double prod = 1.0/(pa->ckpt_pphi[idx_ckpt0+idx_st] - pa->ckpt_pphi[idx_ckpt0+idx_st2]);
          for (int idx_st3 = 0; idx_st3 < nstencil; idx_st3++)
            if (idx_st3 != idx_st && idx_st3 != idx_st2)
              prod *= (pa->ckpt_pphi[idx_ckpt] - pa->ckpt_pphi[idx_ckpt0+idx_st3])
                      /(pa->ckpt_pphi[idx_ckpt0+idx_st] - pa->ckpt_pphi[idx_ckpt0+idx_st3]);
          sum += prod;
        }
        dwgt[idx_st] = sum;
      }
      double src3_c[ECCPA_C_N][ECCPA_NODES_DIM], ctilde3[ECCPA_C_N][ECCPA_NODES_DIM];
      double src3_th[ECCPA_TH_N][ECCPA_NODES_DIM], thtilde3[ECCPA_TH_N][ECCPA_NODES_DIM];
      /* Lambda map and periastron direction of stencil orbits */
      EccMapCoefs map_coefs_q[4];
      double r_a_q[4], peri_q[4], cos_peri_q[4], sin_peri_q[4];
      for (int idx_st = 0; idx_st < nstencil; idx_st++) {
        const int idx_sample_q = pa->corr3_isample[idx_ckpt0 + idx_st];
        memset(&map_coefs_q[idx_st], 0, sizeof map_coefs_q[idx_st]);
        map_coefs_q[idx_st].nharm = pa->evo_nharm[idx_sample_q];
        for (int idx_harm = 1; idx_harm <= map_coefs_q[idx_st].nharm; idx_harm++)
          for (int idx_cs = 0; idx_cs < 2; idx_cs++)
            map_coefs_q[idx_st].kappa[ECCPA_TH_LAMBDA_MEAN][idx_cs][idx_harm] =
              pa->evo_kappa[ECCPA_TH_LAMBDA_MEAN][idx_cs][idx_harm][idx_sample_q];
        const double alpha_q = pa->data[ECCPA_EVO_ALPHA][idx_sample_q], beta_q = pa->data[ECCPA_EVO_BETA][idx_sample_q];
        r_a_q[idx_st] = sqrt(alpha_q*alpha_q + beta_q*beta_q);  peri_q[idx_st] = eccpa_peri_angle(alpha_q, beta_q);
        cos_peri_q[idx_st] = cos(peri_q[idx_st]);  sin_peri_q[idx_st] = sin(peri_q[idx_st]);
      }
      for (int idx_node = 0; idx_node < nnodes_k; idx_node++) {
        /* d/dpphi of c~(2) and theta~(2) */
        double dct2[ECCPA_C_N] = { 0.0, 0.0, 0.0 }, dtht2[ECCPA_TH_N] = { 0.0, 0.0 };
        for (int idx_st = 0; idx_st < nstencil; idx_st++) {
          const int idx_ckpt_q = idx_ckpt0 + idx_st;
          const double X_q = eccpa_X_of_Lam(&map_coefs_q[idx_st], r_a_q[idx_st], peri_q[idx_st], pa->corr3_Lam[idx_ckpt][idx_node],
                                            pa->corr3_X[idx_ckpt][idx_node]);
          const double chq = X_q - peri_q[idx_st];
          double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
          for (int idx_harm = 1; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++)
            { cosm[idx_harm] = cos(idx_harm*chq);  sinm[idx_harm] = sin(idx_harm*chq); }
          double osc2[ECCPA_OSC_N];
          for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) {
            osc2[idx_osc] = pa->corr2_osc_coef[idx_osc][0][0][idx_ckpt_q];
            for (int idx_harm = 1; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++)
              osc2[idx_osc] += pa->corr2_osc_coef[idx_osc][0][idx_harm][idx_ckpt_q]*cosm[idx_harm]
                            + pa->corr2_osc_coef[idx_osc][1][idx_harm][idx_ckpt_q]*sinm[idx_harm];
          }
          dct2[ECCPA_C_PPHI]  += dwgt[idx_st]*osc2[ECCPA_OSC_PPHI];
          double z_alpha, z_beta;
          eccpa_from_peri(osc2[ECCPA_OSC_Z_RE], osc2[ECCPA_OSC_Z_IM], cos_peri_q[idx_st], sin_peri_q[idx_st], &z_alpha, &z_beta);
          dct2[ECCPA_C_ALPHA] += dwgt[idx_st]*z_alpha;
          dct2[ECCPA_C_BETA]  += dwgt[idx_st]*z_beta;
          for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) dtht2[idx_th] += dwgt[idx_st]*osc2[ECCPA_OSC_TH + idx_th];
        }
        for (int mu = 0; mu < ECCPA_C_N; mu++)
          src3_c[mu][idx_node] = pa->corr3_src_c[mu][idx_ckpt][idx_node] - pa->corr3_Fbar1_pphi[idx_ckpt]*dct2[mu];
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
          src3_th[idx_th][idx_node] = pa->corr3_src_th[idx_th][idx_ckpt][idx_node] - pa->corr3_Fbar1_pphi[idx_ckpt]*dtht2[idx_th];
      }
      for (int mu = 0; mu < ECCPA_C_N; mu++)
        eccpa_osc_primitive(src3_c[mu], pa->corr3_dtdX[idx_ckpt], nnodes_k, pa->corr3_Pr[idx_ckpt], ctilde3[mu]);
      const double alpha_k = pa->data[ECCPA_EVO_ALPHA][idx_sample_k], beta_k = pa->data[ECCPA_EVO_BETA][idx_sample_k];
      for (int idx_node = 0; idx_node < nnodes_k; idx_node++)                       /* omega_,mu c~(3) */
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
          src3_th[idx_th][idx_node] += eccpa_dfreq(pa->corr3_domega_dpphi[idx_th][idx_ckpt], pa->corr3_domega_dra2[idx_th][idx_ckpt],
                                                   alpha_k, beta_k,
                                                   ctilde3[ECCPA_C_PPHI][idx_node], ctilde3[ECCPA_C_ALPHA][idx_node],
                                                   ctilde3[ECCPA_C_BETA][idx_node]);
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
        eccpa_osc_primitive(src3_th[idx_th], pa->corr3_dtdX[idx_ckpt], nnodes_k, pa->corr3_Pr[idx_ckpt], thtilde3[idx_th]);
      /* z parts measured from periastron, stored like c~(2) */
      double z_re[ECCPA_NODES_DIM], z_im[ECCPA_NODES_DIM];
      eccpa_to_peri(ctilde3[ECCPA_C_ALPHA], ctilde3[ECCPA_C_BETA], nnodes_k, alpha_k, beta_k, z_re, z_im);
      const double *srcs[ECCPA_OSC_N] = { ctilde3[ECCPA_C_PPHI], z_re, z_im, thtilde3[ECCPA_TH_LAMBDA_MEAN], thtilde3[ECCPA_TH_AZIMUTH] };
      for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
        eccpa_osc_coefs_to_corr(srcs[idx_osc], nnodes_k, pa->corr3_osc_coef[idx_osc], idx_ckpt);
    }
    pa->corr3_n = nckpt;
  }
  return ok2 ? 0 : 1;
}

/**
 * Function: eob_eccpa_corr_apply
 * ------------------------------
 *   Add checkpoint corrections, interpolated in pphi, to first-order rates.
 *   Also sets pa->Fbar2_th (angle-rate corrections, read by eccpa_store_sample).
 *
 *   @param[in]     corr_pa        : checkpoint corrections
 *   @param[in]     pphi, alpha, beta : state
 *   @param[in,out] pa             : rates
 */
void eob_eccpa_corr_apply(const PostAdDynamics *corr_pa, PostAdDynamics *pa,
                          double pphi, double alpha, double beta)
{
  if (corr_pa->ckpt_n < 2) return;

  double wgt[4];
  const int idx_start = eccpa_corr_weights(corr_pa, pphi, wgt);
  const double rel_pphi = eccpa_lag(wgt, idx_start, corr_pa->corr2_rel_pphi);
  const double z_re   = eccpa_lag(wgt, idx_start, corr_pa->corr2_zr);
  const double z_im   = eccpa_lag(wgt, idx_start, corr_pa->corr2_zi);

  pa->Fbar[ECCPA_C_PPHI] *= 1.0 + rel_pphi;
  pa->Fbar[ECCPA_C_ALPHA] += z_re*alpha - z_im*beta;                                       /* (zr + i zi) z */
  pa->Fbar[ECCPA_C_BETA] += z_re*beta  + z_im*alpha;
  pa->dc_dpphi[ECCPA_C_ALPHA]  = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_ALPHA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;
  pa->dc_dpphi[ECCPA_C_BETA]  = (pa->Fbar[ECCPA_C_PPHI] != 0.0) ? pa->Fbar[ECCPA_C_BETA]/pa->Fbar[ECCPA_C_PPHI] : 0.0;
  /* angle corrections are not part of z equations; eccpa_store_sample adds them to the
     stored angle rates */
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    pa->Fbar2_th[idx_th] = eccpa_lag(wgt, idx_start, corr_pa->corr2_relth[idx_th])*pa->omega[idx_th];
}

/**
 * Function: eob_eccpa_to_mean
 * ---------------------------
 *   Osculating -> mean elements, Eq. (B7), at map order of reconstruction.
 *
 *   @param[in]     pphi0, r_a, X0  : osculating state, periastron along +alpha
 *   @param[in]     phi0         : azimuth
 *   @param[in]     order        : map order
 *   @param[in]     dyn          : Dynamics structure
 *   @param[in,out] pa           : struct
 *   @param[out]    pphi_mean, alpha_mean, beta_mean : mean elements
 *   @param[out]    th_m         : mean angles Lambda, lambda
 *   @param[in]     corr         : checkpoint corrections, or NULL
 *   @return  0 on success, 1 if oscillating parts could not be built
 */
int eob_eccpa_to_mean(PostAdDynamics *pa, double pphi0, double r_a, double X0, double phi0,
                      int order, Dynamics *dyn,
                      double *pphi_mean, double *alpha_mean, double *beta_mean, double *th_m,
                      const PostAdDynamics *corr)
{
  *pphi_mean = pphi0; *alpha_mean = r_a; *beta_mean = 0.0; th_m[ECCPA_TH_LAMBDA_MEAN] = X0; th_m[ECCPA_TH_AZIMUTH] = phi0;

  /* Lambda = X + T(X), lambda = phi - V(X) on osculating orbit */
  if (eob_eccpa_osc1(pa, pphi0, r_a, 0.0, 0, dyn)) return 1;
  const EccMapCoefs *mco = &pa->map_coefs;   /* read before rates_higher below overwrites it */
  double T0;
  eccpa_Tmap(mco, r_a, X0, &T0, NULL);
  double th_p[ECCPA_TH_N];
  th_p[ECCPA_TH_LAMBDA_MEAN] = X0 + T0;
  th_p[ECCPA_TH_AZIMUTH]     = phi0 + eccpa_ksum(mco->kappa[ECCPA_TH_AZIMUTH][0], mco->kappa[ECCPA_TH_AZIMUTH][1],
                                                 mco->nharm, r_a, X0, NULL);
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) th_m[idx_th] = th_p[idx_th];
  /* one pass at first order, a second with higher orders */
  const int use_corr = (corr && order >= 3 && corr->corr3_n >= 2);
  /* Fourier coefficients of c~(2) (first ECCPA_C_N rows) and theta~(2) (next ECCPA_TH_N), at order 2 */
  double q2a[ECCPA_C_N + ECCPA_TH_N][ECCPA_HARMONICS_MAX+1], q2b[ECCPA_C_N + ECCPA_TH_N][ECCPA_HARMONICS_MAX+1];
  double X_mean = X0;
  for (int stage = 0; stage < (order < 2 ? 1 : 2); stage++) {
    if (stage && !use_corr) {
      /* starting an order-2 evolution from first-order mean elements would be inconsistent, so
         fail instead */
      if (eob_eccpa_rates_higher(pa, *pphi_mean, *alpha_mean, *beta_mean, 0, dyn)) return 1;
      /* second-order parts fitted once, where they were built */
      for (int mu = 0; mu < ECCPA_C_N; mu++)
        eccpa_osc_coefs(pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + mu], pa->nnodes, q2a[mu], q2b[mu]);
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
        eccpa_osc_coefs(pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + idx_th], pa->nnodes, q2a[ECCPA_C_N + idx_th], q2b[ECCPA_C_N + idx_th]);
    }
    for (int it = 0; it < 4; it++) {
      /* first-order parts at current mean elements; very first pass reuses build
         above */
      if ((stage || it) && eob_eccpa_osc1(pa, *pphi_mean, *alpha_mean, *beta_mean, 0, dyn)) break;
      const double r_a_mean = sqrt(*alpha_mean * *alpha_mean + *beta_mean * *beta_mean);
      const double peri_mean  = eccpa_peri_angle(*alpha_mean, *beta_mean);
      /* X_m on current mean orbit */
      X_mean = eccpa_X_of_Lam(&pa->map_coefs, r_a_mean, peri_mean, th_m[ECCPA_TH_LAMBDA_MEAN], X_mean);
      const double chi = X_mean - peri_mean;
      double osc1[ECCPA_OSC_N];
      eccpa_osc1_at(pa, chi, osc1);
      /* checkpoint z parts are from periastron, mean_node ones in (alpha, beta) */
      double dpphi = pphi0 - osc1[ECCPA_OSC_PPHI], z_re = osc1[ECCPA_OSC_Z_RE], z_im = osc1[ECCPA_OSC_Z_IM];
      double osc2_alpha = 0.0, osc2_beta = 0.0;
      double th_new[ECCPA_TH_N];
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) th_new[idx_th] = th_p[idx_th] - osc1[ECCPA_OSC_TH + idx_th];
      if (stage && use_corr) {
        for (int ord = 2; ord <= 3; ord++) {
          double osc[ECCPA_OSC_N];
          eccpa_osc2_at(corr, ord, *pphi_mean, chi, osc);
          dpphi -= osc[ECCPA_OSC_PPHI]; z_re += osc[ECCPA_OSC_Z_RE]; z_im += osc[ECCPA_OSC_Z_IM];
          for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) th_new[idx_th] -= osc[ECCPA_OSC_TH + idx_th];
        }
      } else if (stage) {
        dpphi -= eccpa_csum(q2a[ECCPA_C_PPHI], q2b[ECCPA_C_PPHI], ECCPA_HARMONICS_MAX, chi);
        osc2_alpha  = eccpa_csum(q2a[ECCPA_C_ALPHA], q2b[ECCPA_C_ALPHA], ECCPA_HARMONICS_MAX, chi);
        osc2_beta  = eccpa_csum(q2a[ECCPA_C_BETA], q2b[ECCPA_C_BETA], ECCPA_HARMONICS_MAX, chi);
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
          th_new[idx_th] -= eccpa_csum(q2a[ECCPA_C_N + idx_th], q2b[ECCPA_C_N + idx_th], ECCPA_HARMONICS_MAX, chi);
      }
      double z_alpha, z_beta;
      eccpa_from_peri(z_re, z_im, cos(peri_mean), sin(peri_mean), &z_alpha, &z_beta);
      dpphi -= *pphi_mean;
      const double dalpha = r_a - z_alpha - osc2_alpha - *alpha_mean;
      const double dbeta =     - z_beta - osc2_beta - *beta_mean;
      *pphi_mean += dpphi;
      *alpha_mean += dalpha;
      *beta_mean += dbeta;
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) th_m[idx_th] = th_new[idx_th];
      /* each pass shrinks step by a factor O(epsilon) */
      if (fabs(dpphi) + fabs(dalpha) + fabs(dbeta) < 1e-14*(fabs(pphi0) + r_a)) break;
    }
  }
  return 0;
}

/** Evolution */

/**
 * Function: eccpa_z_rhs
 * ---------------------
 *   d(alpha, beta)/du with u = pphi(0) - pphi. GSL_EBADFUNC if no bound orbit exists.
 */
static int eccpa_z_rhs(double u, const double y[], double dy[], void *params)
{
  EccEvoPar *par = (EccEvoPar *) params;
  /* GSL evaluates accepted end point of a step again as start of next, so dy is reused
     (pa still holds that evaluation) */
  if (par->last_ok && u == par->last_u && y[0] == par->last_y[0] && y[1] == par->last_y[1]) {
    dy[0] = par->last_dy[0];  dy[1] = par->last_dy[1];
    return GSL_SUCCESS;
  }
  par->last_ok = 0;
  const double pphi = par->pphi0 - u;
  PostAdDynamics *pa = par->pa;
  const int status = eob_eccpa_rates(pa, pphi, y[0], y[1], 0, par->dyn);
  /* in second pass, add higher-order corrections from checkpoints */
  if (!status && par->corr) eob_eccpa_corr_apply(par->corr, pa, pphi, y[0], y[1]);
  if (pphi <= 0.0 || status
      || !(pa->Fbar[ECCPA_C_PPHI] < 0.0) || !isfinite(pa->Fbar[ECCPA_C_ALPHA]) || !isfinite(pa->Fbar[ECCPA_C_BETA])) {
    dy[0] = dy[1] = 0.0;
    return GSL_EBADFUNC;
  }
  par->last_FbarE = pa->FbarE;
  par->last_Fbar_pphi = pa->Fbar[ECCPA_C_PPHI];
  par->last_dc_dpphi[ECCPA_C_ALPHA] = pa->dc_dpphi[ECCPA_C_ALPHA]; par->last_dc_dpphi[ECCPA_C_BETA] = pa->dc_dpphi[ECCPA_C_BETA];
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) par->last_omega[idx_th] = pa->omega[idx_th];
  par->last_adiab = pa->adiab;
  par->last_N = pa->nnodes;
  /* d/du = -d/dpphi. pphi must keep decreasing (Fbar[ECCPA_C_PPHI] < 0, checked above, also false for
     NaN), so dz/du has sign of zdot. */
  dy[0] = -pa->dc_dpphi[ECCPA_C_ALPHA];
  dy[1] = -pa->dc_dpphi[ECCPA_C_BETA];
  par->last_u = u;  par->last_y[0] = y[0];  par->last_y[1] = y[1];  par->last_dy[0] = dy[0];  par->last_dy[1] = dy[1];
  par->last_ok = 1;
  return GSL_SUCCESS;
}

/**
 * Function: eccpa_store_sample
 * ----------------------------
 *   Store evolution sample q after an accepted step: state, rates, what reconstruction interpolates
 *   (map coefs of T, V, first-order oscillating parts, averaged phase rates), and pa->rmin_last.
 *
 *   @return  0 on success, 1 if no orbit was found
 */
static int eccpa_store_sample(const EccEvoPar *par, double u, const double y[], int order,
                        int idx_sample)
{
  PostAdDynamics *pa = par->pa;
  const double pphi   = par->pphi0 - u;
  const double r_a = sqrt(y[0]*y[0] + y[1]*y[1]);
  if (eob_eccpa_cons_orbit(pa, pphi, r_a, par->dyn, ECCPA_ORB_CUR)) return 1;
  /* periastron of this sample, for rmin stop; ECCPA_ORB_CUR is overwritten below */
  pa->rmin_last = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C] - pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_A];

  pa->data[ECCPA_EVO_PPHI][idx_sample]  = pphi;
  pa->data[ECCPA_EVO_ALPHA][idx_sample] = y[0];
  pa->data[ECCPA_EVO_BETA][idx_sample]  = y[1];
  pa->data[ECCPA_EVO_DALPHA_DPPHI][idx_sample]  = par->last_dc_dpphi[ECCPA_C_ALPHA];
  pa->data[ECCPA_EVO_DBETA_DPPHI][idx_sample]  = par->last_dc_dpphi[ECCPA_C_BETA];
  pa->data[ECCPA_EVO_E][idx_sample]     = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E];
  pa->data[ECCPA_EVO_E_GEO][idx_sample] = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO];
  /* r_circ, H_rr, H_rrr depend on pphi only; r_c and c_ra seed r_c at osculating pphi and r_a.
     Reconstruction interpolates them */
  pa->data[ECCPA_EVO_RCIRC][idx_sample] = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_CIRC];
  pa->data[ECCPA_EVO_HRR][idx_sample]   = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_HRR];
  pa->data[ECCPA_EVO_HRRR][idx_sample]  = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_HRRR];
  pa->data[ECCPA_EVO_RC][idx_sample]    = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C];
  pa->data[ECCPA_EVO_C_RA][idx_sample]  = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_C_RA];
  pa->data[ECCPA_EVO_FBAR_PPHI][idx_sample]  = par->last_Fbar_pphi;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->data[ECCPA_EVO_OMEGA + idx_th][idx_sample] = par->last_omega[idx_th];
  pa->data[ECCPA_EVO_ADIAB][idx_sample] = par->last_adiab;
  pa->time[idx_sample] = 0.0;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    pa->data[ECCPA_EVO_TH + idx_th][idx_sample] = pa->data[ECCPA_EVO_FBAR_TH + idx_th][idx_sample] = 0.0;
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
    for (int idx_cs = 0; idx_cs < 2; idx_cs++)
      for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) pa->evo_osc1_coef[idx_osc][idx_cs][idx_harm][idx_sample] = 0.0;
  if (order < 1) {
    /* LO has no oscillating parts, but reconstruction still needs T and V, to get X from
       Lambda and phi from lambda. */
    EccMapCoefs map_coefs;
    /* RHS just sampled this orbit on these nodes */
    if (eccpa_cons_map_coefs(pa, ECCPA_ORB_CUR, pa->node[ECCPA_NODE_DTDX], pa->node[ECCPA_NODE_OMG], par->last_N, par->dyn, &map_coefs))
      return 1;   /* without T and V sample can't be stored, as at higher order */
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
      for (int idx_cs = 0; idx_cs < 2; idx_cs++)
        for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
          pa->evo_kappa[idx_th][idx_cs][idx_harm][idx_sample]    = map_coefs.kappa[idx_th][idx_cs][idx_harm];
          pa->evo_kappa_dra2[idx_th][idx_cs][idx_harm][idx_sample] = 0.0;   /* osculating = mean at LO */
        }
    pa->evo_nharm[idx_sample] = map_coefs.nharm;
    return 0;
  }

  /* if oscillating parts can't be built, sample can't be stored and evolution stops */
  if (eob_eccpa_osc1(pa, pphi, y[0], y[1], 0, par->dyn)) return 1;
  /* oscillating parts are built when map or rate needs them. phase order
     only decides whether their averaged phase rates enter phases. */
  if (EOBPars->postadiabatic_dynamics_ecc_phase >= 1)
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->data[ECCPA_EVO_FBAR_TH + idx_th][idx_sample] = pa->Fbar_th[idx_th];
  if (par->corr) {
    /* second-order phase rates come from checkpoint corrections. call also
       corrects z rates in pa, so it is outside phase-order test. */
    eob_eccpa_corr_apply(par->corr, pa, pphi, y[0], y[1]);
    if (EOBPars->postadiabatic_dynamics_ecc_phase >= 2)
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->data[ECCPA_EVO_FBAR_TH + idx_th][idx_sample] += pa->Fbar2_th[idx_th];
  }
  /* Map coefficients, and their derivative in U (one-sided difference with neighbour at
     U + dU). reconstruction uses it at osculating U. */
  const double idU = (pa->map_coefs_ra2_step != 0.0) ? 1.0/pa->map_coefs_ra2_step : 0.0;
  for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++)
    for (int idx_cs = 0; idx_cs < 2; idx_cs++)
      for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
        pa->evo_kappa[idx_th][idx_cs][idx_harm][idx_sample]    = pa->map_coefs.kappa[idx_th][idx_cs][idx_harm];
        pa->evo_kappa_dra2[idx_th][idx_cs][idx_harm][idx_sample] = (pa->map_coefs_ra2_nbr.kappa[idx_th][idx_cs][idx_harm]
                                                                    - pa->map_coefs.kappa[idx_th][idx_cs][idx_harm])*idU;
      }
  pa->evo_nharm[idx_sample] = pa->map_coefs.nharm;
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++)
    for (int idx_harm = 0; idx_harm <= ECCPA_HARMONICS_MAX; idx_harm++) {
      pa->evo_osc1_coef[idx_osc][0][idx_harm][idx_sample] = pa->osc1_coef[idx_osc].a[idx_harm];
      pa->evo_osc1_coef[idx_osc][1][idx_harm][idx_sample] = pa->osc1_coef[idx_osc].b[idx_harm];
    }

  return 0;
}

/**
 * Function: eob_eccpa_evolve
 * --------------------------
 *   Integrate z in pphi, Eq. (45), until a stopping condition of App. C.
 *
 *   @param[in,out] pa : samples in pa->time and pa->data
 *   @param[in]     pphi0, alpha0, beta0 : initial mean state
 *   @param[in]     order : order of oscillating parts; from 2 an LO pass places checkpoints
 *   @param[in]     dyn   : Dynamics structure
 *   @return  0 if evolution ran
 *
 *   At map order 3 ICs are redone from pa->ic_*, angle offsets into pa->ic_th_off (ic_valid = 2).
 */
int eob_eccpa_evolve(PostAdDynamics *pa, double pphi0, double alpha0, double beta0,
                     int order, Dynamics *dyn)
{
  const int max_out = pa->size;
  pa->n_samples = 0;
  if (max_out < 2) return 1;

  const double amax  = EOBPars->postadiabatic_dynamics_ecc_adiab;
  const double rmin  = EOBPars->postadiabatic_dynamics_ecc_rmin;

  const double hmax_rel = 0.01;   /* max step, fraction of pphi */

  EccEvoPar par;
  par.dyn = dyn; par.pa = pa; par.pphi0 = pphi0; par.corr = NULL; par.last_ok = 0;
  double y[2] = { alpha0, beta0 };
  double u = 0.0, dy0[2];

  /* from order 2: an LO pass places checkpoints, second interpolates them */
  if (order >= 2) {
    const int ran = !eob_eccpa_evolve(pa, pphi0, alpha0, beta0, 0, dyn);
    const int nsamples_lo  = pa->n_samples;
    /* At least four samples, which phase quadrature needs. With fewer stage is skipped
       anyway (App. C), so corrections are not worth computing. */
    const int ok1 = ran && nsamples_lo >= 4 && !eob_eccpa_corr_build(pa, nsamples_lo, dyn);
    /* second pass starts with no samples; corrections are already stored. */
    pa->n_samples = 0;
    if (!ok1) return 1;
    par.corr = pa;
    /* Redo osculating -> mean map of initial data at third order, now that the
       checkpoint corrections include third-order map. */
    if (EOBPars->postadiabatic_dynamics_ecc_map >= 3 && pa->corr3_n >= 2 && pa->ic_valid == 1) {
      double pphi_mean, alpha_mean, beta_mean, th_m[ECCPA_TH_N];
      if (!eob_eccpa_to_mean(pa, pa->ic_pphi0, pa->ic_r_a, pa->ic_X0, pa->ic_phi0, 3, dyn,
                             &pphi_mean, &alpha_mean, &beta_mean, th_m, pa)) {
        pphi0 = pphi_mean;  par.pphi0 = pphi_mean;  y[0] = alpha_mean;  y[1] = beta_mean;
        for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->ic_th_off[idx_th] = th_m[idx_th];
        pa->ic_valid = 2;
      }
    }
  }

  if (eccpa_z_rhs(0.0, y, dy0, &par) != GSL_SUCCESS || eccpa_store_sample(&par, u, y, order, 0)) return 1;
  pa->n_samples = 1;

  /* first step: fraction of pphi change over one RR time */
  const double step_first = 0.02;
  double step = step_first*fabs(par.last_Fbar_pphi)
             *fabs((pa->data[ECCPA_EVO_E][0] - 1.0/EOBPars->nu)/par.last_FbarE);
  if (!(step > 0.0) || step > hmax_rel*pphi0) step = hmax_rel*pphi0;
  const double u_end = pphi0;    /* pphi = 0 is never reached; a stopping condition comes first */

  /* abs tolerance relative to initial r_c */
  if (eob_eccpa_cons_orbit(pa, pphi0, sqrt(y[0]*y[0] + y[1]*y[1]), dyn, ECCPA_ORB_CUR)) return 1;
  const double atol = 1e-10*pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C];
  const double rtol = 1e-10;   /* evolution rel tolerance */

  gsl_odeiv2_system sys = { eccpa_z_rhs, NULL, 2, &par };
  /* rkf45: few RHS calls, no Jacobian */
  const gsl_odeiv2_step_type *step_type = gsl_odeiv2_step_rkf45;
  gsl_odeiv2_step    *stepper = gsl_odeiv2_step_alloc(step_type, 2);
  gsl_odeiv2_control *ct = gsl_odeiv2_control_y_new(atol, rtol);
  gsl_odeiv2_evolve  *ev = gsl_odeiv2_evolve_alloc(2);

  while (u < u_end) {
    double y_prev[2];
    memcpy(y_prev, y, sizeof y_prev);
    const double u_prev = u;
    const double adiab_prev = pa->data[ECCPA_EVO_ADIAB][pa->n_samples - 1];

    /* failed step (GSL_EBADFUNC if no bound orbit somewhere in it) stops at last sample */
    if (gsl_odeiv2_evolve_apply(ev, ct, stepper, &sys, &u, u_end, &step, y) != GSL_SUCCESS) break;
    /* Cap step, so phase quadrature has enough samples to interpolate rates
       between. With default tolerances GSL's own steps are smaller and this doesn't bind. */
    const double hmax = hmax_rel*(par.pphi0 - u);
    if (step > hmax) step = hmax;

    if (pa->n_samples >= max_out) break;
    par.last_ok = 0;   /* store_sample evaluates other orbits in pa */
    if (eccpa_store_sample(&par, u, y, order, pa->n_samples)) break;
    pa->n_samples++;

    const int idx_last = pa->n_samples - 1;
    if (rmin > 0.0 && pa->rmin_last < rmin) break;
    if (!(pa->data[ECCPA_EVO_ADIAB][idx_last] > amax)) continue;

    /* adiabaticity crossed amax in this step: regula falsi on log(adiab/amax) */
    const double span = u - u_prev;
    double f_lo = log(adiab_prev/amax), f_hi = log(pa->data[ECCPA_EVO_ADIAB][idx_last]/amax);
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 5; it++) {
      if (f_hi == f_lo) break;
      double frac_mid = lo - f_lo*(hi - lo)/(f_hi - f_lo);
      if (!(frac_mid > lo && frac_mid < hi)) frac_mid = 0.5*(lo + hi);
      if (eob_eccpa_rates(pa, par.pphi0 - (u_prev + span*frac_mid),
                          y_prev[0] + frac_mid*(y[0] - y_prev[0]),
                          y_prev[1] + frac_mid*(y[1] - y_prev[1]), 0, dyn)) {
        /* if there is no orbit at this t, move upper end down and try again; it can't
           be crossing */
        hi = frac_mid;
        f_hi = HUGE_VAL;
        continue;
      }
      const double f_mid = log(pa->adiab/amax);
      if (pa->adiab > amax) {
        hi = frac_mid;
        f_hi = f_mid;
      } else {
        lo = frac_mid;
        f_lo = f_mid;
      }
    }
    const double frac_cross = (fabs(f_lo) < fabs(f_hi)) ? lo : hi;
    const double cross_frac_min = 1e-2;   /* crossing this close (fraction of step) is taken at the previous sample */
    if (frac_cross < cross_frac_min) {
      /* crossing is at previous sample, or so close that a sample there would
         duplicate it: previous sample is handoff */
      pa->n_samples--;
    } else if (frac_cross < 1.0) {
      /* Integrate again from previous sample to crossing, so last state is a
         real solution and not an interpolation. */
      gsl_odeiv2_driver *dd = gsl_odeiv2_driver_alloc_y_new(&sys, step_type, 0.5*span*frac_cross,
                                                            atol, rtol);
      memcpy(y, y_prev, sizeof y);
      u = u_prev;
      const int dstatus = gsl_odeiv2_driver_apply(dd, &u, u_prev + span*frac_cross, y);
      gsl_odeiv2_driver_free(dd);
      double dyl[2];
      if (dstatus == GSL_SUCCESS && eccpa_z_rhs(u, y, dyl, &par) == GSL_SUCCESS) {
        /* crossing replaces last sample (this call also fills P->last_* for it) */
        pa->n_samples--;
        if (!eccpa_store_sample(&par, u, y, order, pa->n_samples)) pa->n_samples++;
      }
    }
    break;
  }

  gsl_odeiv2_evolve_free(ev);
  gsl_odeiv2_control_free(ct);
  gsl_odeiv2_step_free(stepper);
  return (pa->n_samples >= 2) ? 0 : 1;
}

/**
 * Function: eob_dyn_postadiabatic_ecc
 * -----------------------------------
 *   Driver hook (Sec. II C): initial point -> mean elements, evolution, reconstruction, handoff.
 *
 *   @param[in,out] dynp  : Dynamics; advanced to handoff on success
 *   @param[out]    n_pa  : samples written (may be NULL)
 *   @return  0 if dynamics were advanced, non-zero if stage declined
 */
int eob_dyn_postadiabatic_ecc(Dynamics **dynp, int *n_pa)
{
  if (n_pa)  *n_pa  = 0;
  Dynamics *dyn = *dynp;

  const double r0      = dyn->y[EOB_EVOLVE_RAD];
  const double prstar0 = dyn->y[EOB_EVOLVE_PRSTAR];
  const double phi0    = dyn->y[EOB_EVOLVE_PHI];
  const double pphi0      = dyn->y[EOB_EVOLVE_PPHI];

  /* skip stage if reconstruction needs more than _nper samples (App. C) */
  if (eob_eccpa_nper(EOBPars->ecc) > EOBPars->postadiabatic_dynamics_ecc_nper) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, e = %.4f needs %d samples per period, nper = %d, stage skipped\n",
                        EOBPars->ecc, eob_eccpa_nper(EOBPars->ecc), EOBPars->postadiabatic_dynamics_ecc_nper);
    return 1;
  }


  PostAdDynamics *pa = NULL;
  if (PostAdDynamics_alloc(&pa, 1024)) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, out of memory, stage skipped\n");
    return 1;
  }
  pa->nmax = 48;   /* node ceiling in the stage; initial data keep ECCPA_NODES_MAX */

  /* osculating orbit through initial point, from (E, pphi); periastron along +alpha, so
     anomaly is chi. */
  double E0;
  eob_ecc_ham(r0, prstar0, pphi0, dyn, &E0, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
  if (eob_eccpa_cons_turning_points(pa, E0, pphi0, r0, dyn, ECCPA_ORB_CUR)) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, no bound orbit through r = %.4f, prstar = %.3e, pphi = %.4f, stage skipped\n",
                        r0, prstar0, pphi0);
    goto out;
  }
  const double r_a = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_A];
  double cos_chi0 = (r_a > 0.0) ? (pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C] - r0)/r_a : 1.0;
  if (cos_chi0 >  1.0) cos_chi0 =  1.0;
  if (cos_chi0 < -1.0) cos_chi0 = -1.0;
  /* same orbit from (pphi, r_a). two must agree, and r_c - r_a > 1; otherwise z of a
     wrong orbit would grow without bound. */
  if (eob_eccpa_cons_orbit(pa, pphi0, r_a, dyn, ECCPA_ORB_AUX)
      || !(pa->cons_orb[ECCPA_ORB_AUX][ECCPA_ORB_R_C] - r_a > 1.0)
      || !(fabs(pa->cons_orb[ECCPA_ORB_AUX][ECCPA_ORB_R_C] - pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C]) < 1e-6*fabs(r0))) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, no bound orbit through r = %.4f, pphi = %.4f (r_a %.4g, r_c %.6f vs %.6f), stage skipped\n",
                        r0, pphi0, r_a, pa->cons_orb[ECCPA_ORB_AUX][ECCPA_ORB_R_C], pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C]);
    goto out;
  }

  /* anomaly of initial point by atan2, Eqs. (39)-(40); Wstar depends on X */
  /* orbit from (pphi, r_a), already solved in ECCPA_ORB_AUX above */
  memcpy(pa->cons_orb[ECCPA_ORB_CUR], pa->cons_orb[ECCPA_ORB_AUX], sizeof pa->cons_orb[ECCPA_ORB_CUR]);
  pa->cons_gap[ECCPA_ORB_CUR] = pa->cons_gap[ECCPA_ORB_AUX];
  double X0 = acos(cos_chi0);
  if (prstar0 < 0.0) X0 = 2.0*Pi - X0;
  for (int it = 0; it < 3 && r_a > 0.0; it++) {
    eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, r_a, 0.0, X0, 0, dyn);
    if (!(pa->Wstar > 0.0)) break;
    const double sX = prstar0/(r_a*pa->Wstar);
    const double Xn = atan2(sX, cos_chi0);
    const double dX = Xn - X0;
    X0 = (Xn < 0.0) ? Xn + 2.0*Pi : Xn;
    if (fabs(dX) < 1e-15) break;
  }

  /* osculating -> mean at map order of level; mean angles are phase offsets */
  double pphi0_mean, alpha0, beta0, th_off[ECCPA_TH_N];
  if (eob_eccpa_to_mean(pa, pphi0, r_a, X0, phi0, EOBPars->postadiabatic_dynamics_ecc_map, dyn,
                        &pphi0_mean, &alpha0, &beta0, th_off, NULL)) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, osculating -> mean map of initial data failed, stage skipped\n");
    goto out;
  }

  /* osculating initial state, to redo conversion at third order once checkpoint
     corrections exist (eob_eccpa_evolve) */
  pa->ic_pphi0 = pphi0;  pa->ic_r_a = r_a;  pa->ic_X0 = X0;  pa->ic_phi0 = phi0;  pa->ic_valid = 1;

  /* evolution and phases */
  PROF_START(PROF_ECCPA_SEC);
  int failed = eob_eccpa_evolve(pa, pphi0_mean, alpha0, beta0,
                                EOBPars->postadiabatic_dynamics_ecc_osc_order, dyn);
  int nsamples = pa->n_samples;
  if (!failed) failed = eob_eccpa_phases(pa, nsamples, 0, dyn);
  PROF_STOP(PROF_ECCPA_SEC);
  if (failed || nsamples < 4) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, evolution failed, stage skipped\n");
    goto out;
  }

  if (pa->ic_valid == 2)
    for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) th_off[idx_th] = pa->ic_th_off[idx_th];

  /* add offsets, initial time and mean angles of initial data */
  {
    const double t_off = dyn->t;
    for (int idx_sample = 0; idx_sample < nsamples; idx_sample++) {
      pa->time[idx_sample] += t_off;
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->data[ECCPA_EVO_TH + idx_th][idx_sample] += th_off[idx_th];
    }
    for (int idx_fine = 0; idx_fine < pa->fine_n; idx_fine++) {     /* and fine grid, which reconstruction reads */
      pa->fine_t[idx_fine] += t_off;
      for (int idx_th = 0; idx_th < ECCPA_TH_N; idx_th++) pa->fine_th[idx_th][idx_fine] += th_off[idx_th];
    }
  }

  /* evolution steps in pphi and gets t only from phases, so it can go past t_stop. Drop
     those samples; ODE starts from last one before t_stop. */
  while (nsamples > 4 && pa->time[nsamples-1] > dyn->t_stop) nsamples--;
  pa->n_samples = nsamples;
  if (pa->time[nsamples-1] > dyn->t_stop) {
    /* skip stage if even first samples are past t_stop */
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, ode_tmax inside first secular steps, stage skipped\n");
    goto out;
  }

  const double span = pa->time[nsamples-1] - pa->time[0];
  const double P_r0 = 2.0*Pi/pa->data[ECCPA_EVO_OMEGA + ECCPA_TH_LAMBDA_MEAN][0];
  if (!(span > 2.0*P_r0)) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, only %.1f radial periods to gain, stage skipped\n", span/P_r0);
    goto out;
  }

  /* DEBUG: reconstruct only last export_window SPA widths before handoff */
  double t_rec0 = pa->time[0];
  if (DEBUG && EOBPars->postadiabatic_dynamics_ecc_export && EOBPars->postadiabatic_dynamics_ecc_export_window > 0.0) {
    const int idx_fine = find_point_bisection(pa->time[nsamples-1], pa->fine_n, pa->fine_t, 1);
    const double psdd = 2.0*(pa->fine_dth_dpphi[ECCPA_TH_AZIMUTH][idx_fine+1]/pa->fine_dt_dpphi[idx_fine+1]
                             - pa->fine_dth_dpphi[ECCPA_TH_AZIMUTH][idx_fine]/pa->fine_dt_dpphi[idx_fine])
                             /(pa->fine_t[idx_fine+1] - pa->fine_t[idx_fine]);
    if (psdd > 0.0)
      t_rec0 = pa->time[nsamples-1] - EOBPars->postadiabatic_dynamics_ecc_export_window*sqrt(2.0*Pi/psdd);
    if (t_rec0 < pa->time[0]) t_rec0 = pa->time[0];
  }
  /* reconstruct with step = fraction of orbital period */
  int nrec = 0;
  const int nper = EOBPars->postadiabatic_dynamics_ecc_nper;
  if (nper > 1) {
    /* Omega grows and samples per period are at most nper, so this bounds number of samples */
    const int want = (int)((pa->time[nsamples-1] - t_rec0)*pa->data[ECCPA_EVO_OMEGA + ECCPA_TH_AZIMUTH][nsamples-1]/(2.0*Pi)*nper) + 8;
    if (want > dyn->size) {
      Dynamics_push(dynp, want + 16);
      dyn = *dynp;
    }

    PROF_START(PROF_ECCPA_RECON);
    double t = t_rec0;
    pa->rec_nseed = 0;   /* no anomaly seed from earlier calls */
    /* samples per period never below ECCPA_NPER_FLOOR, or below Eq. (C9) at largest e of run
       if that is smaller */
    int nper_floor = ECCPA_NPER_MIN;
    for (int idx_sample = 0; idx_sample < nsamples; idx_sample++) {
      const int nj = eob_eccpa_nper(pa->data[ECCPA_EVO_E_GEO][idx_sample]);
      if (nj > nper_floor) nper_floor = nj;
    }
    if (nper_floor > nper) nper_floor = nper;
    if (nper_floor > ECCPA_NPER_FLOOR) nper_floor = ECCPA_NPER_FLOOR;
    int idx_sample = 0;
    for (nrec = 0; t < pa->time[nsamples-1]; nrec++) {
      /* want is only an estimate: phi oscillates around its mean by O(e) */
      if (nrec == dyn->size) {
        Dynamics_push(dynp, dyn->size + want/4 + 16);
        dyn = *dynp;
      }
      if (eob_eccpa_recon(pa, nsamples, t, dyn)) break;
      /* into dyn->data only: dyn->y is initial state until handoff, since a stage that
         declines below leaves ODE to start from it */
      /* other quantities from point just computed, without calling right-hand side */
      dyn->time[nrec]             = t;
      dyn->data[EOB_RAD][nrec]    = pa->r;
      dyn->data[EOB_PHI][nrec]    = pa->phi;
      dyn->data[EOB_PPHI][nrec]   = pa->pphi;
      dyn->data[EOB_PRSTAR][nrec] = pa->prstar;
      dyn->data[EOB_MOMG][nrec]   = pa->Omg;
      dyn->data[EOB_DDOTR][nrec]  = pa->ddotr;
      /* orbital frequency without spin-orbit terms of dH/dpphi, as ODE stores it and
         merger peak search reads it */
      {
        const double ucr = (pa->rc != 0.0) ? 1.0/pa->rc : 0.0;
        dyn->data[EOB_OMGORB][nrec] = (pa->H != 0.0 && pa->Heff_orb != 0.0)
          ? (pa->pphi * pa->A * ucr * ucr) / (EOBPars->nu * pa->H * pa->Heff_orb) : pa->Omg;
      }
      dyn->data[EOB_E0][nrec]     = EOBPars->nu * pa->H;
      /* samples per period from Eq. (C9) at larger e of secular interval holding t, since
         orbit circularises and later orbits need fewer */
      while (idx_sample + 1 < nsamples && pa->time[idx_sample + 1] <= t) idx_sample++;
      const double e_loc = (idx_sample + 1 < nsamples) ? fmax(pa->data[ECCPA_EVO_E_GEO][idx_sample],
                                                              pa->data[ECCPA_EVO_E_GEO][idx_sample + 1])
                                       : pa->data[ECCPA_EVO_E_GEO][idx_sample];
      int nper_use = eob_eccpa_nper(e_loc);
      if (nper_use > nper) nper_use = nper;
      if (nper_use < nper_floor) nper_use = nper_floor;
      t += (pa->Omg > 0.0) ? 2.0*Pi/(pa->Omg*nper_use) : span/want;
    }
    PROF_STOP(PROF_ECCPA_RECON);
    if (t < pa->time[nsamples-1]) {
      /* a sample failed: a gap before handoff would be bridged silently, so decline */
      if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, reconstruction failed at t = %g, stage skipped\n", t);
      goto out;
    }
    if (nrec < 2) nrec = 0;
  }

  /* handoff state. */
  if (eob_eccpa_recon(pa, nsamples, pa->time[nsamples-1], dyn)) {
    if (VERBOSE) printf("WARNING: eob_dyn_postadiabatic_ecc, handoff reconstruction failed, stage skipped\n");
    goto out;
  }

  EOBPars->pa_tab3_n    = pa->corr3_n;
  dyn->t      = pa->t_at;
  dyn->r      = pa->r;
  dyn->phi    = pa->phi;
  dyn->prstar = pa->prstar;
  dyn->pphi   = pa->pphi;
  dyn->y[EOB_EVOLVE_RAD]    = pa->r;
  dyn->y[EOB_EVOLVE_PHI]    = pa->phi;
  dyn->y[EOB_EVOLVE_PRSTAR] = pa->prstar;
  dyn->y[EOB_EVOLVE_PPHI]   = pa->pphi;

  /* one call to right-hand side, to fill quantities waveform reads from dyn */
  {
    const int store = dyn->store, noflx = dyn->noflx;
    dyn->store = 1; dyn->noflx = 1;
    p_eob_dyn_rhs(dyn->t, dyn->y, dyn->dy, dyn);
    dyn->store = store; dyn->noflx = noflx;
  }

  dyn->y0[EOB_ID_RAD]    = pa->r;
  dyn->y0[EOB_ID_PHI]    = pa->phi;
  dyn->y0[EOB_ID_PPHI]   = pa->pphi;
  dyn->y0[EOB_ID_PRSTAR] = pa->prstar;
  dyn->y0[EOB_ID_OMGJ]   = dyn->Omg;
  dyn->y0[EOB_ID_E0]     = dyn->E;

  /* DEBUG builds only: evolution, its fine phase grid and, with export_nodes, modes on
     nodes of each mean orbit, written to output_dir for frequency-domain route. */
#if (DEBUG)
  if (EOBPars->postadiabatic_dynamics_ecc_export) {
    char fname[STRLEN];
    FILE *fp;
    sprintf(fname, "%s/eccpa_secular.txt", EOBPars->output_dir);
    if ((fp = fopen(fname, "w"))) {
      fprintf(fp, "#");
      for (int idx_var = 0; idx_var <= ECCPA_EVO_NVARS; idx_var++) fprintf(fp, " %s", eccpa_sec_var[idx_var]);
      fprintf(fp, "\n");
      for (int idx_sample = 0; idx_sample < nsamples; idx_sample++) {
        fprintf(fp, "%.16e", pa->time[idx_sample]);
        for (int idx_var = 0; idx_var < ECCPA_EVO_NVARS; idx_var++) fprintf(fp, " %.16e", pa->data[idx_var][idx_sample]);
        fprintf(fp, "\n");
      }
      fclose(fp);
    }
    const double *fcol[ECCPA_FINE_NVARS] = {
      [ECCPA_FINE_PPHI]     = pa->fine_pphi,     [ECCPA_FINE_T]        = pa->fine_t,
      [ECCPA_FINE_LAM_RAD]  = pa->fine_th[ECCPA_TH_LAMBDA_MEAN], [ECCPA_FINE_LAM_AZI] = pa->fine_th[ECCPA_TH_AZIMUTH],
      [ECCPA_FINE_DT]       = pa->fine_dt_dpphi,
      [ECCPA_FINE_DLAM_RAD] = pa->fine_dth_dpphi[ECCPA_TH_LAMBDA_MEAN], [ECCPA_FINE_DLAM_AZI] = pa->fine_dth_dpphi[ECCPA_TH_AZIMUTH],
    };
    sprintf(fname, "%s/eccpa_phase.txt", EOBPars->output_dir);
    if ((fp = fopen(fname, "w"))) {
      fprintf(fp, "#");
      for (int idx_var = 0; idx_var < ECCPA_FINE_NVARS; idx_var++) fprintf(fp, " %s", eccpa_fine_var[idx_var]);
      fprintf(fp, "\n");
      for (int idx_fine = 0; idx_fine < pa->fine_n; idx_fine++) {
        for (int idx_var = 0; idx_var < ECCPA_FINE_NVARS; idx_var++) fprintf(fp, "%s%.16e", idx_var ? " " : "", fcol[idx_var][idx_fine]);
        fprintf(fp, "\n");
      }
      fclose(fp);
    }

    /* modes on nodes of each mean orb and 4 neighbours, for FD route */
    const int Nw = EOBPars->postadiabatic_dynamics_ecc_export_nodes;
    if (Nw > 0) {
      if (Nw > ECCPA_NODES_DIM) {
        if (DEBUG) printf("WARNING: postadiabatic_dynamics_ecc_export_nodes above ECCPA_NODES_DIM, nodes not written\n");
        goto export_done;
      }
      const int nm = EOBPars->use_mode_lm_size, ncol = ECCPA_EXP_NVARS + 2*nm;
      const long nqi = (long) nsamples*Nw;
      double *out = (double *) malloc(5*ncol*nqi*sizeof(double));
      if (!out) goto export_done;
      Dynamics *dn;
      Dynamics_alloc(&dn, 1, "pa_node");
      dn->store = dn->noflx = 1;
      Waveform_lm_t hn;
      EccMapCoefs map_coefs_n;
      double y[EOB_EVOLVE_NVARS], dy[EOB_EVOLVE_NVARS];
      const int gcol[5][2] = { {ECCPA_EXP_YJ, ECCPA_OSC_PPHI}, {ECCPA_EXP_YZR, ECCPA_OSC_Z_RE}, {ECCPA_EXP_YZI, ECCPA_OSC_Z_IM},
                               {ECCPA_EXP_V1, ECCPA_OSC_TH + ECCPA_TH_LAMBDA_MEAN}, {ECCPA_EXP_W1, ECCPA_OSC_TH + ECCPA_TH_AZIMUTH} };
      for (int idx_sample = 0; idx_sample < nsamples; idx_sample++)
        for (int ob = 0; ob < 5; ob++) {
          const double sa = 1.0 + 1e-4*((ob == 1) - (ob == 2));
          const double pphi_ob  = pa->data[ECCPA_EVO_PPHI][idx_sample]*(1.0 + 1e-4*((ob == 3) - (ob == 4)));
          const double alpha_ob  = pa->data[ECCPA_EVO_ALPHA][idx_sample]*sa, beta_ob = pa->data[ECCPA_EVO_BETA][idx_sample]*sa;
          const double r_a_ob = sqrt(alpha_ob*alpha_ob + beta_ob*beta_ob), peri = eccpa_peri_angle(alpha_ob, beta_ob);
          const int bad = eob_eccpa_cons_orbit(pa, pphi_ob, r_a_ob, dn, ECCPA_ORB_CUR)
                       || eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_CUR, alpha_ob, beta_ob, Nw, 0, dn, NULL, NULL) < 0
                       || eccpa_cons_map_coefs(pa, ECCPA_ORB_CUR, pa->node[ECCPA_NODE_DTDX], pa->node[ECCPA_NODE_OMG], Nw, dn, &map_coefs_n);
          for (int idx_w = 0; idx_w < Nw; idx_w++) {
            double *row = out + ob*ncol*nqi + (long) idx_sample*Nw + idx_w;
            if (bad) {
              for (int idx_var = 0; idx_var < ncol; idx_var++) row[idx_var*nqi] = NAN;
              continue;
            }
            const double X = pa->node[ECCPA_NODE_X][idx_w];
            y[EOB_EVOLVE_RAD]    = pa->node[ECCPA_NODE_R][idx_w];
            y[EOB_EVOLVE_PHI]    = 0.0;
            y[EOB_EVOLVE_PRSTAR] = pa->node[ECCPA_NODE_PRSTAR][idx_w];
            y[EOB_EVOLVE_PPHI]   = pphi_ob;
            p_eob_dyn_rhs(pa->time[idx_sample], y, dy, dn);
            eob_wav_hlm(dn, &hn);
            row[ECCPA_EXP_X*nqi]       = X;
            row[ECCPA_EXP_LAM*nqi]     = X + eccpa_ksum(map_coefs_n.kappa[ECCPA_TH_LAMBDA_MEAN][0],
                                                map_coefs_n.kappa[ECCPA_TH_LAMBDA_MEAN][1],
                                                map_coefs_n.nharm, r_a_ob, X - peri, NULL);
            /* V = -M_lambda */
            row[ECCPA_EXP_V*nqi]       = -eccpa_ksum(map_coefs_n.kappa[ECCPA_TH_AZIMUTH][0],
                                             map_coefs_n.kappa[ECCPA_TH_AZIMUTH][1],
                                             map_coefs_n.nharm, r_a_ob, X - peri, NULL);
            row[ECCPA_EXP_DTDX*nqi]    = pa->node[ECCPA_NODE_DTDX][idx_w];
            row[ECCPA_EXP_R*nqi]       = pa->node[ECCPA_NODE_R][idx_w];
            row[ECCPA_EXP_PRSTAR*nqi]  = pa->node[ECCPA_NODE_PRSTAR][idx_w];
            row[ECCPA_EXP_OMG*nqi]     = dn->Omg;
            row[ECCPA_EXP_PPHI*nqi]       = pphi_ob;
            row[ECCPA_EXP_RA*nqi]      = r_a_ob;
            row[ECCPA_EXP_RDOT*nqi]    = dn->rdot;
            row[ECCPA_EXP_R2DOT*nqi]   = dn->r2dot;
            row[ECCPA_EXP_R3DOT*nqi]   = dn->r3dot;
            row[ECCPA_EXP_OMGDOT*nqi]  = dn->Omegadot;
            row[ECCPA_EXP_OMG2DOT*nqi] = dn->Omega2dot;
            row[ECCPA_EXP_PRSDOT*nqi]  = dn->prsdot;
            /* sample's first-order oscillating parts, summed as in reconstruction */
            double cosm[ECCPA_HARMONICS_MAX+1], sinm[ECCPA_HARMONICS_MAX+1];
            eccpa_trig(X - peri, pa->evo_nharm[idx_sample], cosm, sinm);
            for (int idx_col = 0; idx_col < 5; idx_col++) {
              double acc = pa->evo_osc1_coef[gcol[idx_col][1]][0][0][idx_sample];
              for (int idx_harm = 1; idx_harm <= pa->evo_nharm[idx_sample]; idx_harm++)
                acc += pa->evo_osc1_coef[gcol[idx_col][1]][0][idx_harm][idx_sample]*cosm[idx_harm]
                       + pa->evo_osc1_coef[gcol[idx_col][1]][1][idx_harm][idx_sample]*sinm[idx_harm];
              row[gcol[idx_col][0]*nqi] = acc;
            }
            for (int idx_mode = 0; idx_mode < nm; idx_mode++) {
              const int kmode = EOBPars->use_mode_lm[idx_mode];
              row[(ECCPA_EXP_NVARS + 2*idx_mode)*nqi]     =  hn.ampli[kmode]*cos(hn.phase[kmode]);
              row[(ECCPA_EXP_NVARS + 2*idx_mode + 1)*nqi] = -hn.ampli[kmode]*sin(hn.phase[kmode]);
            }
          }
        }
      Dynamics_free(dn);
      /* one row per (orbit, sample, node); orbits are mean one, r_a up and down, pphi up
         and down; modes as real and imaginary parts, in order of use_mode_lm */
      sprintf(fname, "%s/eccpa_nodes.txt", EOBPars->output_dir);
      if ((fp = fopen(fname, "w"))) {
        fprintf(fp, "# orbit sample node");
        for (int idx_var = 0; idx_var < ECCPA_EXP_NVARS; idx_var++) fprintf(fp, " %s", eccpa_node_var[idx_var]);
        for (int idx_mode = 0; idx_mode < nm; idx_mode++)
          fprintf(fp, " re_hlm_%d im_hlm_%d", EOBPars->use_mode_lm[idx_mode], EOBPars->use_mode_lm[idx_mode]);
        fprintf(fp, "\n");
        for (int ob = 0; ob < 5; ob++)
          for (long qi = 0; qi < nqi; qi++) {
            fprintf(fp, "%d %ld %ld", ob, qi/Nw, qi%Nw);
            for (int idx_var = 0; idx_var < ncol; idx_var++) fprintf(fp, " %.16e", out[(ob*ncol + idx_var)*nqi + qi]);
            fprintf(fp, "\n");
          }
        fclose(fp);
      }
      free(out);
    }
  }
 export_done:
#endif

  if (VERBOSE) {
    PRSECTN("Eccentric post-adiabatic dynamics");
    printf("%-40s = %s\n","level",eccpa_level_opt[EOBPars->postadiabatic_dynamics_ecc_level]);
    PRFORMi("map order",EOBPars->postadiabatic_dynamics_ecc_map);
    PRFORMi("rate order",EOBPars->postadiabatic_dynamics_ecc_rate);
    PRFORMi("phase order",EOBPars->postadiabatic_dynamics_ecc_phase);
    PRFORMi("evolution steps",nsamples);
    PRFORMd("time advanced",span);
    PRFORMd("radial orbits advanced",span/P_r0);
    PRFORMd("e_geo at start",pa->data[ECCPA_EVO_E_GEO][0]);
    PRFORMd("e_geo at handoff",pa->data[ECCPA_EVO_E_GEO][nsamples-1]);
    PRFORMd("adiabaticity at handoff",pa->data[ECCPA_EVO_ADIAB][nsamples-1]);
    PRFORMi("reconstructed samples",nrec);
    PRFORMi("third-order map checkpoints",pa->corr3_n);
  }

  if (n_pa)  *n_pa  = nrec;
  PostAdDynamics_free(&pa);
  return 0;

out:
  PostAdDynamics_free(&pa);
  return 1;
}

/**
 * Function: eccpa_ic_orbit
 * ------------------------
 *   Mean orbit of initial data, Eq. (48): r_a = e r_c and ecc_freq frequency = omg_tgt.
 *
 *   @param[in,out] pa       : orbit left in ECCPA_ORB_CUR
 *   @param[in]     e        : eccentricity r_a/r_c
 *   @param[in]     omg_tgt  : target frequency
 *   @param[in]     pphi_seed, r_a_seed : first guess
 *   @param[in]     dyn      : Dynamics structure
 *   @param[out]    pphi_out, r_a_out   : solution
 *   @return  0 on success, 1 on failure
 */
static int eccpa_ic_orbit(PostAdDynamics *pa, double e, double omg_tgt,
                          double pphi_seed, double r_a_seed, Dynamics *dyn,
                          double *pphi_out, double *r_a_out)
{
  double pphi = pphi_seed, r_a = r_a_seed;
  double pphi_prev = 0.0, domg_prev = 0.0;
  double best_domg = 1e300, best_pphi = pphi, best_r_a = r_a;
  double r_a_prev = r_a_seed;
  int matched = 0;
  int nback = 0;   /* times no orbit found */
  for (int it = 0; !matched && it < 48; it++) {
    for (int is = 0; is < 48; is++) {
      if (eob_eccpa_cons_orbit(pa, pphi, r_a, dyn, ECCPA_ORB_CUR)) {
        /* no orbit found, pphi might be too small. Retry halfway back to last orbit
           found, or 1% above seed if none yet */
        nback++;
        if (nback > 10) {
          if (DEBUG) printf("ERROR: eccpa_ic_orbit, no mean orbit at trial (pphi, r_a)\n");
          return 1;
        }
        if (it > 0) {
          pphi = 0.5*(pphi + pphi_prev);
        } else {
          pphi = 1.01*pphi;
        }
        r_a = r_a_prev;
        is  = -1;   /* restart r_a iteration */
        continue;
      }
      const double dra = e*pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C] - r_a;
      r_a += dra;
      if (fabs(dra) <= 1e-14*(1.0 + r_a)) break;
    }
    /* frequency per ecc_freq, as in adiabatic ICs */
    double omg;
    if (EOBPars->ecc_freq == ECCFREQ_ORBAVGD) {
      /* <Omega> on nodes of this orbit, as eccpa_cons_map_coefs computes it */
      const int nnodes = eccpa_nnodes(pa, pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO], 0);
      double n_rad;
      if (eob_eccpa_cons_sample_nodes(pa, ECCPA_ORB_CUR, r_a, 0.0, nnodes, 0, dyn, NULL, NULL) < 0
          || eccpa_mean_freqs(pa->node[ECCPA_NODE_DTDX], pa->node[ECCPA_NODE_OMG], nnodes, &n_rad, &omg)) {
        if (DEBUG) printf("ERROR: eccpa_ic_orbit, no mean frequency at trial (pphi, r_a)\n");
        return 1;
      }
    } else if (EOBPars->ecc_freq == ECCFREQ_AVERAGE) {
      eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, r_a, 0.0, 0.0, 0, dyn);
      const double omg_peri = pa->Omg;
      eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, r_a, 0.0, Pi, 0, dyn);
      omg = 0.5*(omg_peri + pa->Omg);
    } else {
      const double Xt = (EOBPars->ecc_freq == ECCFREQ_PERIASTRON) ? 0.0 : Pi;
      eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, r_a, 0.0, Xt, 0, dyn);
      omg = pa->Omg;
    }
    const double domg = omg - omg_tgt;
    if (fabs(domg) < fabs(best_domg)) { best_domg = domg; best_pphi = pphi; best_r_a = r_a; }
    if (fabs(domg) <= 1e-13*omg_tgt) { matched = 1; break; }   /* IC frequency tolerance */
    double dpphi;
    if (it == 0) {
      dpphi = domg*pphi/(3.0*omg_tgt);
    } else {
      const double den = domg - domg_prev;
      if (!(fabs(den) > 0.0)) break;
      dpphi = -domg*(pphi - pphi_prev)/den;
    }
    pphi_prev = pphi;
    domg_prev = domg;
    r_a_prev  = r_a;
    pphi += dpphi;
    if (!(pphi > 0.0)) {
      if (DEBUG) printf("ERROR: eccpa_ic_orbit, pphi < 0 while matching frequency\n");
      return 1;
    }
    /* stop if there is no progress, and let test below decide */
    if (it > 2 && fabs(dpphi) <= 1e-14*pphi) break;
  }

  /* accept best iterate within 1e-9 (freq noise at high e) */
  if (!matched && fabs(best_domg) <= 1e-9*omg_tgt) {
    pphi = best_pphi; r_a = best_r_a;
    for (int is = 0; is < 48; is++) {
      if (eob_eccpa_cons_orbit(pa, pphi, r_a, dyn, ECCPA_ORB_CUR)) {
        if (DEBUG) printf("ERROR: eccpa_ic_orbit, no mean orbit at trial (pphi, r_a)\n");
        return 1;
      }
      const double dra = e*pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C] - r_a;
      r_a += dra;
      if (fabs(dra) <= 1e-14*(1.0 + r_a)) break;
    }
    matched = 1;
  }
  if (!matched) {
    if (DEBUG) printf("ERROR: eccpa_ic_orbit, frequency condition not met\n");
    return 1;
  }
  *pphi_out = pphi; *r_a_out = r_a;
  return 0;
}

/**
 * Function: eob_eccpa_ic_state
 * ----------------------------
 *   Initial phase-space point for e and omg_tgt (Sec. III B): mean orbit, Eq. (48), oscillating
 *   parts at X, Eq. (50), osculating elements, Eq. (51).
 *
 *   @param[in]  e       : eccentricity r_a/r_c
 *   @param[in]  omg_tgt : target orbital frequency, per ecc_freq
 *   @param[in]  X       : anomaly from periastron
 *   @param[in]  order   : map order (max 2)
 *   @param[in]  dyn     : Dynamics structure
 *   @param[out] y_init  : initial conditions
 *   @return  OK, ERROR_OUTOFMEM or ERROR_INITIAL_CONDITIONS
 */
int eob_eccpa_ic_state(double e, double omg_tgt, double X, int order,
                       Dynamics *dyn, double y_init[])
{
  if (!(e < 1.0 && e >= 0.0)) {
    if (DEBUG) printf("ERROR: eob_eccpa_ic_state, e = %g out of range\n", e);
    return ERROR_INITIAL_CONDITIONS;
  }

  PostAdDynamics *pa = NULL;
  if (PostAdDynamics_alloc(&pa, 8)) return ERROR_OUTOFMEM;   /* no evolution here, so 8 samples are plenty */

  int status = ERROR_INITIAL_CONDITIONS;

  /* seeds from Kepler's third law */
  double pphi_mean = 0.0, r_a = 0.0;
  if (eccpa_ic_orbit(pa, e, omg_tgt, eob_dyn_j0(pow(omg_tgt, -2./3.)*(1. - e*e), dyn),
                     e*pow(omg_tgt, -2./3.), dyn, &pphi_mean, &r_a)) goto out;

  /* Eq. (51), mean periastron along +alpha */
  double osc1[ECCPA_OSC_N], osc2[ECCPA_OSC_N];
  for (int idx_osc = 0; idx_osc < ECCPA_OSC_N; idx_osc++) osc1[idx_osc] = osc2[idx_osc] = 0.0;
  /* mean orbit's r_c, before ECCPA_ORB_CUR is overwritten by osculating orbit */
  const double r_c_mean = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C];
  EccMapCoefs map_coefs_mean;
  memset(&map_coefs_mean, 0, sizeof map_coefs_mean);
  if (order >= 1) {
    if (eob_eccpa_osc1(pa, pphi_mean, r_a, 0.0, 0, dyn)) {
      if (DEBUG) printf("ERROR: eob_eccpa_ic_state, first-order oscillating parts not built\n");
      goto out;
    }
    map_coefs_mean = pa->map_coefs;
    eccpa_osc1_at(pa, X, osc1);
  }
  if (order >= 2) {
    /* fail rather than deliver a lower order than requested */
    if (eob_eccpa_rates_higher(pa, pphi_mean, r_a, 0.0, 0, dyn)) {
      if (DEBUG) printf("ERROR: eob_eccpa_ic_state, second-order oscillating parts not built\n");
      goto out;
    }
    /* lambda~(2) is not needed: phi = 0 at start */
    const int nnodes = pa->nnodes;
    osc2[ECCPA_OSC_PPHI] = eccpa_osc2_col(pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_PPHI],  nnodes, X);
    osc2[ECCPA_OSC_Z_RE] = eccpa_osc2_col(pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_ALPHA], nnodes, X);
    osc2[ECCPA_OSC_Z_IM] = eccpa_osc2_col(pa->mean_node[ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_BETA],  nnodes, X);
    osc2[ECCPA_OSC_TH + ECCPA_TH_LAMBDA_MEAN] = eccpa_osc2_col(pa->mean_node[ECCPA_MEAN_NODE_THTILDE2 + ECCPA_TH_LAMBDA_MEAN], nnodes, X);
  }

  /* at order 0 there is nothing to invert, Lambda = X */
  double T0 = 0.0;
  double Lam_osc = X;
  if (order >= 1) {
    eccpa_Tmap(&map_coefs_mean, r_a, X, &T0, NULL);
    Lam_osc = X + T0 + osc1[ECCPA_OSC_TH + ECCPA_TH_LAMBDA_MEAN] + osc2[ECCPA_OSC_TH + ECCPA_TH_LAMBDA_MEAN];
  }
  const double pphi  = pphi_mean   + osc1[ECCPA_OSC_PPHI] + osc2[ECCPA_OSC_PPHI];
  const double alpha = r_a + osc1[ECCPA_OSC_Z_RE] + osc2[ECCPA_OSC_Z_RE];
  const double beta  =       osc1[ECCPA_OSC_Z_IM] + osc2[ECCPA_OSC_Z_IM];

  /* X' solves X' + T(X') = Lambda on osculating orbit. phi = 0 at start, so lambda~ is
     not needed. */
  const double r_a_osc = sqrt(alpha*alpha + beta*beta);
  const double peri_osc  = eccpa_peri_angle(alpha, beta);
  /* at order 0 osculating orbit is mean one, already in ECCPA_ORB_CUR, and X is unchanged */
  double Xp = X;
  if (order >= 1) {
    EccMapCoefs map_coefs_osc;
    if (eob_eccpa_cons_orbit(pa, pphi, r_a_osc, dyn, ECCPA_ORB_CUR)) {
      if (DEBUG) printf("ERROR: eob_eccpa_ic_state, osculating orbit not found\n");
      goto out;
    }
    /* on nodes of oscillating parts, where mean orbit's map came from; another node
       count would leave an error in X' as large as second order */
    const int nnodes = (pa->osc1_nnodes > 0) ? pa->osc1_nnodes
                                        : eccpa_nnodes(pa, pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_E_GEO], 0);
    if (eccpa_cons_map_coefs_of_orbit(pa, pphi, r_a_osc, alpha, beta, ECCPA_ORB_CUR, nnodes, dyn, &map_coefs_osc)) {
      if (DEBUG) printf("ERROR: eob_eccpa_ic_state, osculating maps not built\n");
      goto out;
    }
    Xp = eccpa_X_of_Lam(&map_coefs_osc, r_a_osc, peri_osc, Lam_osc, Lam_osc - T0);
  }
  eob_eccpa_cons_sample_point(pa, ECCPA_ORB_CUR, alpha, beta, Xp, 0, dyn);
  /* r between osculating turning points, Xp close to X (else wrong branch) */
  const double r_c_osc = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_C], r_a_slot = pa->cons_orb[ECCPA_ORB_CUR][ECCPA_ORB_R_A];
  if (!(fabs(pa->r - r_c_osc) <= r_a_slot*(1.0 + 1e-6) + 1e-9)) {
    if (DEBUG) printf("ERROR: eob_eccpa_ic_state, point off osculating orbit\n");
    goto out;
  }
  if (!(fabs(Xp - X) < 0.5)) {
    if (DEBUG) printf("ERROR: eob_eccpa_ic_state, anomaly on wrong branch\n");
    goto out;
  }

  y_init[EOB_ID_RAD]    = pa->r;
  y_init[EOB_ID_PHI]    = 0.;
  y_init[EOB_ID_PPHI]   = pphi;
  y_init[EOB_ID_PRSTAR] = pa->prstar;
  y_init[EOB_ID_PR]     = pa->prstar/pa->sqrtAbyB;
  y_init[EOB_ID_J]      = pphi;
  y_init[EOB_ID_E0]     = EOBPars->nu*pa->H;
  y_init[EOB_ID_OMGJ]   = pa->Omg;

  if (VERBOSE) {
    PRSECTN("Eccentric initial conditions (post-adiabatic)");
    PRFORMi("map order",order);
    PRFORMd("mean pphi",pphi_mean);
    PRFORMd("mean r_a",r_a);
    PRFORMd("mean e_geo",(r_c_mean > 0.0) ? r_a/r_c_mean : 0.0);
    PRFORMd("frequency matched",omg_tgt);
    PRFORMd("anomaly, conic",EOBPars->anomaly);
    PRFORMd("anomaly, mean",X);
    PRFORMd("anomaly, osculating",Xp);
    PRFORMd("r",pa->r);
    PRFORMd("prstar",pa->prstar);
    PRFORMd("pphi",pphi);
  }
  status = OK;

out:
  PostAdDynamics_free(&pa);
  return status;
}
