/** \file TEOBResumSNewRingdown.c
 *  \brief New multi-mode ringdown + NQC model (EOBPars->ringdown_model ==
 *  RINGDOWN_RNGV0, user-facing option string "new_A22" -- see
 *  TEOBResumSPars.c's function-pointer dispatch and TEOBResumSWrap.c's
 *  "ringdown_model" option). Supports (2,1),(2,2),
 *  (3,2),(3,3),(4,3),(4,4),(5,5).
 *
 *  All modes attach at the SAME t0 (see eob_rngv0_find_t0_raw): the
 *  refined peak of the orbital frequency, minus eob_nqc_timeshift(nu,
 *  chi1), minus an NR-calibrated "-2M" -- except (2,2), which can attach
 *  later via EOBPars->A22_t0_shift (see eob_wav_ringdown_rngv0).
 *
 *  (3,2) and (4,3) are not spherical-harmonic modes of a single QNM --
 *  Kerr QNMs are eigenfunctions of the spin-weighted SPHEROIDAL equation
 *  -- so they are built by attaching spheroidal S32/S43 templates and
 *  MIXING them with the already-attached spherical Y22/Y33 via
 *  Berti-Klein (arXiv:1408.1860) coefficients mu_{m,l,l',n=0), matching
 *  eob_ringdown/py/spheroidal.py's own spherical_from_spheroidal (l'<=l
 *  truncation) -- see rngv0_attach_mixed_mode(). The other modes need no
 *  mixing (l has no lower partner at fixed m, or m=l is the only term).
 *
 *  Per-mode (nu,spin) global-fit amplitude/phase surfaces
 *  (eob_ringdown/py/generic_q/symbolic_fit.py's flat RFE-selected
 *  polynomial fits; each function's own BEGIN/END block gives the exact
 *  command/commit that generated it): (2,2)/(3,2) fit over (S_hat, nu);
 *  (2,1)/(3,3) are ODD-m modes, so their point-value quantities
 *  (A0/dA0/d2A0) are fit over swap-odd spin/mass-ratio combinations and
 *  fabs(...)-wrapped (must vanish at the equal-mass/equal-spin point);
 *  (4,4) is EVEN-m, so no such vanishing/fabs requirement, fit over
 *  (nu, chi44A) instead. QNMHybridFitCab_rngv0_lm dispatches every mode
 *  directly by k (different argument counts/pairings per quantity, see
 *  that function's own branches); (4,3)/(5,5) have no fit yet, so their
 *  A0/dA0/d2A0/omg0/domg0/cA2/cA3/d1f/d2f are identically 0 (faded out
 *  by NQC approaching t0).
 *
 *  QNM complex frequencies (sigmar,sigmai): (2,2) keeps its own
 *  hardcoded fit (NOT QNM_coefs' (2,2) entry, a different, close but not
 *  identical fit); every other mode uses QNM_coefs.
 *
 *  A0/dA0/d2A0 are fit DIRECTLY (not Shat-normalized) --
 *  QNMHybridFitCab_rngv0_lm applies no un-normalization.
 *
 *  Phase template: (3,2) uses 'ext_ph1_a21' (one free coefficient
 *  cphf0, the other fixed analytically at alpha21 -- see
 *  QNMHybridFitCab_rngv0_lm's own k32 case); (2,2) uses 'ext_ph2'
 *  (cphf_l2m2_0_sym and cphf_l2m2_1_sym both fitted).
 *
 *  The Berti-Klein mixing coefficients (rngv0_mu) are 18 hardcoded
 *  (m,l,l') combinations (both signs of m), independent of the fits.
 */

#include "TEOBResumS.h"

/* === BEGIN symbolic_fit: A0_l2m1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi21A', 'delta'], degree=3, quantity=A0[(2,1)]
   form: nu<=^2, chi21A<=^3, delta<=^3, 8 term(s) -- n_pars=8 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity A0[(2,1)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi21A delta --require_vars_any delta chi21A --abs_fit --parity odd --dump_json global/gfits.json --dump_expr global/l2m1.c --selection exhaustive
   git commit: 63a5d358f36e079d7b0bdd9e9ae2c0c864f72da5 */
static double A0_l2m1_sym(double nu, double chi21A, double delta) {
    double chi21A2 = chi21A*chi21A;
    double chi21A3 = chi21A2*chi21A;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return fabs(0.081128298000464533*chi21A*nu + 0.23984637122682828*chi21A*nu2 - 0.27553996661393759*chi21A - 0.037700379182367197*chi21A2*delta - 0.0071735075284890632*chi21A3 + 1.5708076778014048*delta*nu + 0.93230757417702037*delta*nu2 + 0.42903100223245733*delta3);
}
/* === END symbolic_fit: A0_l2m1 === */

/* === BEGIN symbolic_fit: dA0_l2m1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi21D', 'delta'], degree=3, quantity=dA0[(2,1)]
   form: nu<=^2, chi21D<=^3, delta<=^3, 16 term(s) -- n_pars=16 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity dA0[(2,1)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi21D delta --require_vars_any delta chi21D --abs_fit --selection rfecv --dump_json global/gfits.json --dump_expr global/l2m1.c
   git commit: 63a5d358f36e079d7b0bdd9e9ae2c0c864f72da5 */
static double dA0_l2m1_sym(double nu, double chi21D, double delta) {
    double chi21D2 = chi21D*chi21D;
    double chi21D3 = chi21D2*chi21D;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return fabs(-0.16967503840526166*chi21D*delta*nu + 0.04340135911332136*chi21D*delta + 19.283957778456731*chi21D*delta2 + 77.457034649661239*chi21D*nu - 0.44568471268066612*chi21D*nu2 - 19.344706262559857*chi21D + 0.00442901338318572*chi21D2*delta + 0.020358277670487496*chi21D2*nu - 0.0047493795425741182*chi21D2 + 0.00099587589202126373*chi21D3 + 71.534658070937397*delta*nu + 0.01377488873920216*delta*nu2 - 17.874643503161931*delta - 0.034623024851258746*delta2*nu + 0.015359504734108667*delta2 + 17.872779417074192*delta3);
}
/* === END symbolic_fit: dA0_l2m1 === */

/* === BEGIN symbolic_fit: d2A0_l2m1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi21D', 'delta'], degree=3, quantity=d2A0[(2,1)]
   form: nu<=^2, chi21D<=^3, delta<=^3, 14 term(s) -- n_pars=14 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity d2A0[(2,1)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi21D delta --require_vars_any delta chi21D --selection exhaustive --dump_json global/gfits.json --dump_expr global/l2m1.c
   git commit: 63a5d358f36e079d7b0bdd9e9ae2c0c864f72da5 */
static double d2A0_l2m1_sym(double nu, double chi21D, double delta) {
    double chi21D2 = chi21D*chi21D;
    double chi21D3 = chi21D2*chi21D;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return -0.073265241889743593*chi21D*delta*nu + 0.020964614699615733*chi21D*delta - 0.030546540892551339*chi21D*delta2 - 0.15648622324295253*chi21D*nu2 + 0.0097057010867495058*chi21D + 0.0017602628227877796*chi21D2*delta + 0.010246683221829542*chi21D2*nu - 0.0028432558467324704*chi21D2 + 0.00019392983054155626*chi21D3 - 0.025452403110106769*delta*nu + 0.097212047734859003*delta*nu2 + 0.048463953086461779*delta2*nu - 0.0152810501078002*delta2 + 0.015623561253571056*delta3;
}
/* === END symbolic_fit: d2A0_l2m1 === */

/* === BEGIN symbolic_fit: omg0_l2m1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=omg0[(2,1)]
   form: nu<=^3, S_hat<=^3, 5 term(s) -- n_pars=5 (+ intercept=1.762e-01)
   command: python symbolic_fit.py --quantity omg0[(2,1)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --selection exhaustive --dump_json global/gfits.json --dump_expr global/l2m1.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double omg0_l2m1_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.043792686086293435*S_hat + 0.02025219227533041*S_hat2 + 0.013864471317020744*S_hat3 + 0.21040266265795965*nu + 0.259025114944825*nu3 + 0.17617957823285796;
}
/* === END symbolic_fit: omg0_l2m1 === */

/* === BEGIN symbolic_fit: domg0_l2m1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=domg0[(2,1)]
   form: nu<=^3, S_hat<=^3, 7 term(s) -- n_pars=7 (+ intercept=7.106e-03)
   command: python symbolic_fit.py --quantity domg0[(2,1)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --selection exhaustive --dump_json global/gfits.json --dump_expr global/l2m1.c --exclude_flagged
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double domg0_l2m1_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.057017629446392652*S_hat*nu2 - 0.00138862815781973*S_hat + 0.011926056324800004*S_hat2*nu - 0.0032771103898542376*S_hat2 - 0.0029356439464366967*S_hat3 + 0.018913230191456024*nu - 0.05215227317361637*nu3 + 0.0071061830152204901;
}
/* === END symbolic_fit: domg0_l2m1 === */

/* === BEGIN symbolic_fit: cAmp_l2m1_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi_eff'], degree=3, quantity=cAmp[(2,1)][0]
   form: nu<=^2, chi_eff<=^3, 7 term(s) -- n_pars=7 (+ intercept=-1.027e+00)
   command: python symbolic_fit.py --quantity cAmp[(2,1)][0] --json primary/sxs_A22_v2_7modes_constrained_dx.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi_eff --selection exhaustive --plot_slice --z_max -0.01 --dump_json global/gfits.json --dump_expr global/l2m1.c --exclude_flagged
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l2m1_0_sym(double nu, double chi_eff) {
    double chi_eff2 = chi_eff*chi_eff;
    double chi_eff3 = chi_eff2*chi_eff;
    double nu2 = nu*nu;
    return 4.7861280675438991*chi_eff*nu - 16.563362825950431*chi_eff*nu2 - 0.72438226832210373*chi_eff + 5.0604372708611232*chi_eff2*nu - 0.89550554243440905*chi_eff2 + 0.33559982914166442*chi_eff3 + 9.542679433160167*nu2 - 1.0266521004993898;
}
/* === END symbolic_fit: cAmp_l2m1_0 === */

/* === BEGIN symbolic_fit: cphf_l2m1_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi_eff'], degree=3, quantity=cphf[(2,1)][0]
   form: nu<=^3, chi_eff<=^3, 9 term(s) -- n_pars=9 (+ intercept=5.017e+00)
   command: python symbolic_fit.py --quantity cphf[(2,1)][0] --json primary/sxs_A22_v2_7modes_constrained.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi_eff --selection exhaustive --plot_slice --z_min 2.5 --z_max 11.9 --dump_json global/gfits.json --dump_expr global/l2m1.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double cphf_l2m1_0_sym(double nu, double chi_eff) {
    double chi_eff2 = chi_eff*chi_eff;
    double chi_eff3 = chi_eff2*chi_eff;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -27.438005512823011*chi_eff*nu + 53.568465878805377*chi_eff*nu2 + 4.6810389003428527*chi_eff - 18.129330694134389*chi_eff2*nu + 4.7169691878430173*chi_eff2 + 0.61866063605769406*chi_eff3 - 20.562902289666663*nu + 78.34395671694196*nu2 - 95.886048125934622*nu3 + 5.0165980346202037;
}
/* === END symbolic_fit: cphf_l2m1_0 === */

/* === BEGIN symbolic_fit: A0_l2m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=A0[(2,2)]
   form: nu<=^4, S_hat<=^3, 13 term(s) -- n_pars=13 (+ intercept=1.449e+00)
   command: python symbolic_fit.py --quantity A0[(2,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 0a04a6d94937d47cd58df283ad2e263888b33c4c */
static double A0_l2m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -1.6158074541058702*S_hat*nu + 7.3252129390708483*S_hat*nu2 - 14.626726986985531*S_hat*nu3 + 0.17345640827788447*S_hat - 1.2478379258145145*S_hat2*nu + 5.1506523308442*S_hat2*nu2 + 0.062404230237208903*S_hat2 + 0.49481566341773731*S_hat3*nu - 0.060285577968039301*S_hat3 - 0.40599062106162731*nu + 8.3303934354585429*nu2 - 30.918532392246576*nu3 + 48.667217100739677*nu4 + 1.4485980056569971;
}
/* === END symbolic_fit: A0_l2m2 === */

/* === BEGIN symbolic_fit: dA0_l2m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=dA0[(2,2)]
   form: trivial constant = 0.000000e+00 (--const)
   command: python symbolic_fit.py --quantity dA0[(2,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c --const 0.
   git commit: 0a04a6d94937d47cd58df283ad2e263888b33c4c */
static double dA0_l2m2_sym(double S_hat, double nu) {
    return 0.0;
}
/* === END symbolic_fit: dA0_l2m2 === */

/* === BEGIN symbolic_fit: d2A0_l2m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=d2A0[(2,2)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=-2.472e-03)
   command: python symbolic_fit.py --quantity d2A0[(2,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 3 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 0a04a6d94937d47cd58df283ad2e263888b33c4c */
static double d2A0_l2m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.0015517295581809489*S_hat*nu + 0.037947534331890076*S_hat*nu2 + 0.0015518512103824727*S_hat - 0.0009582166456053189*S_hat2*nu + 0.0012967676628459371*S_hat2 + 0.00052485477007593938*S_hat3 - 0.0082001169788324096*nu + 0.019694728482761891*nu2 - 0.048290750208935168*nu3 - 0.0024722623339722958;
}
/* === END symbolic_fit: d2A0_l2m2 === */

/* === BEGIN symbolic_fit: omg0_l2m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=omg0[(2,2)]
   form: nu<=^4, S_hat<=^3, 12 term(s) -- n_pars=12 (+ intercept=2.727e-01)
   command: python symbolic_fit.py --quantity omg0[(2,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 0a04a6d94937d47cd58df283ad2e263888b33c4c */
static double omg0_l2m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return 1.5447544955036814*S_hat*nu2 - 2.5769187798551303*S_hat*nu3 + 0.093160838918617483*S_hat + 0.020545396076310101*S_hat2*nu + 0.65053360157506257*S_hat2*nu2 + 0.067644067782941408*S_hat2 + 0.13405292868705146*S_hat3*nu + 0.043130126590309847*S_hat3 + 0.22897143564658892*nu + 0.63640004348594237*nu2 - 1.8862914171186116*nu3 + 4.6620996506961108*nu4 + 0.27272879818502704;
}
/* === END symbolic_fit: omg0_l2m2 === */

/* === BEGIN symbolic_fit: domg0_l2m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=domg0[(2,2)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=5.876e-03)
   command: python symbolic_fit.py --quantity domg0[(2,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 3 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 0a04a6d94937d47cd58df283ad2e263888b33c4c */
static double domg0_l2m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.022581726970427721*S_hat*nu - 0.062563971240064173*S_hat*nu2 - 0.00078216851212488034*S_hat + 0.0038158864440758491*S_hat2*nu - 0.0013367141113883139*S_hat2 - 0.0015791838450789628*S_hat3 + 0.020361115836215606*nu - 0.020924823225667907*nu2 + 0.099490167971487645*nu3 + 0.0058757591754340296;
}
/* === END symbolic_fit: domg0_l2m2 === */

/* === BEGIN symbolic_fit: cAmp_l2m2_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=cAmp[(2,2)][0]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=8.008e-02)
   command: python symbolic_fit.py --quantity cAmp[(2,2)][0] --json primary/sxs_A22_v2_7modes_constrained_dx.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --degree 3 --max_power S_hat=3 --plot_slice --slice_show_1d --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l2m2_0_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.032476268333592864*S_hat*nu - 0.3078894650731942*S_hat*nu2 - 0.0086740889508261521*S_hat - 0.10630281017890043*S_hat2*nu - 0.0077723342887431896*S_hat2 - 0.021615343652653385*S_hat3 + 0.016361717419800807*nu - 0.075869181810803113*nu2 - 0.038976785035933166*nu3 + 0.080081102293565964;
}
/* === END symbolic_fit: cAmp_l2m2_0 === */

/* === BEGIN symbolic_fit: cAmp_l2m2_1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=cAmp[(2,2)][1]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=-6.569e-01)
   command: python symbolic_fit.py --quantity cAmp[(2,2)][1] --json primary/sxs_A22_v2_7modes_constrained_dx.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --degree 3 --max_power S_hat=3 --plot_slice --slice_show_1d --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l2m2_1_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 2.6511161596140513*S_hat*nu - 8.2427480149534276*S_hat*nu2 - 0.4171430677303587*S_hat + 1.535153001372038*S_hat2*nu - 0.41207299620379395*S_hat2 - 0.19658062634048398*S_hat3 + 1.3662408797997825*nu - 6.6332319019183146*nu2 + 17.333915570582143*nu3 - 0.65692377682824321;
}
/* === END symbolic_fit: cAmp_l2m2_1 === */

/* === BEGIN symbolic_fit: cphf_l2m2_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=cphf[(2,2)][0]
   form: nu<=^4, S_hat<=^3, 13 term(s) -- n_pars=13 (+ intercept=1.546e-01)
   command: python symbolic_fit.py --quantity cphf[(2,2)][0] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double cphf_l2m2_0_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return 0.14039677976900175*S_hat*nu - 3.2393355153087131*S_hat*nu2 + 6.7569106367575378*S_hat*nu3 + 0.016096625442928263*S_hat - 0.69505376484853787*S_hat2*nu + 2.0503926987068302*S_hat2*nu2 - 0.017245632393572654*S_hat2 - 0.12048329446325803*S_hat3*nu - 0.039086082529363936*S_hat3 + 0.24139104201732736*nu - 1.28093117713117*nu2 + 2.9942232255690233*nu3 - 6.740565110837351*nu4 + 0.15455285160296106;
}
/* === END symbolic_fit: cphf_l2m2_0 === */

/* === BEGIN symbolic_fit: cphf_l2m2_1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=cphf[(2,2)][1]
   form: nu<=^3, S_hat<=^3, 8 term(s) -- n_pars=8 (+ intercept=1.555e+00)
   command: python symbolic_fit.py --quantity cphf[(2,2)][1] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 3 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l2m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double cphf_l2m2_1_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -2.0366593077822022*S_hat*nu + 5.2647544650404763*S_hat*nu2 + 1.6631202591311154*S_hat - 2.8128902216317391*S_hat2*nu + 1.8871136708828014*S_hat2 + 2.0521909555494626*S_hat3 + 23.027928656652474*nu2 - 65.51652869569142*nu3 + 1.5549096983688171;
}
/* === END symbolic_fit: cphf_l2m2_1 === */

/* The seven A0_l3m2_sym/dA0_l3m2_sym/d2A0_l3m2_sym/omg0_l3m2_sym/domg0_l3m2_sym/
   cAmp_l3m2_0_sym/cphf_l3m2_0_sym functions below are filled in verbatim from
   eob_ringdown/py/generic_q/global/l3m2.c (symbolic_fit.py, flat RFE
   fits, plain A0/dA0/d2A0 -- see this file's own top-of-file docstring)
   -- (S_hat, nu), SAME convention as the l2m2 functions above.

   A0_l3m2_sym/dA0_l3m2_sym/d2A0_l3m2_sym/omg0_l3m2_sym/domg0_l3m2_sym target the SPHERICAL
   (3,2) mode (A0/dA0/d2A0/omg0/domg0 are always fit on the spherical
   wave, even for l>m) -- used by
   rngv0_attach_mixed_mode_with_target as Y(3,2)'s own "natural" point-value
   target for the spheroidal-spherical mixing (see that function's own
   docstring), NOT as S32's target directly.

   cAmp_l3m2_0_sym/cphf_l3m2_0_sym are different: genuinely SPHEROIDAL (cAmp/
   cphf's own kind_pk='A22' fit was done on the spheroidal decomposition,
   not the spherical (3,2) mode) -- these feed S32's own template SHAPE
   directly (QNMHybridFitCab_rngv0_lm), only mixed with (2,2) at the
   VALUE/DERIVATIVE-target level, via rngv0_mu/rngv0_mix_target_at_point/
   rngv0_attach_mixed_mode.

   cAmp_l3m2_0_sym is fit under model_Amp='ext_tanhcosh_A1' (see
   QNMHybridFitCab_rngv0_lm's own k32 case): it represents c3, the
   template's SOLE free amplitude shape coefficient, NOT c2 -- c2 is
   fixed analytically at 0.5*alpha21, so there is no cAmp_l3m2_1.
   cphf_l3m2_0_sym is fit under model_Ph='ext_ph1_a21', same pattern:
   it represents the template's SOLE free phase-decay coefficient --
   the OTHER one is fixed analytically at alpha21 (SAME QNM_coefs value
   cA2 above is fixed at, halved), so there is no cphf_l3m2_1 either. */

/* === BEGIN symbolic_fit: A0_l3m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=A0[(3,2)]
   form: nu<=^4, S_hat<=^3, 13 term(s) -- n_pars=13 (+ intercept=1.622e-01)
   command: python symbolic_fit.py --quantity A0[(3,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double A0_l3m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -0.60626618508990071*S_hat*nu + 9.3304571583131839*S_hat*nu2 - 19.469537283546597*S_hat*nu3 - 0.01985503816930418*S_hat + 0.38095595697236967*S_hat2*nu - 0.15946032157421991*S_hat2*nu2 - 0.0060996110729070185*S_hat2 - 0.080419873899617772*S_hat3*nu + 0.034294002873984*S_hat3 - 0.93994117225050522*nu + 7.0258523395979191*nu2 - 44.554437393223616*nu3 + 100.43146020268044*nu4 + 0.16222495546756852;
}
/* === END symbolic_fit: A0_l3m2 === */

/* === BEGIN symbolic_fit: dA0_l3m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=dA0[(3,2)]
   form: nu<=^4, S_hat<=^3, 12 term(s) -- n_pars=12 (+ intercept=5.074e-03)
   command: python symbolic_fit.py --quantity dA0[(3,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double dA0_l3m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -0.055409179959819511*S_hat*nu + 1.233530062785734*S_hat*nu2 - 3.6018139683788677*S_hat*nu3 - 0.0073311828910838303*S_hat + 0.0433929482200947*S_hat2*nu - 0.15781644280392698*S_hat2*nu2 - 0.043484522873088204*S_hat3*nu + 0.0038082569834578185*S_hat3 - 0.043446973015891073*nu + 0.34453623533430422*nu2 - 2.681212786544894*nu3 + 7.570887009991635*nu4 + 0.0050741196269973188;
}
/* === END symbolic_fit: dA0_l3m2 === */

/* === BEGIN symbolic_fit: d2A0_l3m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=d2A0[(3,2)]
   form: nu<=^4, S_hat<=^3, 12 term(s) -- n_pars=12 (+ intercept=1.506e-04)
   command: python symbolic_fit.py --quantity d2A0[(3,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double d2A0_l3m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -0.0087086191973626288*S_hat*nu + 0.17567350168724297*S_hat*nu2 - 0.55861498809780707*S_hat*nu3 - 0.00071443914465534779*S_hat + 0.011261557565820564*S_hat2*nu - 0.04437122324119392*S_hat2*nu2 - 0.0065490724179970115*S_hat3*nu + 0.00082391103956466728*S_hat3 - 0.0029710387085244232*nu - 0.027603250879980699*nu2 + 0.1877204157115516*nu3 - 0.088480795947656038*nu4 + 0.00015057780185964928;
}
/* === END symbolic_fit: d2A0_l3m2 === */

/* === BEGIN symbolic_fit: omg0_l3m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=omg0[(3,2)]
   form: nu<=^4, S_hat<=^3, 12 term(s) -- n_pars=12 (+ intercept=3.266e-01)
   command: python symbolic_fit.py --quantity omg0[(3,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 4 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double omg0_l3m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -0.71096531989738843*S_hat*nu + 4.1168313573374586*S_hat*nu2 + 1.0168167618772641*S_hat*nu3 + 0.068098620622313963*S_hat + 0.26491105213320609*S_hat2*nu + 1.3527088740862196*S_hat2*nu2 + 0.038496305303353143*S_hat3*nu + 0.090293032930638006*S_hat3 - 0.71255365677789828*nu + 21.928532996266327*nu2 - 149.07156340485452*nu3 + 297.82492631409286*nu4 + 0.3266310144397761;
}
/* === END symbolic_fit: omg0_l3m2 === */

/* === BEGIN symbolic_fit: domg0_l3m2 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=domg0[(3,2)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=1.212e-02)
   command: python symbolic_fit.py --quantity domg0[(3,2)] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 3 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 959e7328c5779be24aab931ac92fd6129a8a5499 */
static double domg0_l3m2_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.026244311255505071*S_hat*nu + 0.033901694533106215*S_hat*nu2 - 0.0018111547095922497*S_hat + 0.10555851575937732*S_hat2*nu - 0.015313315480674534*S_hat2 - 0.0025552256156627837*S_hat3 + 0.077896228744380847*nu - 0.84786934360590671*nu2 + 2.1937670547666461*nu3 + 0.012121857975000984;
}
/* === END symbolic_fit: domg0_l3m2 === */

/* === BEGIN symbolic_fit: cAmp_l3m2_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=cAmp[(3,2)][0]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=-1.083e+00)
   command: python symbolic_fit.py --quantity cAmp[(3,2)][0] --json primary/sxs_A22_v2_7modes_constrained_dx.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --degree 3 --max_power S_hat=3 --plot_slice --slice_show_1d --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l3m2_0_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 2.826090854610968*S_hat*nu - 9.6278315994569503*S_hat*nu2 - 0.51031845265622922*S_hat - 3.2323377018614812*S_hat2*nu + 0.40871686139002289*S_hat2 - 0.97291942852033031*S_hat3 + 3.5494992082499319*nu + 10.338755856872325*nu2 - 37.289419420376397*nu3 - 1.0826568763982063;
}
/* === END symbolic_fit: cAmp_l3m2_0 === */

/* === BEGIN symbolic_fit: cphf_l3m2_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=cphf[(3,2)][0]
   (fit under model_Ph='ext_ph1_a21' -- SOLE free phase-decay coefficient,
   see QNMHybridFitCab_rngv0_lm's own k32 case)
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=4.370e+00)
   command: python symbolic_fit.py --quantity cphf[(3,2)][0] --json primary/sxs_A22_v2_5modes.json --features nu S_hat --degree 3 --max_power S_hat=3 --dump_json global/gfits.json --dump_expr global/l3m2.c
   git commit: a2f7fb15699f65b2f4e2cc92e6ed11fe6d781ee7 */
static double cphf_l3m2_0_sym(double S_hat, double nu) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -14.25536156638346*S_hat*nu + 2.9404198510313599*S_hat*nu2 + 3.8796829423350814*S_hat - 25.056832735797915*S_hat2*nu + 4.6491349637101491*S_hat2 + 1.6722298441320991*S_hat3 - 10.695067366090159*nu + 43.153606712779499*nu2 - 145.34145100630292*nu3 + 4.3699150824886361;
}
/* === END symbolic_fit: cphf_l3m2_0 === */

/* === BEGIN symbolic_fit: A0_l3m3 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chiSdeltaA', 'delta'], degree=3, quantity=A0[(3,3)]
   form: nu<=^2, chiSdeltaA<=^2, delta<=^3, 8 term(s) -- n_pars=8 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity A0[(3,3)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chiSdeltaA delta --require_vars_any delta chiSdeltaA --abs_fit --parity odd --dump_json global/gfits.json --dump_expr global/l3m3.c
   git commit: 63a5d358f36e079d7b0bdd9e9ae2c0c864f72da5 */
static double A0_l3m3_sym(double nu, double chiSdeltaA, double delta) {
    double chiSdeltaA2 = chiSdeltaA*chiSdeltaA;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return fabs(0.10019142949074661*chiSdeltaA*delta2 - 0.077360744443806861*chiSdeltaA*nu + 1.0716320099956012*chiSdeltaA*nu2 + 0.024674704568193397*chiSdeltaA2*delta + 0.12642912240972282*delta*nu + 1.9774856523097617*delta*nu2 + 0.53282129572856607*delta + 0.027104806089668997*delta3);
}
/* === END symbolic_fit: A0_l3m3 === */

/* === BEGIN symbolic_fit: dA0_l3m3 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chiSdeltaA', 'delta'], degree=3, quantity=dA0[(3,3)]
   form: nu<=^2, chiSdeltaA<=^2, delta<=^3, 9 term(s) -- n_pars=9 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity dA0[(3,3)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chiSdeltaA delta --require_vars_any delta chiSdeltaA --abs_fit --parity odd --dump_json global/gfits.json --dump_expr global/l3m3.c --exclude_flag
   git commit: 63a5d358f36e079d7b0bdd9e9ae2c0c864f72da5 */
static double dA0_l3m3_sym(double nu, double chiSdeltaA, double delta) {
    double chiSdeltaA2 = chiSdeltaA*chiSdeltaA;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return fabs(-0.0022570918391428417*chiSdeltaA*delta2 + 0.00094830404182457795*chiSdeltaA*nu - 0.011606183243664999*chiSdeltaA*nu2 + 0.0015361243281552988*chiSdeltaA - 0.00078103693363285216*chiSdeltaA2*delta + 0.0018854883442828217*delta*nu + 0.065115416106430651*delta*nu2 + 0.0060660776888599773*delta - 0.0014758756882713578*delta3);
}
/* === END symbolic_fit: dA0_l3m3 === */

/* === BEGIN symbolic_fit: d2A0_l3m3 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chiSdeltaA', 'delta'], degree=3, quantity=d2A0[(3,3)]
   form: nu<=^2, chiSdeltaA<=^3, delta<=^3, 15 term(s) -- n_pars=15 (+ intercept=0.000e+00)
   command: python symbolic_fit.py --quantity d2A0[(3,3)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chiSdeltaA delta --require_vars_any delta chiSdeltaA --dump_json global/gfits.json --dump_expr global/l3m3.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double d2A0_l3m3_sym(double nu, double chiSdeltaA, double delta) {
    double chiSdeltaA2 = chiSdeltaA*chiSdeltaA;
    double chiSdeltaA3 = chiSdeltaA2*chiSdeltaA;
    double delta2 = delta*delta;
    double delta3 = delta2*delta;
    double nu2 = nu*nu;
    return 0.070713429985701862*chiSdeltaA*delta*nu - 0.01981719250322472*chiSdeltaA*delta + 0.025996521349099241*chiSdeltaA*delta2 - 0.0078311370101940714*chiSdeltaA*nu + 0.11676127101988835*chiSdeltaA*nu2 - 0.0053280266916916124*chiSdeltaA + 0.00041968649827892767*chiSdeltaA2*delta - 0.00059267446027737325*chiSdeltaA2*nu - 0.00028518427744671064*chiSdeltaA3 - 0.0068494983201033005*delta*nu + 0.0948570443800313*delta*nu2 - 0.0048125554677834149*delta + 0.055509230947772242*delta2*nu - 0.018619374971863618*delta2 + 0.022585437812640732*delta3;
}
/* === END symbolic_fit: d2A0_l3m3 === */

/* === BEGIN symbolic_fit: omg0_l3m3 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=omg0[(3,3)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=4.194e-01)
   command: python symbolic_fit.py --quantity omg0[(3,3)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --dump_json global/gfits.json --dump_expr global/l3m3.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double omg0_l3m3_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.28100780699747974*S_hat*nu + 0.31826173383759454*S_hat*nu2 + 0.13268234886987718*S_hat + 0.21786410666064165*S_hat2*nu + 0.091067291312612972*S_hat2 + 0.087004892366645242*S_hat3 + 0.28772666813959208*nu + 1.8591707896518077*nu2 - 3.3404988953993495*nu3 + 0.4194447814274806;
}
/* === END symbolic_fit: omg0_l3m3 === */

/* === BEGIN symbolic_fit: domg0_l3m3 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=domg0[(3,3)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=9.709e-03)
   command: python symbolic_fit.py --quantity domg0[(3,3)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --dump_json global/gfits.json --dump_expr global/l3m3.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double domg0_l3m3_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.043978292647914911*S_hat*nu - 0.15484515733246582*S_hat*nu2 - 0.0013934457765148922*S_hat - 0.0039874465281564278*S_hat2*nu - 0.0017526861503588443*S_hat2 - 0.0036568382230664611*S_hat3 + 0.02466592499460879*nu + 0.10005805979542916*nu2 - 0.24774955794793116*nu3 + 0.0097092410725968699;
}
/* === END symbolic_fit: domg0_l3m3 === */

/* === BEGIN symbolic_fit: cAmp_l3m3_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi_eff'], degree=3, quantity=cAmp[(3,3)][0]
   form: nu<=^3, chi_eff<=^3, 7 term(s) -- n_pars=7 (+ intercept=-9.380e-01)
   command: python symbolic_fit.py --quantity cAmp[(3,3)][0] --json primary/sxs_A22_v2_7modes_constrained_dx.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi_eff --selection exhaustive --plot_slice --z_max -0.01 --dump_json global/gfits.json --dump_expr global/l3m3.c --exclude_flagged
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l3m3_0_sym(double nu, double chi_eff) {
    double chi_eff2 = chi_eff*chi_eff;
    double chi_eff3 = chi_eff2*chi_eff;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 4.2948983521605815*chi_eff*nu - 1.8700017214472271*chi_eff + 2.3237739780026172*chi_eff2*nu - 0.38239105251624617*chi_eff2 + 0.79598259039823027*chi_eff3 + 1.3567729737353242*nu - 25.684173647551351*nu3 - 0.938036909478974;
}
/* === END symbolic_fit: cAmp_l3m3_0 === */

/* === BEGIN symbolic_fit: cphf_l3m3_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi_eff'], degree=3, quantity=cphf[(3,3)][0]
   form: nu<=^3, chi_eff<=^3, 7 term(s) -- n_pars=7 (+ intercept=3.036e+00)
   command: python symbolic_fit.py --quantity cphf[(3,3)][0] --json primary/sxs_A22_v2_7modes_constrained.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi_eff --selection exhaustive --plot_slice --z_min 1.5 --z_max 6 --dump_json global/gfits.json --dump_expr global/l3m3.c --filter_out "nu>0.24 && z>3.7"
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double cphf_l3m3_0_sym(double nu, double chi_eff) {
    double chi_eff2 = chi_eff*chi_eff;
    double chi_eff3 = chi_eff2*chi_eff;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -19.81605144599536*chi_eff*nu2 + 1.8391746692248969*chi_eff - 10.527483823516659*chi_eff2*nu + 2.782776383432489*chi_eff2 + 0.25841599053731368*chi_eff3 - 7.3485379922794252*nu + 78.59943036830532*nu3 + 3.0361046769903912;
}
/* === END symbolic_fit: cphf_l3m3_0 === */

/* === BEGIN symbolic_fit: A0_l4m4 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi44A'], degree=3, quantity=A0[(4,4)]
   form: nu<=^3, chi44A<=^2, 8 term(s) -- n_pars=8 (+ intercept=2.626e-01)
   command: python symbolic_fit.py --quantity A0[(4,4)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi44A --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double A0_l4m4_sym(double nu, double chi44A) {
    double chi44A2 = chi44A*chi44A;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.24974034365373982*chi44A*nu + 0.39632513182015078*chi44A*nu2 + 0.062207688296925037*chi44A - 0.10565886074431992*chi44A2*nu + 0.032379519365112491*chi44A2 - 0.6283656019806626*nu - 1.6597122597445315*nu2 + 5.2457492288217518*nu3 + 0.26261556955152909;
}
/* === END symbolic_fit: A0_l4m4 === */

/* === BEGIN symbolic_fit: dA0_l4m4 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi44A'], degree=3, quantity=dA0[(4,4)]
   form: nu<=^3, chi44A<=^3, 9 term(s) -- n_pars=9 (+ intercept=3.992e-03)
   command: python symbolic_fit.py --quantity dA0[(4,4)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi44A --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double dA0_l4m4_sym(double nu, double chi44A) {
    double chi44A2 = chi44A*chi44A;
    double chi44A3 = chi44A2*chi44A;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.0005431996413584728*chi44A*nu + 0.024192456914319323*chi44A*nu2 - 0.00018226364744450133*chi44A + 0.012154012241047434*chi44A2*nu - 0.0016318370356949799*chi44A2 - 0.0006235958201447349*chi44A3 + 0.011312478946891783*nu - 0.32346197683459238*nu2 + 0.92761308525414132*nu3 + 0.0039915294356153465;
}
/* === END symbolic_fit: dA0_l4m4 === */

/* === BEGIN symbolic_fit: d2A0_l4m4 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=d2A0[(4,4)]
   form: nu<=^3, S_hat<=^2, 8 term(s) -- n_pars=8 (+ intercept=-3.677e-04)
   command: python symbolic_fit.py --quantity d2A0[(4,4)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --dump_json global/gfits.json --dump_expr global/l4m4.c --exclude_flagged
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double d2A0_l4m4_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -0.00062527748817422818*S_hat*nu + 0.0023024434237113611*S_hat*nu2 + 0.00038474016152807667*S_hat - 0.0007509743633003108*S_hat2*nu + 0.00028441137583087758*S_hat2 + 0.0014199485658448134*nu - 0.027074591972534753*nu2 + 0.09262898321220818*nu3 - 0.00036771280130648424;
}
/* === END symbolic_fit: d2A0_l4m4 === */

/* === BEGIN symbolic_fit: omg0_l4m4 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=omg0[(4,4)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=5.618e-01)
   command: python symbolic_fit.py --quantity omg0[(4,4)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double omg0_l4m4_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.34317095800988706*S_hat*nu + 0.69959114500319886*S_hat*nu2 + 0.18305788816137517*S_hat + 0.45695248682538908*S_hat2*nu + 0.10607106671813557*S_hat2 + 0.11524618725425383*S_hat3 + 0.37584166630973975*nu + 2.8339027900714338*nu2 - 8.3332115540797727*nu3 + 0.56184451318977002;
}
/* === END symbolic_fit: omg0_l4m4 === */

/* === BEGIN symbolic_fit: domg0_l4m4 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=3, quantity=domg0[(4,4)]
   form: nu<=^3, S_hat<=^3, 9 term(s) -- n_pars=9 (+ intercept=1.332e-02)
   command: python symbolic_fit.py --quantity domg0[(4,4)] --json primary/sxs_A22_v2_7modes.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double domg0_l4m4_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return 0.041379045859718931*S_hat*nu - 0.11085384238315861*S_hat*nu2 - 0.0011317527683337688*S_hat + 0.015645184166220641*S_hat2*nu - 0.0047830627836451959*S_hat2 - 0.0041689450847381179*S_hat3 + 0.032391546712199792*nu + 0.19217058417649502*nu2 - 0.73481664369053545*nu3 + 0.013322663723426564;
}
/* === END symbolic_fit: domg0_l4m4 === */

/* === BEGIN symbolic_fit: cAmp_l4m4_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=cAmp[(4,4)][0]
   form: nu<=^4, S_hat<=^3, 12 term(s) -- n_pars=12 (+ intercept=8.731e-02)
   command: python symbolic_fit.py --quantity cAmp[(4,4)][0] --json primary/sxs_A22_v2_7modes_constrained_dx_44A2.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu S_hat --degree 4 --max_power S_hat=3 --plot_slice --slice_show_1d --exclude_flagged --z_min -0.05 --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l4m4_0_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    double nu4 = nu3*nu;
    return -0.25611032139561124*S_hat*nu + 0.47788966764634655*S_hat*nu2 + 0.91968754716626966*S_hat*nu3 - 0.0048026643047591727*S_hat - 0.46412251789386871*S_hat2*nu + 1.5239138506072194*S_hat2*nu2 - 0.035175145378365663*S_hat3*nu - 0.022416954365417213*S_hat3 + 0.29352895720277056*nu - 6.5234633056353992*nu2 + 52.359705284079972*nu3 - 123.41377892424252*nu4 + 0.087307771481732827;
}
/* === END symbolic_fit: cAmp_l4m4_0 === */

/* === BEGIN symbolic_fit: cAmp_l4m4_1 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'S_hat'], degree=4, quantity=cAmp[(4,4)][1]
   form: nu<=^3, S_hat<=^4, 13 term(s) -- n_pars=13 (+ intercept=-8.728e-01)
   command: python symbolic_fit.py --quantity cAmp[(4,4)][1] --json primary/sxs_A22_v2_7modes_constrained_dx_44A2.json --plot_err --testmass_min_spin -0.81 --testmass_max_spin 0.71 --features nu S_hat --degree 4 --max_power S_hat=4 nu=3 --plot_slice --slice_show_1d --exclude_flagged --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 2d979bc8d916112e7b4d20fd52438f25e97e122e (dirty working tree) */
static double cAmp_l4m4_1_sym(double nu, double S_hat) {
    double S_hat2 = S_hat*S_hat;
    double S_hat3 = S_hat2*S_hat;
    double S_hat4 = S_hat3*S_hat;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -9.1149765408860155*S_hat*nu + 211.04989643259489*S_hat*nu2 - 701.99726123646178*S_hat*nu3 - 0.46476297831961993*S_hat + 3.5550366255997861*S_hat2*nu - 17.721796956927786*S_hat2*nu2 + 0.37879800528051211*S_hat2 - 2.8436322623062282*S_hat3*nu - 0.6529791575315248*S_hat3 - 1.5093205750124796*S_hat4 - 0.096069324508374604*nu + 34.542119444007035*nu2 - 158.76153372218656*nu3 - 0.87276780188956626;
}
/* === END symbolic_fit: cAmp_l4m4_1 === */

/* === BEGIN symbolic_fit: cphf_l4m4_0 === */
/* symbolic_fit.py -- RFE-selected polynomial, features=['nu', 'chi_eff'], degree=3, quantity=cphf[(4,4)][0]
   form: nu<=^3, chi_eff<=^2, 6 term(s) -- n_pars=6 (+ intercept=3.130e+00)
   command: python symbolic_fit.py --quantity cphf[(4,4)][0] --json primary/sxs_A22_v2_7modes_constrained.json --plot_err --testmass_min_spin -0.51 --testmass_max_spin 0.71 --features nu chi_eff --selection exhaustive --plot_slice --z_min 1.5 --z_max 11.9 --dump_json global/gfits.json --dump_expr global/l4m4.c
   git commit: 3566bac08cc8d489f70d4895052d48a99b6a2c63 */
static double cphf_l4m4_0_sym(double nu, double chi_eff) {
    double chi_eff2 = chi_eff*chi_eff;
    double nu2 = nu*nu;
    double nu3 = nu2*nu;
    return -13.028293761914369*chi_eff*nu + 3.0878400767202701*chi_eff - 20.90463371920924*chi_eff2*nu + 4.2825407376106979*chi_eff2 - 192.72140398490055*nu2 + 919.90044033042204*nu3 + 3.1302213595614519;
}
/* === END symbolic_fit: cphf_l4m4_0 === */


/**
 * Function: rngv0_mu
 * -----------------
 *   Spheroidal-spherical mixing coefficient mu_{m,l,l',n=0}(af), Berti-
 *   Klein fits (arXiv:1408.1860). Hardcoded here for exactly the 18
 *   (m,l,l') combinations this file needs -- the diagonal ones (2,2),
 *   (3,3),(4,4),(5,5) (needed for eob_wav_ringdown_rngv0's base-mode
 *   normalization) plus (2,1),(3,2),(3,3->2),(4,3),(4,4->3) i.e. every
 *   mu that appears in the (3,2)-from-(2,2) and (4,3)-from-(3,3) mixing
 *   formulas -- TIMES TWO, for BOTH signs of m (mm below can be
 *   NEGATIVE, for af<0): the fit table has GENUINELY SEPARATE rows for
 *   +m and -m, not related by any simple sign flip (e.g. (m,l,lp)=
 *   (1,2,2) vs (-1,2,2) have completely different p1..p4 coefficients),
 *   so an af<0 remnant needs its OWN, independently-hardcoded -m row,
 *   not a derived one. Values taken verbatim from
 *   ~/repos/kerrorbits/kerrorbits/modemix_spheroidal_fits.txt (n'=0
 *   rows only), same fit form/sign convention documented in that repo's
 *   modemix_spheroidal_readme.txt and independently confirmed identical
 *   in eob_ringdown/py/spheroidal.py's own
 *   spheroidal_spherical_mixing_coefficient (which performs the SAME
 *   direct (m,l,lp) table lookup with the sign-flipped m, not a
 *   symmetry relation):
 *     mm,spin = (-m,-af) if af<0 else (m,af)      [af here is the ONLY
 *                                                   spin dependence -- a
 *                                                   single remnant spin]
 *     delta   = 1 if l==lp else 0
 *     re      = delta + p1r*spin^p2r + p3r*spin^p4r
 *     im      =         p1i*spin^p2i + p3i*spin^p4i
 *     mu      = (re + i*im) * (-1)^(l+lp)         [applied AGAIN if af<0]
 *     mu      = conj(mu)                          [the value actually used]
 */
static void rngv0_mu(int m, int l, int lp, double af, double *mu_re, double *mu_im)
{
  int mm = m;
  double spin = af;
  if (af < 0.0) { mm = -m; spin = -af; }

  double p1r,p2r,p3r,p4r,p1i,p2i,p3i,p4i;
  if      (mm== 1 && l==2 && lp==2) { p1r=-6.50602e-03;p2r=2.29605e+00;p3r=-3.08509e-03;p4r=9.09064e+00;p1i=-7.59772e-03;p2i=8.69142e-01;p3i=4.79185e-03;p4i=5.78945e+00; }
  else if (mm== 2 && l==2 && lp==2) { p1r=-7.39789e-03;p2r=2.88933e+00;p3r=-6.61369e-03;p4r=1.71287e+01;p1i= 1.53046e-02;p2i=1.21928e+00;p3i=-9.34293e-03;p4i=2.49915e+01; }
  else if (mm== 2 && l==3 && lp==2) { p1r=-1.03512e-01;p2r=1.22285e+00;p3r=-5.74989e-02;p4r=8.70536e+00;p1i=-1.60040e-02;p2i=9.53385e-01;p3i= 1.00344e-02;p4i=1.47550e+01; }
  else if (mm== 2 && l==3 && lp==3) { p1r=-2.51626e-02;p2r=2.43323e+00;p3r=-1.30029e-02;p4r=1.09648e+01;p1i=-3.23812e-02;p2i=9.21248e-01;p3i= 1.88165e-02;p4i=1.06988e+01; }
  else if (mm== 3 && l==3 && lp==3) { p1r=-1.20858e-02;p2r=2.94266e+00;p3r=-1.12402e-02;p4r=1.72866e+01;p1i=-1.72988e-02;p2i=8.51080e-01;p3i= 1.43925e-02;p4i=5.98677e+00; }
  else if (mm== 3 && l==4 && lp==3) { p1r=-1.32724e-01;p2r=1.24145e+00;p3r=-7.34932e-02;p4r=8.51670e+00;p1i=-1.15656e-02;p2i=9.01101e-01;p3i= 7.32291e-03;p4i=1.17007e+01; }
  else if (mm== 3 && l==4 && lp==4) { p1r=-3.42425e-02;p2r=2.59986e+00;p3r=-2.12509e-02;p4r=1.25368e+01;p1i=-4.54823e-02;p2i=9.25823e-01;p3i= 2.84355e-02;p4i=1.14204e+01; }
  else if (mm== 4 && l==4 && lp==4) { p1r=-1.45512e-02;p2r=2.96007e+00;p3r=-1.40395e-02;p4r=1.75478e+01;p1i=-3.40880e-02;p2i=8.81775e-01;p3i= 2.48362e-02;p4i=8.29363e+00; }
  else if (mm== 5 && l==5 && lp==5) { p1r=-1.56530e-02;p2r=2.96856e+00;p3r=-1.56783e-02;p4r=1.78822e+01;p1i=-4.53719e-02;p2i=9.00055e-01;p3i= 3.20586e-02;p4i=9.31368e+00; }
  else if (mm==-1 && l==2 && lp==2) { p1r=-5.01437e-03;p2r=1.97161e+00;p3r= 3.89867e-04;p4r=2.96189e+00;p1i=-4.98154e-02;p2i=1.00177e+00;p3i= 2.47007e-03;p4i=4.38106e+00; }
  else if (mm==-2 && l==2 && lp==2) { p1r=-1.43708e-02;p2r=2.11765e+00;p3r= 1.03499e-02;p4r=2.22856e+00;p1i=-7.01457e-02;p2i=1.00458e+00;p3i= 6.65951e-04;p4i=3.52711e+00; }
  else if (mm==-2 && l==3 && lp==2) { p1r=-1.34751e-01;p2r=1.08821e+00;p3r= 7.96321e-02;p4r=1.27858e+00;p1i=-1.74388e-02;p2i=1.01083e+00;p3i= 5.15606e-03;p4i=1.82061e+00; }
  else if (mm==-2 && l==3 && lp==3) { p1r=-2.00333e-02;p2r=2.03214e+00;p3r= 7.15335e-03;p4r=2.49949e+00;p1i=-8.94720e-02;p2i=1.00714e+00;p3i= 2.71266e-03;p4i=3.76609e+00; }
  else if (mm==-3 && l==3 && lp==3) { p1r=-1.78203e-01;p2r=2.15584e+00;p3r= 1.73530e-01;p4r=2.16591e+00;p1i=-7.18064e-02;p2i=1.01171e+00;p3i= 2.99296e-04;p4i=5.06507e+00; }
  else if (mm==-3 && l==4 && lp==3) { p1r=-1.55284e-01;p2r=1.08704e+00;p3r= 9.09275e-02;p4r=1.31882e+00;p1i=-1.63145e-02;p2i=1.04521e+00;p3i= 9.11357e-03;p4i=1.65083e+00; }
  else if (mm==-3 && l==4 && lp==4) { p1r=-5.85885e-01;p2r=2.17527e+00;p3r= 5.73950e-01;p4r=2.18532e+00;p1i=-8.41048e-02;p2i=1.00883e+00;p3i= 1.66840e-03;p4i=3.77298e+00; }
  else if (mm==-4 && l==4 && lp==4) { p1r=-1.84411e-01;p2r=2.14629e+00;p3r= 1.79545e-01;p4r=2.15630e+00;p1i=-7.45925e-02;p2i=1.01474e+00;p3i= 1.84831e-04;p4i=3.40093e+01; }
  else if (mm==-5 && l==5 && lp==5) { p1r=-1.77413e-01;p2r=2.13982e+00;p3r= 1.72488e-01;p4r=2.14990e+00;p1i=-7.73863e-02;p2i=1.01807e+00;p3i= 1.67690e-04;p4i=7.54301e+00; }
  else {
    errorexit("rngv0_mu: no Berti-Klein mixing fit hardcoded for this (m,l,l') -- "
             "only the combinations needed for (2,1),(2,2),(3,2),(3,3),(4,3),"
             "(4,4),(5,5) are available.\n");
    p1r=p2r=p3r=p4r=p1i=p2i=p3i=p4i=0.0; /* unreached, silences -Wmaybe-uninitialized */
  }

  const double delta = (l == lp) ? 1.0 : 0.0;
  const double re_part = delta + p1r*pow(spin,p2r) + p3r*pow(spin,p4r);
  const double im_part =         p1i*pow(spin,p2i) + p3i*pow(spin,p4i);
  const double sign = ((l+lp) % 2 == 0) ? 1.0 : -1.0; /* (-1)^(l+lp) */

  double mu_r = re_part*sign;
  double mu_i = im_part*sign;
  if (af < 0.0) { mu_r *= sign; mu_i *= sign; }

  *mu_re =  mu_r; /* conj() below only flips the imaginary part */
  *mu_im = -mu_i;
}

/**
 *  Function: QNMHybridFitCab_rngv0_lm
 *  ----------------------------------
 *  Postpeak-template coefficients + NQC target point for mode k
 *  (KMAX index), new ringdown-NQC model. Generalizes the original
 *  (2,2)-only QNMHybridFitCab_rngv0 to any of the modes this file
 *  supports (see eob_wav_ringdown_rngv0's own mode-support guard).
 *
 *  QNM complex frequency (sigmar,sigmai = alpha1,omega1): Kerr
 *  perturbation theory, not something the (nu,spin) global-fit surfaces
 *  replace. (2,2) keeps its own hardcoded fit (from QNMHybridFitCab's
 *  spinning branch) -- QNM_coefs()'s own (2,2) entry is a different,
 *  close-but-not-identical fit for the same physical quantity (differs
 *  at the 1e-4-1e-3 level across spin); every other mode uses QNM_coefs
 *  (TEOBResumSFits.c, covers exactly this mode set).
 *
 *  A0/dA0/d2A0/omg0/domg0 come from this mode's own global-fit surface,
 *  evaluated at THIS binary's own physical point -- each mode (k21/k22/
 *  k32/k33/k44 below) reads its own fit functions directly, with its own
 *  feature set per quantity (see this file's own top-of-file docstring);
 *  (4,3)/(5,5) have none yet, so these are all 0. Already PLAIN (not
 *  hat-normalized), used exactly as returned, with NO un-normalization
 *  step below.
 *
 *  Amplitude coefficients (ca1..ca5) implement waveform_fit.py's
 *  'ext_tanhcosh_A2' template exactly:
 *    y(x) = ca1*tanh(ca2 x+ca3) + ca4 + ca5/cosh(ca2 x+ca3)
 *  matching A0, dA0, d2A0 at x=0 by construction (ca2,ca3 are the two
 *  free/fitted shape coefficients, as for (2,2) and (4,4)) -- UNLESS the
 *  mode is (2,1)/(3,2)/(3,3), in which case cA2 is instead fixed analytically at
 *  0.5*alpha21_k and cA3 is the mode's sole fitted shape coefficient
 *  ('ext_tanhcosh_A1'); the algebra is identical either way, only which
 *  of cA2/cA3 is "the fit" differs. Guarded against cA2==0 (the
 *  placeholder value): the algebra below divides by SQ(cA2), which a
 *  genuine fit (or the fixed 0.5*alpha21_k) is never exactly 0 at, but
 *  the placeholder always is.
 *
 *  Phase coefficients (cb1..cb3) implement the SAME algebra for both of
 *  this file's phase templates:
 *    phase(x) = -cb1*log((1+cb3*exp(-cb2 x))/(1+cb3))
 *  with cb2=d1f, cb3=d2f, and cb1 fixed by delta_omg0 = Im(sigma_plus1)
 *  - Mbh*omg0 (the Mbh factor is NOT optional: omg0 here is in
 *  TOTAL-mass units, matching the EOB-literature omg_mrg convention,
 *  while sigmai/omega1 are in REMNANT-mass (Mbh) units, the QNM-table's
 *  own natural normalization -- see compare_global_fit.py's
 *  build_global_overrides for the identical relation, verified there to
 *  machine precision). For (2,2), d1f/d2f are BOTH free/fitted
 *  (cphf0/cphf1, 'ext_ph2'). For (2,1)/(3,2)/(3,3)/(4,4) ('ext_ph1_a21'),
 *  only ONE coefficient is fitted (cphf0) and the other is fixed
 *  analytically at alpha21_k (the SAME QNM_coefs value cA2 above is
 *  fixed at, halved) -- the caller passes d1f=alpha21_k, d2f=cphf0 in
 *  that case, which reproduces ext_ph1_a21's formula exactly through
 *  this same algebra. Guarded against d1f==0 or d2f==0 (placeholder)
 *  for the same reason as cA2 above.
 *
 *  With every placeholder coefficient 0, both guards trigger and
 *  ca1=ca4=ca5=ca2=ca3=cb1=cb2=cb3=0 -- eob_wav_ringdown_template_rngv0
 *  then returns amp=0 identically (phase is finite but irrelevant,
 *  multiplied by 0 amplitude everywhere it's used).
 *
 *   @param[in] k : KMAX mode index (see eob_wav_ringdown_rngv0's own guard
 *     for the supported set)
 *   @param[in] nu,X1,X2,chi1,chi2,Mbh,abh
 *   @param[out] ca1,ca2,ca3,ca4,ca5 : amplitude template coefficients
 *   @param[out] cb1,cb2,cb3         : phase template coefficients
 *   @param[out] sigmar,sigmai       : QNM complex frequency (Mbh units)
 *   @param[out] A0_out,dA0_out,d2A0_out,omg0_out,domg0_out : NQC target
 *     point (plain, un-normalized, at t0) -- see
 *     eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0. d2A0_out is this mode's OWN
 *     value (needed to combine (3,2)/(4,3)'s own spheroidal target with
 *     (2,2)/(3,3)'s spherical one via rngv0_mix_target_at_point -- see
 *     there); for modes that don't need mixing it can simply be ignored.
 */
/**
 * Function: rngv0_build_template_coeffs
 * --------------------------------------
 *   Given a target point (A0,dA0,d2A0,omg0), this mode's own QNM
 *   (alpha1,omega1), and its own template SHAPE (cA2,cA3,d1f,d2f, from
 *   a (nu,spin) fit surface), build the ext_tanhcosh_A2/ext_ph2
 *   coefficients ca1..cb3 -- the exact algebra QNMHybridFitCab_rngv0_lm
 *   itself uses, factored out so it can ALSO be called with a target
 *   point that is NOT read directly off a fit surface (see
 *   eob_wav_ringdown_rngv0's (3,2)/(4,3) branches, which derive the target
 *   by properly mixing (2,2)'s/(3,3)'s own target with (3,2)'s/(4,3)'s
 *   own natural spherical inspiral value -- see rngv0_mix_target_at_point).
 *   See QNMHybridFitCab_rngv0_lm's own docstring for the ext_tanhcosh_A2/
 *   ext_ph2 formulas and the cA2==0/d1f==0||d2f==0 (placeholder) guards.
 *
 *   Units: A0/dA0/d2A0/omg0 are d/dt values (t in units of M); the
 *   template coefficients are in x = t/Mbh - t0. dA0/d2A0 are converted
 *   to d/dx inside (factors Mbh, Mbh^2) and omg0 via delta_omg0 =
 *   omega1 - Mbh*omg0, so at x=0 the template has A=A0, dA/dt=dA0,
 *   d2A/dt2=d2A0 (see eob_wav_ringdown_ADeriv_rngv0 for the inverse).
 */
static void rngv0_build_template_coeffs(double A0, double dA0, double d2A0,
                                      double alpha1, double omega1, double Mbh, double omg0,
                                      double cA2, double cA3, double d1f, double d2f,
                                      double *ca1, double *ca2, double *ca3, double *ca4, double *ca5,
                                      double *cb1, double *cb2, double *cb3)
{
  const double delta_omg0 = omega1 - Mbh*omg0;

  if (cA2 == 0.0) {
    *ca1 = 0.0; *ca4 = 0.0; *ca5 = 0.0; *ca2 = 0.0; *ca3 = 0.0;
  } else {
    const double s3   = sinh(cA3);
    const double c3   = cosh(cA3);
    const double t3   = tanh(cA3);
    const double s2c3 = sinh(2.*cA3);
    const double c2c3 = cosh(2.*cA3);
    /* dA0/d2A0 are d/dt (t in units of M, as measured by the Python
       PrimaryFit and globally fit that way); the template lives in
       x = t/Mbh - t0, so convert: dA/dx = Mbh*dA0, d2A/dx2 = Mbh^2*d2A0.
       Requires cA2/cA3 fitted in the same convention (Python fits tagged
       template_derivs='dx'). */
    const double dA0x  = Mbh*dA0;
    const double d2A0x = Mbh*Mbh*d2A0;
    const double Aa   = A0*alpha1 + dA0x;
    const double Ab   = A0*alpha1*alpha1 + d2A0x + 2.*alpha1*dA0x;
    *ca1 = -0.5/SQ(cA2) * ( cA2*Aa*(c2c3-3.) + Ab*s2c3 );
    *ca4 = A0 + Ab*SQ(c3)/SQ(cA2) + Aa*c3*s3/cA2;
    *ca5 = -c3/SQ(cA2) * ( Ab + 2.*cA2*Aa*t3 );
    *ca2 = cA2;
    *ca3 = cA3;
  }

  if (d1f == 0.0 || d2f == 0.0) {
    *cb1 = 0.0; *cb2 = 0.0; *cb3 = 0.0;
  } else {
    *cb1 = delta_omg0*(1. + d2f)/(d1f*d2f);
    *cb2 = d1f;
    *cb3 = d2f;
  }
}

void QNMHybridFitCab_rngv0_lm(int k, double nu, double X1, double X2, double chi1, double chi2,
                            double Mbh, double abh,
                            double *ca1, double *ca2, double *ca3, double *ca4, double *ca5,
                            double *cb1, double *cb2, double *cb3,
                            double *sigmar, double *sigmai,
                            double *A0_out, double *dA0_out, double *d2A0_out,
                            double *omg0_out, double *domg0_out,
                            double *cA2_out, double *cA3_out, double *d1f_out, double *d2f_out)
{
  const int k22 = 1;
  const double af  = abh;

  double alpha1, omega1;
  double alpha21_k = 0.0;  /* only meaningful (and only ever used) for
                              (2,1)/(3,2)/(3,3)/(4,4) below -- (2,2)
                              never needs it, its own hardcoded fit below
                              is untouched */
  if (k == k22) {
    const double af2 = SQ(af);
    const double af3 = af2*af;
    const double omega1_c = -0.0598837831*af3 + 0.8082136788*af2 - 1.7408467418*af + 1;
    const double omega1_d = -0.2358960279*af3 + 1.3152369374*af2 - 2.0764065380*af + 1;
    omega1 =  0.3736716844 * (omega1_c/omega1_d);

    const double alpha1_c =  0.1211263886*af3 + 0.7015835813*af2 - 1.8226060896*af + 1;
    const double alpha1_d =  0.0811633377*af3 + 0.7201166020*af2 - 1.8002031358*af + 1;
    alpha1 =  0.0889623157 * (alpha1_c/alpha1_d);
  } else {
    double alpha21[KMAX], alpha1_arr[KMAX], omega1_arr[KMAX];
    QNM_coefs(af, alpha21, alpha1_arr, omega1_arr);
    alpha1 = alpha1_arr[k];
    omega1 = omega1_arr[k];
    alpha21_k = alpha21[k];
  }

  /* (nu, spin) global-fit surface coordinates -- Shat for the eq. 63
     un-normalization AND the fit surfaces' own first argument (S_hat,
     nu), same formula QNMHybridFitCab/compute_spin_variables already
     use. a0 IS chi_eff (X1*chi1+X2*chi2, the mass-weighted spin average)
     -- kept as a local only because Shat is built from it. */
  const double a1c  = X1*chi1;
  const double a2c  = X2*chi2;
  const double a0   = a1c + a2c;
  const double a12  = a1c - a2c;
  const double X12  = X1 - X2;
  const double Shat = 0.5*(a0 + X12*a12);

  /* (2,1)/(3,2)/(3,3)/(4,4) below all use the 1-free-parameter shape
     ansatz: cA2 is FIXED at 0.5*alpha21_k (not fit), and cA3 comes
     directly from that mode's own cAmp0 fit surface -- (2,2) is the
     only mode with a real, independently-fit cA2 (cAmp0) AND cA3
     (cAmp1) pair. Phase side, same pattern: d1f (-> cb2 in
     rngv0_build_template_coeffs) is FIXED at alpha21_k, and d2f comes
     from that mode's own cphf0 fit surface -- swapped relative to
     (2,2)'s own cphf0/cphf1 (-> d1f/d2f) slotting so that
     rngv0_build_template_coeffs's algebra (cb1=delta_omg0*(1+d2f)/
     (d1f*d2f), cb2=d1f, cb3=d2f) matches waveform_fit.py's ext_ph1_a21
     (d2c=alpha21 fixed, d1c=delta_omg0*(1+d1f)/(d2c*d1f), d1f=cphf0 the
     one free coefficient) term-by-term with d1f(here)=alpha21_k,
     d2f(here)=cphf0. */
  const int k21 = 0;
  const int k32 = 3;
  const int k33 = 4;
  const int k44 = 8;

  double A0, dA0, d2A0, omg0, domg0, cA2, cA3, d1f, d2f;
  if (k == k44) {
    /* (4,4) is an EVEN-m mode, so its point-value quantities do NOT need
       to vanish at the equal-mass/equal-spin point -- A0/dA0 are fit
       directly (no fabs, no --parity odd) against (nu, chi44A),
       chi44A = (1-5 nu) chi_S + chi_A X12 (chi_S=0.5(chi1+chi2),
       chi_A=0.5(chi1-chi2) -- comparable_mass_fitter.py's
       compute_spin_variables), an EVEN (swap-invariant) spin
       combination, NOT chi21A/chiSdeltaA-like. d2A0 takes plain
       (nu, S_hat) (SAME Shat local), same as omg0/domg0, and so do
       cAmp0/cAmp1; cphf0 plain (nu, chi_eff=a0). */
    const double chi_S   = 0.5*(chi1 + chi2);
    const double chi_A   = 0.5*(chi1 - chi2);
    const double chi44A  = (1. - 5.*nu)*chi_S + chi_A*X12;
    A0    = A0_l4m4_sym(nu, chi44A);
    dA0   = dA0_l4m4_sym(nu, chi44A);
    d2A0  = d2A0_l4m4_sym(nu, Shat);
    omg0  = omg0_l4m4_sym(nu, Shat);
    domg0 = domg0_l4m4_sym(nu, Shat);
    /* amplitude: 2-parameter ext_tanhcosh_A2 (cA2, cA3 both fitted, in
       (nu, S_hat)), same template as (2,2) -- the 1-parameter version
       (cA2 fixed at 0.5*alpha21_k) fit the NR (4,4) much worse once the
       d/dt -> d/dx convention was fixed (2026-12-08). Phase unchanged
       (ext_ph1_a21: d1f fixed, d2f fitted). */
    cA2   = cAmp_l4m4_0_sym(nu, Shat);
    cA3   = cAmp_l4m4_1_sym(nu, Shat);
    d1f   = alpha21_k;
    d2f   = cphf_l4m4_0_sym(nu, a0);
  } else if (k == k33) {
    /* (3,3) is an ODD-m mode: A0/dA0/d2A0 need the swap-odd
       chiSdeltaA = chi_S*X12 + chi_A (chi_S=0.5(chi1+chi2),
       chi_A=0.5(chi1-chi2) -- comparable_mass_fitter.py's
       compute_spin_variables), NOT (S_hat, nu) -- ONE combination here
       (unlike (2,1)'s own chi21A vs chi21D split), used for all three.
       omg0/domg0 take plain (nu, S_hat) (SAME Shat local), cAmp0/cphf0
       plain (nu, chi_eff=a0). */
    const double chi_S      = 0.5*(chi1 + chi2);
    const double chi_A      = 0.5*(chi1 - chi2);
    const double chiSdeltaA = chi_S*X12 + chi_A;
    A0    = A0_l3m3_sym(nu, chiSdeltaA, X12);
    dA0   = dA0_l3m3_sym(nu, chiSdeltaA, X12);
    d2A0  = d2A0_l3m3_sym(nu, chiSdeltaA, X12);
    omg0  = omg0_l3m3_sym(nu, Shat);
    domg0 = domg0_l3m3_sym(nu, Shat);
    cA2   = 0.5*alpha21_k;
    cA3   = cAmp_l3m3_0_sym(nu, a0);
    d1f   = alpha21_k;
    d2f   = cphf_l3m3_0_sym(nu, a0);
  } else if (k == k21) {
    /* (2,1)'s own fit functions don't share one single argument
       convention: A0 needs the swap-odd chi21A = chi_S/(1-1.3 nu) X12 +
       chi_A, dA0/d2A0
       the slightly different chi21D = chi_S/(1-2.0 nu) X12 + chi_A
       (chi_S=0.5(chi1+chi2), chi_A=0.5(chi1-chi2) -- comparable_mass_
       fitter.py's compute_spin_variables), omg0/domg0 plain (nu, S_hat),
       and cAmp0/cphf0 plain (nu, chi_eff=a0) -- three DIFFERENT second
       arguments for one mode. */
    const double chi_S  = 0.5*(chi1 + chi2);
    const double chi_A  = 0.5*(chi1 - chi2);
    const double chi21A = chi_S/(1. - 1.3*nu)*X12 + chi_A;
    const double chi21D = chi_S/(1. - 2.0*nu)*X12 + chi_A;
    /* CLAMP (2026-12-08): outside the NR/test-mass training data the
       (2,1) amplitude fits extrapolate to a template whose amplitude
       crosses ZERO after attachment (|h21| < 0, down to -1.3*A0) -- at
       small nu (q >~ 15) with high positive spins (chi_eff >~ 0.8). The
       training data only reach chi ~ 0.70 at nu -> 0 (test-mass spins
       used in the fits: [-0.51, 0.71]) and ~0.97 at nu = 0.25, roughly
       linearly in between, so the spin arguments of the AMPLITUDE fits
       (A0, dA0, d2A0, cAmp) are capped at that upper envelope:
         chi_max(nu) = 0.70 + 0.27*nu/0.25 = 0.70 + 1.08*nu.
       Checked on a (q in [1,1000], chi1,chi2 in [-0.99,0.99]) grid: removes
       every negative-amplitude point (187 -> 0) and changes none of the
       training configurations. Phase/frequency fits (omg0, domg0, cphf)
       are left unclamped (no problem found there). See
       eob_ringdown/py/generic_q/history/ (2026-12-08 notes). */
    const double chi21_max = 0.70 + 1.08*nu;
    const double chi21A_c  = MIN(chi21A, chi21_max);
    const double chi21D_c  = MIN(chi21D, chi21_max);
    const double a0_21c    = MIN(a0,     chi21_max);
    A0    = A0_l2m1_sym(nu, chi21A_c, X12);
    dA0   = dA0_l2m1_sym(nu, chi21D_c, X12);
    d2A0  = d2A0_l2m1_sym(nu, chi21D_c, X12);
    omg0  = omg0_l2m1_sym(nu, Shat);
    domg0 = domg0_l2m1_sym(nu, Shat);
    cA2   = 0.5*alpha21_k;
    cA3   = cAmp_l2m1_0_sym(nu, a0_21c);
    d1f   = alpha21_k;
    d2f   = cphf_l2m1_0_sym(nu, a0);
  } else if (k == k22) {
    /* (2,2) is the only mode with a real, independently-fit cA2/cA3
       (cAmp0/cAmp1) AND d1f/d2f (cphf0/cphf1) pair. (4,4) also fits both
       cA2/cA3 but fixes d1f; every other mode fixes one of each
       analytically at alpha21_k. */
    A0    = A0_l2m2_sym(Shat, nu);
    dA0   = dA0_l2m2_sym(Shat, nu);
    d2A0  = d2A0_l2m2_sym(Shat, nu);
    omg0  = omg0_l2m2_sym(Shat, nu);
    domg0 = domg0_l2m2_sym(Shat, nu);
    cA2   = cAmp_l2m2_0_sym(Shat, nu);
    cA3   = cAmp_l2m2_1_sym(Shat, nu);
    d1f   = cphf_l2m2_0_sym(Shat, nu);
    d2f   = cphf_l2m2_1_sym(Shat, nu);
  } else if (k == k32) {
    A0    = A0_l3m2_sym(Shat, nu);
    dA0   = dA0_l3m2_sym(Shat, nu);
    d2A0  = d2A0_l3m2_sym(Shat, nu);
    omg0  = omg0_l3m2_sym(Shat, nu);
    domg0 = domg0_l3m2_sym(Shat, nu);
    cA2   = 0.5*alpha21_k;
    cA3   = cAmp_l3m2_0_sym(Shat, nu);
    d1f   = alpha21_k;
    d2f   = cphf_l3m2_0_sym(Shat, nu);
  } else {
    /* (4,3)/(5,5): no fit yet -- identically 0, faded out by NQC
       approaching t0 (see this file's own top-of-file docstring). */
    A0 = dA0 = d2A0 = omg0 = domg0 = 0.0;
    cA2 = cA3 = d1f = d2f = 0.0;
  }

  /* A0/dA0/d2A0 above are already PLAIN (not hat-normalized) --
     no un-normalization step here. */
  rngv0_build_template_coeffs(A0, dA0, d2A0, alpha1, omega1, Mbh, omg0, cA2, cA3, d1f, d2f,
                            ca1, ca2, ca3, ca4, ca5, cb1, cb2, cb3);

  *sigmar = alpha1;
  *sigmai = omega1;

  if (A0_out)    *A0_out    = A0;
  if (dA0_out)   *dA0_out   = dA0;
  if (d2A0_out)  *d2A0_out  = d2A0;
  if (omg0_out)  *omg0_out  = omg0;
  if (domg0_out) *domg0_out = domg0;
  if (cA2_out)   *cA2_out   = cA2;
  if (cA3_out)   *cA3_out   = cA3;
  if (d1f_out)   *d1f_out   = d1f;
  if (d2f_out)   *d2f_out   = d2f;
}

/**
 * Function: eob_wav_ringdown_template_rngv0
 * ----------------------------------------
 *   New (2,2) postpeak template -- tanh+1/cosh amplitude
 *   (waveform_fit.py's 'ext_tanhcosh_A2'), single-exponential-log phase
 *   ('ext_ph2') -- same psi[0]/psi[1] output convention as
 *   eob_wav_ringdown_template (amplitude, and MINUS(phase-omega*x) for
 *   the phase).
 *
 *   logarg is clamped to a tiny positive floor rather than left free to
 *   go non-positive: a (nu,spin) fit surface evaluated near/outside its
 *   own calibrated domain can produce a cb2/cb3 pair for which
 *   (1+cb3*exp(-cb2*x))/(1+cb3) crosses 0 near x=0, and log() of that is
 *   NaN -- corrupting the whole waveform once the ringdown tail feeds a
 *   downstream cubic-spline resample (interp_uniform_grid). No effect
 *   for (cb1,cb2,cb3) in the physically-intended regime.
 */
void eob_wav_ringdown_template_rngv0(double x,
                                   double ca1, double ca2, double ca3, double ca4, double ca5,
                                   double cb1, double cb2, double cb3,
                                   double sigmar, double sigmai, double *psi)
{
  const double z     = ca2*x + ca3;
  const double amp   = ca1*tanh(z) + ca4 + ca5/cosh(z);
  double logarg = (1. + cb3*exp(-cb2*x))/(1. + cb3);
  if (!(logarg > 0.0)) logarg = 1e-300; /* catches NaN (Inf-Inf/...) too */
  const double phase = -cb1*log(logarg);
  psi[0] = amp * exp(-sigmar*x);
  psi[1] = -(phase - sigmai*x);
}

/**
 * Function: eob_wav_ringdown_ADeriv_rngv0
 * ---------------------------------------
 *   Analytic (A, dA/dx, d2A/dx2, Omega, dOmega/dx) of the SAME template
 *   eob_wav_ringdown_template_rngv0 uses, at a general template-argument
 *   x -- needed to move the NQC-matching/attachment point away from
 *   x=0 (EOBPars->A22_t0_shift): the (nu,spin) fit surfaces
 *   (QNMHybridFitCab_rngv0_lm) only give A0/dA0/d2A0/omega0/domega0 AT
 *   x=0 (that's where they're calibrated, the true |h| peak), so
 *   matching anywhere else needs these evaluated from the template's
 *   own closed form instead -- same role as the old model's
 *   eob_nqc_point_postpeak, but for THIS template's amplitude ansatz
 *   (has the extra ca5/cosh(z) term postpeak's plain tanh doesn't) and
 *   its phase ansatz with only cb1,cb2,cb3 (postpeak's more general
 *   c1phi..c4phi with c4phi==0).
 *   Used by the direct base-mode NQC target (this file's own
 *   eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0); the mixed-mode target reads
 *   the fit outputs directly instead.
 *
 *   Amplitude: z=ca2*x+ca3, amp=ca1*tanh(z)+ca4+ca5/cosh(z),
 *   A(x)=amp*exp(-sigmar*x).
 *   d(amp)/dz = (ca1-ca5*sinh(z))/cosh(z)^2, so d(amp)/dx =
 *   ca2*d(amp)/dz [chain rule, dz/dx=ca2 const].
 *   d2(amp)/dz2 = -2*ca1*sinh(z)/cosh(z)^3 - 2*ca5/cosh(z)^3 +
 *   ca5/cosh(z) [differentiating d(amp)/dz again; d/dz(1/cosh^2 z) =
 *   -2 sinh(z)/cosh^3(z), d/dz(sinh(z)/cosh^2(z)) = (2-cosh^2(z))/
 *   cosh^3(z) via the quotient rule + cosh^2-sinh^2=1], so
 *   d2(amp)/dx2 = ca2^2*d2(amp)/dz2.
 *   dA/dx = exp(-sigmar*x)*(d(amp)/dx - sigmar*amp);
 *   d2A/dx2 = exp(-sigmar*x)*(d2(amp)/dx2 - 2*sigmar*d(amp)/dx +
 *   sigmar^2*amp) [differentiate dA/dx's own product-rule form again].
 *
 *   Phase/frequency: u=cb3*exp(-cb2*x); with psi[1] = cb1*log((1+u)/
 *   (1+cb3)) + sigmai*x (the log(1+cb3) normalization is a CONSTANT,
 *   drops out of the derivative), d(psi[1])/dx =
 *   sigmai - cb1*cb2*u/(1+u); d2(psi[1])/dx2 = cb1*cb2^2*u/(1+u)^2.
 *
 *   Mbh (final BH mass) unit conversion: x is Mbh-scaled
 *   (x = t_raw*ooMbh - t0), so d(psi[1])/dx above is a Mbh-scaled
 *   frequency (matching sigmai's own Mbh-scaled convention), NOT the
 *   RAW d(phase)/dt_raw that omg0/domg0 (QNMHybridFitCab_rngv0_lm's own
 *   "plain t-derivative" outputs) and the NQC solve's own
 *   omg[jmax]/domg[jmax] use. Converting: phase(t) = psi[1](x(t)),
 *   x(t)=t*ooMbh-t0, so omega_raw(t) = d(psi[1])/dx * dx/dt =
 *   [d(psi[1])/dx]/Mbh -- ONE factor of Mbh, TWO for domega_raw/dt (a
 *   second x-derivative). At x=0, cb1's own construction
 *   (rngv0_build_template_coeffs: cb1=delta_omg0*(1+d2f)/(d1f*d2f),
 *   delta_omg0=omega1-Mbh*omg0, sigmai=omega1) makes [d(psi[1])/dx](x=0)
 *   collapse exactly to Mbh*omg0, so omg's Mbh-corrected value matches
 *   QNMHybridFitCab_rngv0_lm's own omg0_out exactly at x=0. domg does NOT:
 *   a genuine ~5-10% residual (for (2,2); larger for some higher modes)
 *   from how d1f/d2f were themselves fit on the Python side, not a
 *   units bug -- see rngv0_HM_domg_use_fit. dA/d2A get the same chain
 *   rule (1/Mbh, 1/Mbh^2), since the NQC solve compares them with the
 *   raw d/dt of the EOB amplitude. Together with
 *   rngv0_build_template_coeffs (which builds ca1/ca4/ca5 from
 *   Mbh*dA0, Mbh^2*d2A0), dA/d2A at x=0 return exactly dA0/d2A0.
 */
void eob_wav_ringdown_ADeriv_rngv0(double x, double Mbh,
                                 double ca1, double ca2, double ca3, double ca4, double ca5,
                                 double cb1, double cb2, double cb3,
                                 double sigmar, double sigmai,
                                 double *A, double *dA, double *d2A, double *omg, double *domg)
{
  const double z   = ca2*x + ca3;
  const double thz = tanh(z);
  const double chz = cosh(z);
  const double shz = sinh(z);
  const double amp     = ca1*thz + ca4 + ca5/chz;
  const double damp_dz = (ca1 - ca5*shz)/(chz*chz);
  const double damp_dx = ca2*damp_dz;
  const double d2amp_dz2 = -2.*ca1*shz/(chz*chz*chz) - 2.*ca5/(chz*chz*chz) + ca5/chz;
  const double d2amp_dx2 = ca2*ca2*d2amp_dz2;
  const double e = exp(-sigmar*x);
  *A   = amp * e;
  /* d/dx -> d/dt (t in units of M): one factor 1/Mbh per derivative,
     same as omg/domg below. */
  *dA  = e * (damp_dx - sigmar*amp) / Mbh;
  *d2A = e * (d2amp_dx2 - 2.*sigmar*damp_dx + sigmar*sigmar*amp) / (Mbh*Mbh);

  const double u = cb3*exp(-cb2*x);
  *omg  = (sigmai - cb1*cb2*u/(1.+u)) / Mbh;
  *domg = (cb1*cb2*cb2*u/((1.+u)*(1.+u))) / (Mbh*Mbh);
}

/**
 * Function: eob_rngv0_find_t0_raw
 * ------------------------------
 *   t0 (RAW, M=1 units) for the new ringdown-NQC model: the EXACT SAME
 *   procedure eob_wav_ringdown_v1 itself uses for tmrg[k22] (refined peak
 *   of the orbital frequency Omega_orb via 7-point local polynomial fit,
 *   including its edge extrapolation for when the peak sits too close to
 *   the end of the dynamics array), minus the same NR-calibrated
 *   eob_nqc_timeshift(nu,chi1) shift AND the same extra "-2M" term
 *   eob_wav_ringdown_v1 itself applies (tmrg_rngv0 = tOmg_pk-(DeltaT_nqc+2)/Mbh)
 *   -- that "-2M" is NOT an attachment-convention artifact, it is part of
 *   the NR-calibrated proxy itself: it's what makes the Omega_orb-peak
 *   proxy line up with the TRUE (2,2) amplitude peak (eob_wav_ringdown_v1
 *   then attaches its own template 2M further on, at tmatch=tmrg+2M, i.e.
 *   at template-argument x=+2M, not x=0). The (nu,spin) global-fit
 *   surfaces above are calibrated at the TRUE |h22| peak directly
 *   (waveform_fit.py's kind_pk='A22': argmax(abs(h22)), see
 *   PrimaryFit/get_peak) -- the same point tmrg proxies for -- so t0 here
 *   must match tmrg, not tmatch. The new model then attaches directly AT
 *   this t0 (template-argument x=0 there), unlike the old model's extra
 *   +2M attachment delay past its own tmrg.
 *
 *   Always called with the FULL dynamics `dyn` (both from
 *   eob_wav_ringdown_rngv0 and eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0, which
 *   also receives the merger-segment-only dyn_mrg but deliberately does
 *   NOT use it here) so both consumers agree on IDENTICALLY the same t0.
 */
double eob_rngv0_find_t0_raw(Dynamics *dyn, double nu, double chi1)
{
  double *Omega = dyn->data[EOB_OMGORB];
  const int dynsize = dyn->size;

  int index_pk = dynsize-1;
  double Omega_pk = Omega[index_pk];
  for (int j = dynsize-2; j--; ) {
    if (Omega[j] < Omega_pk) break;
    index_pk = j;
    Omega_pk = Omega[j];
  }

  /* LOCAL sample spacing around index_pk, NOT dyn->dt: this function is
     called TWICE per EOBRunPy run (once pre-merger-join, once after
     TEOBResumS.c's Dynamics_join() has spliced in the uniformly-
     interpolated merger-segment dynamics). Dynamics_join() updates the
     time/data arrays but not the scalar dyn->dt field, which stays
     stuck at the original (pre-join, coarser) value -- using it in the
     find_max() 7-point local-polynomial fit below (which assumes
     uniform spacing) would give the two calls different t0 values and
     a visible discontinuity at attachment. */
  const double dt = dyn->time[index_pk] - dyn->time[index_pk-1];

  const int n = 7;
  double tmax = dyn->time[index_pk];
  double *Omega_ptr = &Omega[index_pk-3];
  double tOmg_pk;

  if ( (index_pk + (n-1)/2) > (dynsize-1) ) {
    double Omega_pk_grid[7];
    const int ni = (index_pk + (n-1)/2) - (dynsize-1);
    for (int j = 0; j < (7-ni); j++)
      Omega_pk_grid[j] = Omega_ptr[j];
    if (ni==1) {
      Omega_pk_grid[6] = 2.*Omega_pk_grid[5]-Omega_pk_grid[4];
    } else if (ni==2) {
      Omega_pk_grid[5] = 2.*Omega_pk_grid[4]-Omega_pk_grid[3];
      Omega_pk_grid[6] = 2.*Omega_pk_grid[5]-Omega_pk_grid[4];
    } else if (ni==3) {
      Omega_pk_grid[4] = 2.*Omega_pk_grid[3]-Omega_pk_grid[2];
      Omega_pk_grid[5] = 2.*Omega_pk_grid[4]-Omega_pk_grid[3];
      Omega_pk_grid[6] = 2.*Omega_pk_grid[5]-Omega_pk_grid[4];
    } else {
      errorexit("eob_rngv0_find_t0_raw: wrong counting (ni)\n");
    }
    tOmg_pk = find_max(n, dt, tmax, Omega_pk_grid, NULL);
  } else {
    tOmg_pk = find_max(n, dt, tmax, Omega_ptr, NULL);
  }

  const double DeltaT_nqc = eob_nqc_timeshift(nu, chi1);
  return tOmg_pk - DeltaT_nqc - 2.0;
}

/* KMAX indices of the modes this file supports (l(l-1)/2+m-2 convention,
   same as everywhere else in TEOBResumS -- see LINDEX/MINDEX). */
#define RNGV0_K21 0
#define RNGV0_K22 1
#define RNGV0_K32 3
#define RNGV0_K33 4
#define RNGV0_K43 7
#define RNGV0_K44 8
#define RNGV0_K55 13

/* Internal (NOT exposed via EOBPars/CLI) toggle for
   eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0's own NQC-matching target: whether
   higher modes' (every mode except (2,2), which always uses the
   analytical domg -- see that function's own docstring) domg target
   comes from the (nu,spin) fit's own domg0 output (1, DEFAULT) or this
   mode's own calibrated template, evaluated analytically via
   eob_wav_ringdown_ADeriv_rngv0 at x=0 (0).
   HMs' matching point never moves (only (2,2)'s can, via
   EOBPars->A22_t0_shift), so domg0_out (calibrated exactly there) is
   the trustworthy target, DESPITE disagreeing substantially from the
   analytical value for some modes: HMs' cb1/cb2/cb3 are built from a
   FIXED, not independently fit, shape parameter (e.g. d1f=alpha21_k,
   the QNM's own overtone-amplitude ratio -- see QNMHybridFitCab_rngv0_lm's
   own d1f/d2f assignment per mode), unlike (2,2)'s own non-heuristic
   cb-fit. Using the analytical value for HMs anyway (0) corrupts d2A_S
   in (3,2)/(4,3)'s own mixing template-shape inversion
   (rngv0_build_template_coeffs), visibly inflating (3,2)'s amplitude for
   some configurations -- set to 0 only for comparison, not a safe
   default. */
static const int rngv0_HM_domg_use_fit = 1;

/**
 * Function: rngv0_attach_mixed_mode
 * ---------------------------------
 *   Attach mode (l,m) in [idx,size) when it needs spheroidal-spherical
 *   MIXING with the already-attached Y(l-1,m) (currently only (3,2)
 *   mixing with (2,2), and (4,3) mixing with (3,3)):
 *
 *     Y(l,m) = [mu(m,l,l-1,0)/mu(m,l-1,l-1,0)] * Y(l-1,m) + mu(m,l,l,0) * S(l,m)
 *
 *   (eob_ringdown/py/spheroidal.py's own spherical_from_spheroidal,
 *   l'<=l truncation, and kerrorbits/ringdown.py's own
 *   get_mixed_ringdown_waveform -- same formula). Array-based, NOT
 *   closed-form: S(l,m) and Y(l-1,m) decay/oscillate at DIFFERENT QNM
 *   rates, so their weighted sum has no simple constant-phase-shift
 *   representation the way a single scaled mode does (see the base-mode
 *   loop in eob_wav_ringdown_rngv0) -- amp/phase are extracted via atan2
 *   and numerically unwrap()ped, same as spheroidal.py's own
 *   create_wdict.
 *
 *   S(l,m)'s own template (ca1..sigmai) is built by the CALLER
 *   (rngv0_attach_mixed_mode_with_target) from a target point that already
 *   properly mixes (l-1,m)'s own SPHERICAL (nu,spin)-fit target with
 *   (l,m)'s own SPHERICAL (nu,spin)-fit target (rngv0_mix_target_at_point),
 *   so ca1..sigmai already match VALUE *and* DERIVATIVE of the true
 *   target at x=0, not just the value -- required for a continuous
 *   frequency at attachment. What THIS function still must do is apply
 *   phi_own_rot: the template itself is built in
 *   eob_wav_ringdown_template_rngv0's own "phase(0)=0" gauge (matching only
 *   the target's magnitude/frequency, via ca1..cb3), so its own ABSOLUTE
 *   phase at x=0 still needs a separate rotation to match the target's own
 *   phase there -- exactly kerrorbits' own phases_S[lm]
 *   (rm2pi_from_phase(outSlm['p'])), applied the same way in
 *   get_mixed_ringdown_waveform's own hSlm = ...*exp(-1j*phases_Slm[lm]).
 *
 *   @param[in]  k                 : KMAX index of mode (l,m) being attached
 *   @param[in]  l,m               : this mode's own (l,m)
 *   @param[in]  af                : remnant spin (rngv0_mu's own argument)
 *   @param[in]  Yprev_re,Yprev_im : already-attached Y(l-1,m) real/imag,
 *                                   arrays of length nring over [idx,size),
 *                                   in Y(l-1,m)'s own REAL (Deltaphi-
 *                                   corrected, physically continuous with
 *                                   the inspiral) phase gauge -- matching
 *                                   kerrorbits' own phases_Ylm[(l-1,m)]
 *   @param[in]  nring             : size-idx
 *   @param[in]  t,ooMbh,t0,idx,size : as in eob_wav_ringdown_rngv0
 *   @param[in]  ca1..sigmai       : S(l,m)'s own template coefficients,
 *                                   built by the caller from the properly
 *                                   mixed target (see above), NOT
 *                                   QNMHybridFitCab_rngv0_lm(k,...)'s raw
 *                                   (unmixed) output
 *   @param[in]  phi_own_rot       : S(l,m)'s own target ABSOLUTE phase at
 *                                   x=0 (rngv0_mix_target_at_point's own
 *                                   phi_out) -- the extra rotation
 *                                   ca1..cb3's "phase(0)=0" gauge needs,
 *                                   see above
 *   @param[in]  mu_diag_lp_re/im  : mu(m,l-1,l-1,0), already computed for
 *                                   Y(l-1,m) by the caller (base-mode loop)
 *   @param[out] hlm               : phase[k]/ampli[k] filled for j in [idx,size)
 */
static void rngv0_attach_mixed_mode(int k, int l, int m, double af,
                                  const double *Yprev_re, const double *Yprev_im, int nring,
                                  double *t, double ooMbh, double t0, int idx, int size,
                                  double ca1, double ca2, double ca3, double ca4, double ca5,
                                  double cb1, double cb2, double cb3, double sigmar, double sigmai,
                                  double phi_own_rot,
                                  double mu_diag_lp_re, double mu_diag_lp_im,
                                  Waveform_lm *hlm)
{
  double mu_cross_re, mu_cross_im;  /* mu(m,l,l-1,0) */
  double mu_own_re,   mu_own_im;    /* mu(m,l,l,0)   */
  rngv0_mu(m, l, l-1, af, &mu_cross_re, &mu_cross_im);
  rngv0_mu(m, l,  l , af, &mu_own_re,   &mu_own_im);

  /* cPrev = mu_cross / mu_diag_lp  (complex division) */
  const double denom_abs2 = mu_diag_lp_re*mu_diag_lp_re + mu_diag_lp_im*mu_diag_lp_im;
  const double cPrev_re = (mu_cross_re*mu_diag_lp_re + mu_cross_im*mu_diag_lp_im)/denom_abs2;
  const double cPrev_im = (mu_cross_im*mu_diag_lp_re - mu_cross_re*mu_diag_lp_im)/denom_abs2;

  const double cos_rot = cos(phi_own_rot), sin_rot = sin(phi_own_rot);

  double *Yre = (double*) malloc(nring*sizeof(double));
  double *Yim = (double*) malloc(nring*sizeof(double));
  double *Yph = (double*) malloc(nring*sizeof(double));

  for (int j = idx; j < size; j++) {
    const int jj = j - idx;
    double psi[2];
    eob_wav_ringdown_template_rngv0(t[j]*ooMbh - t0, ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai, psi);
    /* S_raw = amp*exp(-i*phase), same h=A*exp(-i*phi) convention as
       everywhere else in TEOBResumS (and spheroidal.py's own
       create_wdict) -- in the template's OWN "phase(0)=0" gauge. */
    const double Sraw_re =  psi[0]*cos(psi[1]);
    const double Sraw_im = -psi[0]*sin(psi[1]);
    /* rotate by exp(-i*phi_own_rot) to the target's own absolute phase */
    const double S_re = Sraw_re*cos_rot + Sraw_im*sin_rot;
    const double S_im = -Sraw_re*sin_rot + Sraw_im*cos_rot;
    const double z2_re = mu_own_re*S_re - mu_own_im*S_im;
    const double z2_im = mu_own_re*S_im + mu_own_im*S_re;
    const double zz1_re = cPrev_re*Yprev_re[jj] - cPrev_im*Yprev_im[jj];
    const double zz1_im = cPrev_re*Yprev_im[jj] + cPrev_im*Yprev_re[jj];
    Yre[jj] = zz1_re + z2_re;
    Yim[jj] = zz1_im + z2_im;
    Yph[jj] = -atan2(Yim[jj], Yre[jj]);
  }
  unwrap(Yph, nring);

  /* TEOBResumS's own hlm->ampli[k] is a SIGNED quantity for some (l,m)
     (e.g. (3,2)): the mode's own "canonical" sign, carried unchanged
     throughout inspiral, can be negative -- but Yre/Yim above always
     yields amp=sqrt(Yre^2+Yim^2)>=0 (a POSITIVE-modulus gauge). Writing
     that positive modulus directly into hlm->ampli[k] would silently
     flip the array's own sign convention at attachment: z=A*exp(-i*phi)
     itself stays continuous (positive amp with phase+pi == negative amp
     with phase), but a downstream consumer treating "ampli" as its own
     continuous real time series (e.g. EOBRunPy's interp_uniform_grid, or
     a plot of A(t)) sees a spurious dip/spike at the join. Fix: pick
     whichever of the two equivalent (ampli,phase) representations
     continues the sign hlm->ampli[k][idx] already had (read here before
     being overwritten below), applying the compensating +pi phase shift
     BEFORE the Dphi continuity correction. */
  const int neg_amp = (hlm->ampli[k][idx] < 0.0);
  if (neg_amp) {
    for (int jj = 0; jj < nring; jj++) Yph[jj] += M_PI;
  }
  const double Dphi = Yph[0] - hlm->phase[k][idx];
  const double amp_sign = neg_amp ? -1.0 : 1.0;
  for (int j = idx; j < size; j++) {
    const int jj = j - idx;
    hlm->ampli[k][j] = amp_sign * sqrt(Yre[jj]*Yre[jj] + Yim[jj]*Yim[jj]);
    hlm->phase[k][j] = Yph[jj] - Dphi;
  }
  free(Yre); free(Yim); free(Yph);
}

/**
 * Function: eob_wav_ringdown_rngv0
 * --------------------------------
 *   Ringdown calculation and match to the dynamics for the new multi-
 *   mode model (EOBPars->ringdown_model == RINGDOWN_RNGV0). t0 is located
 *   exactly as in the old model (eob_rngv0_find_t0_raw -- Omega-orbital-
 *   peak minus eob_nqc_timeshift, no extra +2M) and is SHARED by every
 *   mode -- "usual" for this kind of peak-anchored template, no
 *   per-mode dtmrg offset like the old model's HM path.
 *
 *   (2,1),(2,2),(3,3),(4,4),(5,5) need no spheroidal-spherical mixing --
 *   their (nu,spin) global-fit surfaces (QNMHybridFitCab_rngv0_lm) are
 *   calibrated directly at the TRUE SPHERICAL |h_lm| peak (kind_pk=
 *   'A22', see that function's own docstring), so the template built
 *   from them IS already the spherical mode: attached AS-IS, with NO
 *   mu(m,l,l,0) rescaling of their own amplitude/phase (mu(l,l,0) is
 *   only meaningful for the SPHEROIDAL S_lm piece that feeds INTO a
 *   mixing sum -- applying it to an already-spherical template would be
 *   a spurious double-transform: verified this actually happens once
 *   real, non-unit Berti-Klein mu(l,l,l,0) values are used, at the
 *   ~0.1-1% amplitude level, silently breaking the (2,2)-exactness this
 *   whole model's validation history depends on). mu_diag_re/im[k] is
 *   still computed here for k22/k33 -- needed downstream by (3,2)'s/
 *   (4,3)'s own mixing (both the template attachment and the NQC
 *   target, see rngv0_attach_mixed_mode / rngv0_mix_target_at_point) -- just
 *   not applied to k's OWN output. (3,2) and (4,3) themselves ARE
 *   genuinely spheroidal (no direct spherical fit) and get MIXED with
 *   the already-attached (2,2)/(3,3) via rngv0_attach_mixed_mode -- see
 *   this file's own header comment and that function's docstring.
 *
 *   errorexit()s if any active mode is outside the supported set, or if
 *   (3,2)/(4,3) is active without (2,2)/(3,3) (needed for its own
 *   mixing).
 *
 *   @param[in]  dyn : dynamics
 *   @param[out] hlm : waveform
 *   @return         : 0 if successful
 */

/**
 * Function: rngv0_mix_target_at_point
 * -----------------------------------
 *   Combine two independently-known analytic complex pieces
 *   z1 = A0_1*exp(-i*[phi0_1+phi1(x)]), z2 = A0_2*exp(-i*[phi0_2+phi2(x)])
 *   -- each given by its own (A0,dA0,d2A0,omega0,domega0) in the gauge
 *   where its OWN "shape" phase is 0 at x=0 (the natural gauge
 *   QNMHybridFitCab_rngv0_lm's own A0_out/dA0_out/d2A0_out/omg0_out/
 *   domg0_out are already in, and the SAME gauge a natural, un-fit
 *   inspiral trajectory's own finite-difference derivatives sit in too),
 *   PLUS its own separate absolute phase offset phi0_i (c1,c2 below are
 *   PRE-ROTATED by exp(-i*phi0_i) so this function itself only ever sees
 *   the phi0=0 gauge quantities -- see eob_wav_ringdown_rngv0's own
 *   callers) -- into the (A,dA,d2A,omega,phi) of Z = c1*z1 + c2*z2 at
 *   x=0, for arbitrary complex constants c1,c2.
 *
 *   Used by rngv0_attach_mixed_mode_with_target to build S(l,m)'s own
 *   PROPERLY MIXED target: inverting Y(l,m) = cPrev*Y(l-1,m) + mu_own*
 *   S(l,m) for S(l,m), i.e. z1 = Y(l-1,m)'s own SPHERICAL (nu,spin)-fit
 *   target (c1 = -cPrev/mu_own, rotated by Y(l-1,m)'s own REAL absolute
 *   phase at t0) and z2 = Y(l,m) itself, i.e. THIS mode's own SPHERICAL
 *   target too (c2 = 1/mu_own, rotated by ITS OWN real absolute phase at
 *   t0) -- exactly kerrorbits/ringdown.py's own get_ringdown_waveforms_
 *   spheroidal/store(): h1dict/h2dict there are built the identical way
 *   (add_complex_constant_contribution, phi0=phases_Y[...]) from
 *   nqcYlm[lm]/nqcYlm[(l-1,m)] (both SPHERICAL-basis NQC targets), then
 *   sum_of_three_modes combines them into outS['A'/'dA'/'d2A'/'omg'],
 *   which store() writes directly as the S(l,m) template's own A0/dA0/
 *   d2A0/delta_omg0 -- i.e. this function is that same combination, and
 *   its A_out/dA_out/d2A_out/omg_out feed rngv0_build_template_coeffs the
 *   same way. phi_out is the combination's own absolute phase (matching
 *   kerrorbits' phases_S[lm] = rm2pi_from_phase(outSlm['p'])) -- since
 *   eob_wav_ringdown_template_rngv0 always builds S(l,m) in ITS OWN
 *   "phase(0)=0" gauge (matching only A_out/dA_out/omg_out), phi_out is
 *   the SEPARATE rotation rngv0_attach_mixed_mode's own phi_own_rot
 *   parameter needs, exactly like kerrorbits' own hSlm=...*
 *   exp(-1j*phases_Slm[lm]) in get_mixed_ringdown_waveform.
 *
 *   Derivation: z(0)=A0, z'(0)=dA0-i*A0*omega0,
 *   z''(0)=(d2A0-A0*omega0^2)-i*(2*dA0*omega0+A0*domega0), from
 *   d/dx[A(x)e^{-i phi(x)}] with phi(0)=0; derivatives are linear so
 *   Z=c1 z1+c2 z2's own derivatives are the same combination of the
 *   pieces'; then A=|Z|, phi=atan2(-Im(Z),Re(Z)), w=Z'*conj(Z),
 *   dA=Re(w)/A, omega=-Im(w)/A^2, d2A=[Re(Z''*conj(Z))+|Z'|^2-dA^2]/A --
 *   this last relation (and A/dA/omega) verified numerically against
 *   finite-difference differentiation of the directly-summed signal
 *   (matched to 6-7 significant figures).
 */
static void rngv0_mix_target_at_point(double A0_1, double dA0_1, double d2A0_1, double omg0_1, double domg0_1,
                                    double c1_re, double c1_im,
                                    double A0_2, double dA0_2, double d2A0_2, double omg0_2, double domg0_2,
                                    double c2_re, double c2_im,
                                    double *A_out, double *dA_out, double *d2A_out, double *omg_out, double *phi_out)
{
  const double z1_re = A0_1,  z1_im = 0.0;
  const double z1p_re = dA0_1, z1p_im = -A0_1*omg0_1;
  const double z1pp_re = d2A0_1 - A0_1*omg0_1*omg0_1;
  const double z1pp_im = -(2.*dA0_1*omg0_1 + A0_1*domg0_1);

  const double z2_re = A0_2,  z2_im = 0.0;
  const double z2p_re = dA0_2, z2p_im = -A0_2*omg0_2;
  const double z2pp_re = d2A0_2 - A0_2*omg0_2*omg0_2;
  const double z2pp_im = -(2.*dA0_2*omg0_2 + A0_2*domg0_2);

#define RNGV0_CMUL_RE(ar,ai,br,bi) ((ar)*(br)-(ai)*(bi))
#define RNGV0_CMUL_IM(ar,ai,br,bi) ((ar)*(bi)+(ai)*(br))

  const double Z_re   = RNGV0_CMUL_RE(c1_re,c1_im,z1_re,z1_im)   + RNGV0_CMUL_RE(c2_re,c2_im,z2_re,z2_im);
  const double Z_im   = RNGV0_CMUL_IM(c1_re,c1_im,z1_re,z1_im)   + RNGV0_CMUL_IM(c2_re,c2_im,z2_re,z2_im);
  const double Zp_re  = RNGV0_CMUL_RE(c1_re,c1_im,z1p_re,z1p_im) + RNGV0_CMUL_RE(c2_re,c2_im,z2p_re,z2p_im);
  const double Zp_im  = RNGV0_CMUL_IM(c1_re,c1_im,z1p_re,z1p_im) + RNGV0_CMUL_IM(c2_re,c2_im,z2p_re,z2p_im);
  const double Zpp_re = RNGV0_CMUL_RE(c1_re,c1_im,z1pp_re,z1pp_im) + RNGV0_CMUL_RE(c2_re,c2_im,z2pp_re,z2pp_im);
  const double Zpp_im = RNGV0_CMUL_IM(c1_re,c1_im,z1pp_re,z1pp_im) + RNGV0_CMUL_IM(c2_re,c2_im,z2pp_re,z2pp_im);

#undef RNGV0_CMUL_RE
#undef RNGV0_CMUL_IM

  const double A = sqrt(Z_re*Z_re + Z_im*Z_im);
  *A_out   = A;
  *phi_out = atan2(-Z_im, Z_re);

  if (A == 0.0) {
    /* Both pieces are identically 0 (e.g. (4,3) mixing with (3,3) when
       BOTH are still placeholder fits) -- amplitude derivative/d2A/omega
       are 0/0 here. They multiply/shift a target amplitude that is
       itself exactly 0, so any finite value would do; 0 is the simplest,
       and (unlike NaN) doesn't poison rngv0_build_template_coeffs below. */
    *dA_out = 0.0; *d2A_out = 0.0; *omg_out = 0.0;
    return;
  }

  const double w_re  = Zp_re*Z_re + Zp_im*Z_im;         /* Re(Z' conj(Z)) */
  const double w_im  = Zp_im*Z_re - Zp_re*Z_im;         /* Im(Z' conj(Z)) */
  const double dA    = w_re/A;
  const double omg   = -w_im/(A*A);
  const double wp_re = (Zpp_re*Z_re + Zpp_im*Z_im) + (Zp_re*Zp_re + Zp_im*Zp_im); /* Re(Z''conj(Z)) + |Z'|^2 */
  const double d2A   = (wp_re - dA*dA)/A;

  *dA_out  = dA;
  *d2A_out = d2A;
  *omg_out = omg;
}

/**
 * Function: rngv0_attach_mixed_mode_with_target
 * -----------------------------------------------
 *   Build S(l,m)'s own properly-mixed target and template coefficients,
 *   then attach (l,m) via rngv0_attach_mixed_mode -- the C-code analogue of
 *   kerrorbits/ringdown.py's own get_imr_multipoles(): (1) EVERY mode,
 *   base or mixed, gets NQC-corrected on its own SPHERICAL basis first
 *   (kerrorbits' get_nqc_multipole, using nqc_point_vals_A22pk -- here,
 *   eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0, using QNMHybridFitCab_rngv0_lm(k,...)'s
 *   own A0/dA0/d2A0/omg0/domg0 target directly, now that the (nu,spin) fit
 *   surface itself is calibrated on the SPHERICAL decomposition -- see
 *   comparable_mass_fitter.py's run_primary_fit_multistart, dual-fit
 *   change: A0/dA0/... always spherical, cAmp/cphf always spheroidal);
 *   (2) S(l,m)'s own target is recovered by INVERTING Y(l,m)=cPrev*
 *   Y(l-1,m)+mu_own*S(l,m) at x=0 using Y(l-1,m)'s and Y(l,m)'s own
 *   (NQC-corrected, spherical) targets (kerrorbits' get_ringdown_
 *   waveforms_spheroidal/store(), combining nqcYlm[lm]/nqcYlm[(l-1,m)] via
 *   sum_of_three_modes) -- rngv0_mix_target_at_point, VALUE *and*
 *   DERIVATIVE, not just value (an intermediate version of this function
 *   used only the value, producing a visible frequency kink right at
 *   attachment: SXS:BBH:1155's (3,2) M*omega jumping ~0.31->0.38 in one
 *   sample at t0); (3) S(l,m)'s template is built from this target using
 *   its OWN shape (cAmp/cphf, genuinely spheroidal, from THIS SAME
 *   QNMHybridFitCab_rngv0_lm(k,...) call -- kerrorbits' get_pfit_spheroidal);
 *   (4) the actual attached array is the array-level SUM cPrev*Y(l-1,m)(t)
 *   + mu_own*S(l,m)(t) (rngv0_attach_mixed_mode, kerrorbits' own
 *   get_mixed_ringdown_waveform) -- unchanged by this function.
 *
 *   (4,3) has no dedicated (nu,spin) fit yet (A0_l4m3 doesn't exist --
 *   QNMHybridFitCab_rngv0_lm's k43 case is identically 0, detected here
 *   via cA2==0.0): falls back to a local finite-difference of its own
 *   untouched (NQC stays OFF for it, see eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0)
 *   natural inspiral trajectory instead.
 *
 *   @param[in] k,l,m   : mode (l,m) being attached (KMAX index k)
 *   @param[in] kprev   : KMAX index of Y(l-1,m), already attached
 *   @param[in] Yprev_re,Yprev_im,nring : Y(l-1,m)'s own buffer (real
 *     absolute phase gauge), as built by the base-mode loop
 *   @param[in] mu_diag_lp_re/im : mu(m,l-1,l-1,0), already computed by
 *     the caller
 */
static void rngv0_attach_mixed_mode_with_target(
    int k, int l, int m, int kprev,
    double nu, double X1, double X2, double chi1, double chi2, double Mbh, double abh,
    const double *Yprev_re, const double *Yprev_im, int nring,
    double *t, double ooMbh, double t0, int idx, int size,
    double mu_diag_lp_re, double mu_diag_lp_im,
    Waveform_lm *hlm)
{
  /* S(l,m)'s own SHAPE (cA2,cA3,d1f,d2f) and QNM (sigmar,sigmai), plus
     (l,m)'s own SPHERICAL point-value target (A0_nat..domg0_nat) -- ALL
     from the SAME (nu,spin) fit surface: the shape feeds S(l,m)'s
     template directly (step 3 above); the point-value target is the
     mode's own "natural" (Y(l,m)) piece in the mixing (step 2), replacing
     eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0's role of applying it AS a
     correction to the array (which rngv0_attach_mixed_mode's own summing
     loop bypasses for the mixed-mode output anyway -- see its docstring).
     Placeholder (no real fit, e.g. (4,3) currently) is detected via
     cA2==0.0 (rngv0_build_template_coeffs's own guard) and handled by
     falling back to a local finite-difference of the untouched array. */
  double ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai;
  double cA2,cA3,d1f,d2f;
  double A0_nat,dA0_nat,d2A0_nat,omg0_nat,domg0_nat;
  QNMHybridFitCab_rngv0_lm(k, nu, X1, X2, chi1, chi2, Mbh, abh,
                         &ca1,&ca2,&ca3,&ca4,&ca5,
                         &cb1,&cb2,&cb3,&sigmar,&sigmai,
                         &A0_nat,&dA0_nat,&d2A0_nat,&omg0_nat,&domg0_nat,
                         &cA2,&cA3,&d1f,&d2f);

  /* TEOBResumS's own standard (pre-existing, un-mixed) multipolar
     waveform construction puts Y(l,m)'s OWN absolute phase an extra pi
     out of phase with Y(l-1,m)'s, relative to what real NR shows --
     verified directly for (3,2)/(2,2) on SXS:BBH:1155: tracking
     phi32_EOB-phi22_EOB (TEOBResumS's own raw, pre-NQC, pre-attachment
     trajectory -- so this is NOT an NQC/mixing/attachment artifact, it is
     already present ~100M before merger) against phi32_NR-phi22_NR (real
     NR, both same "+angle" sign convention once TEOBResumS's own
     "-angle" hlm->phase is corrected for), their SUM stays close to -pi
     (const to ~0.02-0.08 rad) across the entire late inspiral -- i.e.
     Y(l,m)'s own phase needs a +pi correction (equivalently, an overall
     sign flip: h_lm -> -h_lm) for its OWN relative phase against Y(l-1,m)
     to agree with NR's -- exactly the (-1)^(l+m) parity BOTH tower
     members implicitly need relative to each other (l+m is ALWAYS odd
     for l=m+1, the only mixing this file implements, so this is
     unconditional here, but written as a parity check for correctness/
     documentation, matching the general (-1)^(l+m) rule -- NOT
     (-1)^l or (-1)^m alone, which would each get one of (2,1)/(3,2)/
     (4,3)/(5,4) wrong). Y(l-1,m) itself (phi0_prev) needs NO such
     correction (l-1+m is even for these pairs). */
  double phi0_nat = hlm->phase[k][idx];
  if ((l+m) % 2 != 0) phi0_nat += M_PI;
  if (cA2 == 0.0) {
    /* No dedicated fit yet -- fall back to the untouched (NQC-OFF) array's
       own local finite-difference derivative, in PLAIN (t, M=1) units (NOT
       Mbh-rescaled "x" units -- QNMHybridFitCab_rngv0_lm's own dA0_out/
       omg0_out are plain t-derivatives, see its own docstring), matching
       kerrorbits' own phases_Y[lm]/nqcYlm[lm] mechanism minus the
       dedicated fit this mode doesn't have. Falls back further to a
       narrower stencil (no domega/d2A) near the array edges, then to a
       flat (zero-derivative) target -- idx is always deep inside a
       physically reasonable dynamics array in practice, this is
       defensive only. */
    A0_nat = hlm->ampli[k][idx];
    dA0_nat = d2A0_nat = omg0_nat = domg0_nat = 0.0;
    if (idx >= 2 && idx + 2 < size) {
      const double dt_loc = (t[idx+1] - t[idx-1]) * 0.5;
      const double Am1 = hlm->ampli[k][idx-1], Ap1 = hlm->ampli[k][idx+1];
      const double Pm2 = hlm->phase[k][idx-2], Pm1 = hlm->phase[k][idx-1];
      const double Pp1 = hlm->phase[k][idx+1], Pp2 = hlm->phase[k][idx+2];
      dA0_nat   = (Ap1 - Am1) / (2.*dt_loc);
      d2A0_nat  = (Ap1 - 2.*A0_nat + Am1) / (dt_loc*dt_loc);
      const double omg_m1 = (hlm->phase[k][idx] - Pm2) / (2.*dt_loc);
      const double omg_p1 = (Pp2 - hlm->phase[k][idx]) / (2.*dt_loc);
      omg0_nat  = (Pp1 - Pm1) / (2.*dt_loc);
      domg0_nat = (omg_p1 - omg_m1) / (2.*dt_loc);
    } else if (idx >= 1 && idx + 1 < size) {
      const double dt_loc = (t[idx+1] - t[idx-1]) * 0.5;
      dA0_nat  = (hlm->ampli[k][idx+1] - hlm->ampli[k][idx-1]) / (2.*dt_loc);
      d2A0_nat = (hlm->ampli[k][idx+1] - 2.*A0_nat + hlm->ampli[k][idx-1]) / (dt_loc*dt_loc);
      omg0_nat = (hlm->phase[k][idx+1] - hlm->phase[k][idx-1]) / (2.*dt_loc);
    }
  }

  /* Y(l-1,m)'s own SPHERICAL target (always a real fit -- (2,2)/(3,3)) and
     its own REAL absolute phase at idx (the base-mode loop's own
     Deltaphi-corrected value -- matching kerrorbits' phases_Y[(l-1,m)]). */
  double ca1p,ca2p,ca3p,ca4p,ca5p,cb1p,cb2p,cb3p,sigmarp,sigmaip;
  double A0_prev, dA0_prev, d2A0_prev, omg0_prev, domg0_prev;
  QNMHybridFitCab_rngv0_lm(kprev, nu, X1, X2, chi1, chi2, Mbh, abh,
                         &ca1p,&ca2p,&ca3p,&ca4p,&ca5p,&cb1p,&cb2p,&cb3p,&sigmarp,&sigmaip,
                         &A0_prev,&dA0_prev,&d2A0_prev,&omg0_prev,&domg0_prev, NULL,NULL,NULL,NULL);
  /* ca1p..sigmaip: only kprev's point-value target (A0_prev..domg0_prev)
     is needed here -- its own shape/QNM coefficients aren't (kprev is
     never itself re-templated by this function, only mixed in via its
     already-attached array, Yprev_re/Yprev_im). */
  (void) ca1p; (void) ca2p; (void) ca3p; (void) ca4p; (void) ca5p;
  (void) cb1p; (void) cb2p; (void) cb3p; (void) sigmarp; (void) sigmaip;
  const double phi0_prev = hlm->phase[kprev][idx];

  /* mu coefficients */
  double mu_cross_re, mu_cross_im, mu_diag_re, mu_diag_im, mu_own_re, mu_own_im;
  rngv0_mu(m, l, l-1, abh, &mu_cross_re, &mu_cross_im);
  rngv0_mu(m, l-1, l-1, abh, &mu_diag_re, &mu_diag_im);
  rngv0_mu(m, l, l, abh, &mu_own_re, &mu_own_im);
  (void) mu_diag_lp_re; (void) mu_diag_lp_im; /* mu_diag recomputed locally, same as caller's own -- kept as a parameter for symmetry with rngv0_attach_mixed_mode's own signature */
  const double mu_diag_abs2 = mu_diag_re*mu_diag_re + mu_diag_im*mu_diag_im;
  const double cPrev_re = (mu_cross_re*mu_diag_re + mu_cross_im*mu_diag_im)/mu_diag_abs2;
  const double cPrev_im = (mu_cross_im*mu_diag_re - mu_cross_re*mu_diag_im)/mu_diag_abs2;
  const double mu_own_abs2 = mu_own_re*mu_own_re + mu_own_im*mu_own_im;

  /* Invert Y(l,m) = cPrev*Y(l-1,m) + mu_own*S(l,m) for S(l,m):
     c1 = (-cPrev/mu_own)*exp(-i*phi0_prev) [piece 1 = Y(l-1,m)'s own target]
     c2 = (1/mu_own)*exp(-i*phi0_nat)       [piece 2 = Y(l,m)'s own natural target] */
  const double negcPrev_over_muown_re = -(cPrev_re*mu_own_re + cPrev_im*mu_own_im)/mu_own_abs2;
  const double negcPrev_over_muown_im = -(cPrev_im*mu_own_re - cPrev_re*mu_own_im)/mu_own_abs2;
  const double inv_muown_re =  mu_own_re/mu_own_abs2;
  const double inv_muown_im = -mu_own_im/mu_own_abs2;

  const double cos_p = cos(phi0_prev), sin_p = sin(phi0_prev);
  const double c1_re = negcPrev_over_muown_re*cos_p + negcPrev_over_muown_im*sin_p;
  const double c1_im = -negcPrev_over_muown_re*sin_p + negcPrev_over_muown_im*cos_p;

  const double cos_n = cos(phi0_nat), sin_n = sin(phi0_nat);
  const double c2_re = inv_muown_re*cos_n + inv_muown_im*sin_n;
  const double c2_im = -inv_muown_re*sin_n + inv_muown_im*cos_n;

  double A_S, dA_S, d2A_S, omega_S, phi_S;
  rngv0_mix_target_at_point(A0_prev, dA0_prev, d2A0_prev, omg0_prev, domg0_prev, c1_re, c1_im,
                          A0_nat,  dA0_nat,  d2A0_nat,  omg0_nat,  domg0_nat,  c2_re, c2_im,
                          &A_S, &dA_S, &d2A_S, &omega_S, &phi_S);

  /* S(l,m)'s own template from this properly mixed target, using ITS OWN
     shape (cA2,cA3,d1f,d2f) and QNM (sigmar,sigmai). rngv0_build_template_
     coeffs builds a template whose own x=0 equals the given target, and
     phi0_nat/phi0_prev above are read at idx, so this template's own
     x=0 means idx, not t0. */
  double ca1_S,ca2_S,ca3_S,ca4_S,ca5_S,cb1_S,cb2_S,cb3_S;
  rngv0_build_template_coeffs(A_S, dA_S, d2A_S, sigmar, sigmai, Mbh, omega_S, cA2, cA3, d1f, d2f,
                            &ca1_S,&ca2_S,&ca3_S,&ca4_S,&ca5_S,&cb1_S,&cb2_S,&cb3_S);

  /* Evaluate relative to the SAME raw, global t0 every other template in
     this file uses: (3,2)/(4,3) attach at the shared, UNSHIFTED idx
     (EOBPars->A22_t0_shift only ever moves (2,2)'s own idx_22), so
     j=idx maps to template-argument x=0 here too. */
  rngv0_attach_mixed_mode(k, l, m, abh, Yprev_re, Yprev_im, nring,
                        t, ooMbh, t0, idx, size,
                        ca1_S,ca2_S,ca3_S,ca4_S,ca5_S,cb1_S,cb2_S,cb3_S,sigmar,sigmai,
                        phi_S,
                        mu_diag_re, mu_diag_im, hlm);
}

int eob_wav_ringdown_rngv0(Dynamics *dyn, Waveform_lm *hlm)
{
  const double Mbh   = EOBPars->Mbhf;
  const double abh   = EOBPars->abhf;
  const double nu    = EOBPars->nu;
  const double chi1  = EOBPars->chi1;
  const double chi2  = EOBPars->chi2;
  const double X1    = EOBPars->X1;
  const double X2    = EOBPars->X2;
  const double ooMbh = 1./Mbh;

  const int size = hlm->size;
  double *t = hlm->time;

  int mode_supported[KMAX];
  for (int k = 0; k < KMAX; k++) mode_supported[k] = 0;
  mode_supported[RNGV0_K21] = mode_supported[RNGV0_K22] = mode_supported[RNGV0_K32] =
    mode_supported[RNGV0_K33] = mode_supported[RNGV0_K43] = mode_supported[RNGV0_K44] =
    mode_supported[RNGV0_K55] = 1;

  for (int k = 0; k < KMAX; k++) {
    if (hlm->kmask[k] && !mode_supported[k]) {
      errorexit("eob_wav_ringdown_rngv0: mode not yet supported by "
               "ringdown_model=\"new_A22\" -- only (2,1),(2,2),(3,2),(3,3),(4,3),"
               "(4,4),(5,5) are implemented.\n");
    }
  }
  if (hlm->kmask[RNGV0_K32] && !hlm->kmask[RNGV0_K22]) {
    errorexit("eob_wav_ringdown_rngv0: (3,2) needs (2,2) also active (its "
             "spheroidal-spherical mixing uses the already-attached (2,2) "
             "spherical mode).\n");
  }
  if (hlm->kmask[RNGV0_K43] && !hlm->kmask[RNGV0_K33]) {
    errorexit("eob_wav_ringdown_rngv0: (4,3) needs (3,3) also active (its "
             "spheroidal-spherical mixing uses the already-attached (3,3) "
             "spherical mode).\n");
  }

  /* t0, in Mbh units (matching sigma/alpha/ca-cb's own natural scale) --
     SAME anchor for every mode. */
  const double t0raw = eob_rngv0_find_t0_raw(dyn, nu, chi1);
  const double t0 = t0raw * ooMbh;

  /* Attachment index: NEAREST sample to t0raw (RAW units) -- SAME for
     EVERY mode EXCEPT (2,2): (2,1)/(3,3)/(4,4)/(5,5) (base) and
     (3,2)/(4,3) (mixed) all attach here, at x=0, regardless of
     EOBPars->A22_t0_shift. (2,2) attaches SEPARATELY, at its own idx_22
     below. (3,2)'s mixing target still reads (2,2)'s array (Y22_re/
     Y22_im, built below) starting at THIS idx: for A22_t0_shift != 0,
     hlm->ampli/phase[RNGV0_K22] over [idx,idx_22) is (2,2)'s own raw,
     shifted-target NQC-corrected trajectory (from
     eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0, already run before this
     function), not yet overwritten by any ringdown template -- exactly
     (2,2)'s own natural value there. */
  const double A22_t0_shift = EOBPars->A22_t0_shift;
  int idx = 0;
  {
    double best = fabs(t[0] - t0raw);
    for (int j = 1; j < size; j++) {
      const double d = fabs(t[j] - t0raw);
      if (d < best) { best = d; idx = j; }
    }
  }
  const int nring = size - idx;

  /* Base ("diagonal", no-mixing) modes: (2,1),(3,3),(4,4),(5,5) -- (2,2)
     is attached separately below, NOT here (see idx_22's own
     docstring). Closed-form scale+constant-phase-shift attach -- also
     builds the Y(3,3) buffer (4,3) needs for its own mixing below
     (Y(2,2) is built separately below too, after (2,2)'s own block). */
  const int base_modes[4] = {RNGV0_K21, RNGV0_K33, RNGV0_K44, RNGV0_K55};
  double mu_diag_re[KMAX], mu_diag_im[KMAX];
  double *Y22_re = NULL, *Y22_im = NULL, *Y33_re = NULL, *Y33_im = NULL;
  if (hlm->kmask[RNGV0_K32]) {
    Y22_re = (double*) malloc(nring*sizeof(double));
    Y22_im = (double*) malloc(nring*sizeof(double));
  }
  if (hlm->kmask[RNGV0_K43]) {
    Y33_re = (double*) malloc(nring*sizeof(double));
    Y33_im = (double*) malloc(nring*sizeof(double));
  }

  for (int i = 0; i < 4; i++) {
    const int k = base_modes[i];
    if (!hlm->kmask[k]) continue;

    double ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai;
    QNMHybridFitCab_rngv0_lm(k, nu, X1, X2, chi1, chi2, Mbh, abh,
                           &ca1,&ca2,&ca3,&ca4,&ca5,&cb1,&cb2,&cb3,&sigmar,&sigmai,
                           NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);

    const int l = LINDEX[k], m = MINDEX[k];
    double mu_re, mu_im;
    rngv0_mu(m, l, l, abh, &mu_re, &mu_im);
    mu_diag_re[k] = mu_re; mu_diag_im[k] = mu_im; /* NOT applied below -- see docstring */

    double psi[2];
    eob_wav_ringdown_template_rngv0(t[idx]*ooMbh - t0, ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,
                                  sigmar,sigmai, psi);
    /* hlm->ampli[k] can be a SIGNED quantity pre-attachment for a
       subdominant mode -- (A,phi) and (-A,phi+pi) represent the
       IDENTICAL complex z=A*exp(-i*phi), but the template's own
       (always positive-leaning) sign written straight into
       hlm->ampli[k] would silently flip the array's own running sign
       convention at the join: invisible in z itself, but a downstream
       consumer treating "ampli" as its own continuous real time series
       (e.g. interp_uniform_grid, or a plot of A(t)) sees a spurious
       dip/spike right at attachment. Same fix as rngv0_attach_mixed_
       mode's own identical case above: pick whichever of the two
       equivalent (amp,phase) representations continues the sign
       hlm->ampli[k][idx] already had (read here, before being
       overwritten below). */
    const int flip = (psi[0] < 0.0) != (hlm->ampli[k][idx] < 0.0);
    const double amp_sign  = flip ? -1.0 : 1.0;
    const double phase_add = flip ? M_PI : 0.0;
    const double Deltaphi = (psi[1] + phase_add) - hlm->phase[k][idx];

    for (int j = idx; j < size; j++) {
      eob_wav_ringdown_template_rngv0(t[j]*ooMbh - t0, ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,
                                    sigmar,sigmai, psi);
      const double amp_Y   = amp_sign * psi[0];
      const double phase_Y = psi[1] + phase_add - Deltaphi;
      hlm->ampli[k][j] = amp_Y;
      hlm->phase[k][j] = phase_Y;
      /* Y33 buffer feeding (4,3)'s MIXING below uses amp_Y/phase_Y --
         the REAL, Deltaphi-corrected phase, physically continuous with
         the inspiral (matching kerrorbits/ringdown.py's own
         get_mixed_ringdown_waveform, whose hYlm1m is likewise rotated
         by phases_Ylm[(l-1,m)], the (l-1,m) mode's own already-tracked
         inspiral phase, not an arbitrary "phase=0 at t0" gauge) -- NOT
         the raw psi[1]. rngv0_attach_mixed_mode's own mu_eff inversion is
         solved AT idx using whatever gauge Y(l-1,m) is in here, so it
         reproduces the correct target regardless -- but the SHAPE of
         the combination away from idx does depend on this choice, and
         the correct one (matching the reference architecture) is
         Y(l-1,m)'s own real absolute phase. */
      if (k == RNGV0_K33 && Y33_re) {
        const int jj = j - idx;
        Y33_re[jj] =  amp_Y*cos(phase_Y);
        Y33_im[jj] = -amp_Y*sin(phase_Y);
      }
    }
  }

  /* (2,2): attached SEPARATELY from the base_modes loop above, starting
     only at idx_22 (nearest sample to t0raw+A22_t0_shift*Mbh, clamped
     against dyn's own extent -- dyn always covers at least as far as
     any hlm sample, unlike hlm itself after Waveform_lm_push). For j in
     [idx,idx_22), hlm->ampli/phase[RNGV0_K22] is left exactly as
     eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0's own (2,2)-specific NQC
     correction produced it, untouched by any ringdown template -- which
     is what (3,2)'s mixing needs: Y22_re/Y22_im (built right after this
     block from hlm->ampli/phase[RNGV0_K22] over [idx,size)) sees (2,2)'s
     own natural NQC-corrected trajectory up to idx_22 and its attached
     template from idx_22 on. */
  if (hlm->kmask[RNGV0_K22]) {
    double t_attach_22_raw = t0raw;
    if (A22_t0_shift != 0.0) {
      t_attach_22_raw = t0raw + A22_t0_shift*Mbh;
      const double t_attach_max = dyn->time[dyn->size-1];
      if (t_attach_22_raw > t_attach_max) t_attach_22_raw = t_attach_max;
    }
    int idx_22 = 0;
    {
      double best = fabs(t[0] - t_attach_22_raw);
      for (int j = 1; j < size; j++) {
        const double d = fabs(t[j] - t_attach_22_raw);
        if (d < best) { best = d; idx_22 = j; }
      }
    }

    const int k = RNGV0_K22;
    double ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai;
    QNMHybridFitCab_rngv0_lm(k, nu, X1, X2, chi1, chi2, Mbh, abh,
                           &ca1,&ca2,&ca3,&ca4,&ca5,&cb1,&cb2,&cb3,&sigmar,&sigmai,
                           NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL, NULL);

    const int l = LINDEX[k], m = MINDEX[k];
    double mu_re, mu_im;
    rngv0_mu(m, l, l, abh, &mu_re, &mu_im);
    mu_diag_re[k] = mu_re; mu_diag_im[k] = mu_im;

    double psi[2];
    eob_wav_ringdown_template_rngv0(t[idx_22]*ooMbh - t0, ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,
                                  sigmar,sigmai, psi);
    const int flip = (psi[0] < 0.0) != (hlm->ampli[k][idx_22] < 0.0);
    const double amp_sign  = flip ? -1.0 : 1.0;
    const double phase_add = flip ? M_PI : 0.0;
    const double Deltaphi = (psi[1] + phase_add) - hlm->phase[k][idx_22];

    for (int j = idx_22; j < size; j++) {
      eob_wav_ringdown_template_rngv0(t[j]*ooMbh - t0, ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,
                                    sigmar,sigmai, psi);
      hlm->ampli[k][j] = amp_sign * psi[0];
      hlm->phase[k][j] = psi[1] + phase_add - Deltaphi;
    }
  }
  /* Y22_re/Y22_im: read directly from hlm->ampli/phase[RNGV0_K22] over
     [idx,size) -- see idx's own docstring above. */
  if (Y22_re) {
    for (int j = idx; j < size; j++) {
      const int jj = j - idx;
      const double amp_Y   = hlm->ampli[RNGV0_K22][j];
      const double phase_Y = hlm->phase[RNGV0_K22][j];
      Y22_re[jj] =  amp_Y*cos(phase_Y);
      Y22_im[jj] = -amp_Y*sin(phase_Y);
    }
  }

  /* Mixed modes: (3,2) [needs Y22], (4,3) [needs Y33]. */
  if (hlm->kmask[RNGV0_K32]) {
    rngv0_attach_mixed_mode_with_target(RNGV0_K32, 3, 2, RNGV0_K22, nu, X1, X2, chi1, chi2, Mbh, abh,
                                      Y22_re, Y22_im, nring, t, ooMbh, t0, idx, size,
                                      mu_diag_re[RNGV0_K22], mu_diag_im[RNGV0_K22], hlm);
  }
  if (hlm->kmask[RNGV0_K43]) {
    rngv0_attach_mixed_mode_with_target(RNGV0_K43, 4, 3, RNGV0_K33, nu, X1, X2, chi1, chi2, Mbh, abh,
                                      Y33_re, Y33_im, nring, t, ooMbh, t0, idx, size,
                                      mu_diag_re[RNGV0_K33], mu_diag_im[RNGV0_K33], hlm);
  }

  if (Y22_re) { free(Y22_re); free(Y22_im); }
  if (Y33_re) { free(Y33_re); free(Y33_im); }

  return 0;
}

/**
 * Function: eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0
 * -----------------------------------------------
 *   NQC coefficients for the new multi-mode model -- SAME basis-function
 *   / 2x2-linear-solve machinery as eob_wav_hlmNQC_find_a1a2a3_mrg_22,
 *   independently for EVERY active mode EXCEPT (4,3) (see below) (basis
 *   functions n1,n2,n4,n5 and their derivatives depend only on the
 *   dynamics, so are computed ONCE and shared; the target point and the
 *   resulting (ai,bi) are per-mode), but:
 *     - the target point (A0, dA0, omega0, domega0) comes from the SAME
 *       (nu,spin) global-fit surface the ringdown template for that mode
 *       uses (QNMHybridFitCab_rngv0_lm -- real fit for (2,1)/(2,2)/(3,2)/
 *       (3,3)/(4,4), placeholder 0 for everything else, see this file's own
 *       header comment), NOT eob_nqc_point's separately-calibrated NR fit -- and,
 *       since comparable_mass_fitter.py's run_primary_fit_multistart dual-
 *       fit change, is the SPHERICAL basis for EVERY mode (l==m already
 *       was; (3,2)/(4,3) now are too, unlike cAmp/cphf, which stay
 *       spheroidal-basis -- see rngv0_attach_mixed_mode_with_target's own
 *       docstring), exactly matching what THIS correction needs (it acts
 *       on hlm->ampli/phase[k], the SPHERICAL multipole);
 *     - the matching time is the SAME t0 every mode's ringdown attaches
 *       at (eob_rngv0_find_t0_raw, called with the FULL dynamics `dyn` here
 *       too, then located within the merger-segment's own, shorter time
 *       array), NOT the old model's own tOmgOrb_pk-DeltaT_nqc point on
 *       dyn_mrg alone;
 *     - plain-strain (h/nu) units throughout, matching this pipeline's
 *       own A0/dA0/domega0 convention exactly -- NOT eob_nqc_point's RWZ-
 *       normalized convention (nlm factor), which is specific to that
 *       older, separately-calibrated fit.
 *   For the placeholder ((4,3), currently the only one) mode, a zero
 *   target smoothly fades that mode's own (otherwise perfectly normal
 *   PN/factorized-resummed) inspiral-plunge amplitude down as t0 is
 *   approached (the NQC correction is a bounded function of the dynamics,
 *   applied multiplicatively over the WHOLE trajectory, small away from
 *   merger -- same reasoning as the (2,2)-only model's own inspiral-
 *   negligibility argument), rather than leaving an abrupt jump at t0
 *   where the (currently zero) ringdown template takes over.
 *
 *   (3,2) DOES get a genuine NQC correction here, on hlm->ampli/phase[k32]
 *   itself, matching kerrorbits/ringdown.py's own get_nqc_multipole
 *   (nqc_point_vals_A22pk, also spherical-basis) -- this is READ AGAIN by
 *   rngv0_attach_mixed_mode_with_target, but only its resulting PHASE
 *   (hlm->phase[RNGV0_K32][idx], the physically-meaningful absolute phase
 *   of the NQC-corrected signal -- matching kerrorbits' own phases_Y[lm])
 *   -- the VALUE+DERIVATIVE target that function needs is read DIRECTLY
 *   from QNMHybridFitCab_rngv0_lm(k32,...)'s own output, not by re-reading
 *   hlm->ampli[RNGV0_K32][idx] (see that function's own docstring).
 *
 *   (4,3) still gets NO NQC correction (ai0=ai1=bi0=bi1=0 identically,
 *   skipped in the loop below): no dedicated fit exists for it yet
 *   (QNMHybridFitCab_rngv0_lm's k43 case is identically 0) -- its
 *   spherical trajectory is simply left as whatever the standard, mode-
 *   independent factorized-resummed PN inspiral-plunge machinery already
 *   gives it, and rngv0_attach_mixed_mode_with_target's own cA2==0.0
 *   fallback reads THIS untouched value/phase as Y(4,3)'s own "natural"
 *   target.
 */
void eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
                                        Dynamics *dyn, Waveform_lm *hlm)
{
  int mode_supported[KMAX];
  for (int k = 0; k < KMAX; k++) mode_supported[k] = 0;
  mode_supported[RNGV0_K21] = mode_supported[RNGV0_K22] = mode_supported[RNGV0_K32] =
    mode_supported[RNGV0_K33] = mode_supported[RNGV0_K43] = mode_supported[RNGV0_K44] =
    mode_supported[RNGV0_K55] = 1;
  for (int k = 0; k < KMAX; k++) {
    if (hlm->kmask[k] && !mode_supported[k]) {
      errorexit("eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0: mode not yet supported by "
               "ringdown_model=\"new_A22\".\n");
    }
  }
  if (hlm->kmask[RNGV0_K32] && !hlm->kmask[RNGV0_K22]) {
    errorexit("eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0: (3,2) needs (2,2) also active.\n");
  }
  if (hlm->kmask[RNGV0_K43] && !hlm->kmask[RNGV0_K33]) {
    errorexit("eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0: (4,3) needs (3,3) also active.\n");
  }

  const double nu    = EOBPars->nu;
  const double chi1  = EOBPars->chi1;
  const double chi2  = EOBPars->chi2;
  const double X1    = EOBPars->X1;
  const double X2    = EOBPars->X2;
  const double Mbh   = EOBPars->Mbhf;
  const double abh   = EOBPars->abhf;

  double *t       = hlm_mrg->time;
  double *r       = dyn_mrg->data[EOB_RAD];
  double *w       = dyn_mrg->data[EOB_MOMG];
  double *pr_star = dyn_mrg->data[EOB_PRSTAR];
  double *ddotr   = dyn_mrg->data[EOB_DDOTR];

  const int size = hlm_mrg->size;
  const double dt = t[1]-t[0];

  for (int i = 0; i < size; i++) hnqc->time[i] = t[i];

  /* Basis functions and their derivatives -- MODE-INDEPENDENT (functions
     of the dynamics only), computed ONCE and shared by every mode. */
  double *n1    = (double*) calloc(size, sizeof(double));
  double *n2    = (double*) calloc(size, sizeof(double));
  double *n4    = (double*) calloc(size, sizeof(double));
  double *n5    = (double*) calloc(size, sizeof(double));
  double *d_n4  = (double*) calloc(size, sizeof(double));
  double *d_n5  = (double*) calloc(size, sizeof(double));
  double *d2_n4 = (double*) calloc(size, sizeof(double));
  double *d2_n5 = (double*) calloc(size, sizeof(double));

  double pr_star2, r2, w2;
  for (int j=0; j<size; j++) {
    pr_star2 = SQ(pr_star[j]);
    r2       = SQ(r[j]);
    w2       = SQ(w[j]);
    n1[j] = pr_star2/(r2*w2);
    n2[j] = ddotr[j]/(r[j]*w2);
    n4[j] = pr_star[j]/(r[j]*w[j]);
    n5[j] = n4[j]*r2*w2;
  }
  D0(n4, dt, size, d_n4);
  D0(n5, dt, size, d_n5);
  D0(d_n4, dt, size, d2_n4);
  D0(d_n5, dt, size, d2_n5);

  /* t0: the template's own x=0 anchor ("A22 peak", where the (nu,spin)
     fit surfaces below are actually calibrated) -- UNCHANGED by
     EOBPars->A22_t0_shift, matching eob_wav_ringdown_rngv0's own t0.
     jmax: the ACTUAL matching time (full dynamics, RAW units) for every
     mode EXCEPT (2,2), located at t0 itself (x=0) REGARDLESS of
     A22_t0_shift -- these modes attach at the shared, unshifted idx in
     eob_wav_ringdown_rngv0 (see that function), so their own NQC target
     must stay at that same instant.
     jmax_22: (2,2)'s OWN matching time, shifted from t0 by
     A22_t0_shift*Mbh (default 0 -> jmax_22 == jmax) -- (2,2) attaches
     SEPARATELY, at its own idx_22 in eob_wav_ringdown_rngv0, so only ITS
     OWN target (via
     eob_wav_ringdown_ADeriv_rngv0 in the per-mode loop below, evaluated
     at x=A22_t0_shift on (2,2)'s own calibrated template) and gate
     normalization (see fact_sigmoid_22 below) need to move; every
     other mode (base or mixed) is entirely unaffected by
     A22_t0_shift. */
  const double t0 = eob_rngv0_find_t0_raw(dyn, nu, chi1);
  const double A22_t0_shift = EOBPars->A22_t0_shift;
  if (A22_t0_shift > 3.0) {
    errorexit("eob_wav_hlmNQC_find_a1a2a3_mrg_rngv0: A22_t0_shift > 3 is not "
             "supported -- the (2,2) (nu,spin) fit surface/template is only "
             "validated up to x=3 past tmrg_rngv0 (the old model's own "
             "convention, x=2, is well within this); beyond that the "
             "shifted target can land in a regime where the analytic "
             "template extrapolates poorly (amplitude/frequency notch or "
             "instability).\n");
  }
  int jmax = 0;
  {
    double best = fabs(t[0]-t0);
    for (int j=1; j<size; j++) {
      double d = fabs(t[j]-t0);
      if (d < best) { best = d; jmax = j; }
    }
  }
  int jmax_22 = jmax;
  if (A22_t0_shift != 0.0 && hlm->kmask[RNGV0_K22]) {
    const double t_match_22 = t0 + A22_t0_shift*Mbh;
    double best = fabs(t[0]-t_match_22);
    jmax_22 = 0;
    for (int j=1; j<size; j++) {
      double d = fabs(t[j]-t_match_22);
      if (d < best) { best = d; jmax_22 = j; }
    }
  }

  /* Sigmoid gate switching the NQC correction on near merger -- same
     role/formula as eob_wav_hlmNQC_find_a1a2a3_mrg_ecc/_HM/_22's own
     sigmoid (TEOBResumSWaveform.c). ai0..bi1 above are solved from the
     RAW (ungated) n1/n2/n4/n5 at jmax; "fact" renormalizes so the gate
     is exactly 1 at jmax, matching the solve. Without this, ai0*n1+
     ai1*n2 (etc.) applies at full strength from j=0 -- for
     configurations where ai0/ai1 come out large, n1/n2's natural
     smallness deep in the inspiral isn't enough to keep the correction
     negligible there, showing up as a visible ripple in
     hlm->ampli/phase. */
  const double alpha_sigmoid = EOBPars->alpha_sigmoid_NQC;
  const double t0_sigmoid    = t0 - EOBPars->delta_t0_sigmoid_NQC;
  const double fact_sigmoid  = 1. + exp(-alpha_sigmoid*(t[jmax] - t0_sigmoid));
  double *gate = (double*) calloc(size, sizeof(double));
  for (int j=0; j<size; j++) {
    gate[j] = fact_sigmoid/(1. + exp(-alpha_sigmoid*(t[j] - t0_sigmoid)));
  }
  /* (2,2)'s own gate, renormalized to be exactly 1 at jmax_22 (instead
     of jmax) -- see jmax_22's own docstring above. Identical to `gate`
     when A22_t0_shift==0 (jmax_22==jmax). */
  const double fact_sigmoid_22 = 1. + exp(-alpha_sigmoid*(t[jmax_22] - t0_sigmoid));
  double *gate22 = (double*) calloc(size, sizeof(double));
  for (int j=0; j<size; j++) {
    gate22[j] = fact_sigmoid_22/(1. + exp(-alpha_sigmoid*(t[j] - t0_sigmoid)));
  }

  /* Per-mode buffers (mode-dependent: phase derivatives, amplitude and
     its derivative, basis-function*amplitude products). */
  double *omg   = (double*) calloc(size, sizeof(double));
  double *domg  = (double*) calloc(size, sizeof(double));
  double *m11   = (double*) calloc(size, sizeof(double));
  double *m12   = (double*) calloc(size, sizeof(double));
  double *m21   = (double*) calloc(size, sizeof(double));
  double *m22   = (double*) calloc(size, sizeof(double));
  double *p1tmp = (double*) calloc(size, sizeof(double));
  double *p2tmp = (double*) calloc(size, sizeof(double));

  const int all_modes[7] = {RNGV0_K21, RNGV0_K22, RNGV0_K32, RNGV0_K33, RNGV0_K43, RNGV0_K44, RNGV0_K55};
  for (int im = 0; im < 7; im++) {
    const int k = all_modes[im];
    if (!hlm->kmask[k]) continue;

    const int is_k22 = (k == RNGV0_K22);
    const int jmax_k = is_k22 ? jmax_22 : jmax;
    double *gate_k = is_k22 ? gate22 : gate;

    double ai0=0., ai1=0., bi0=0., bi1=0.;

    /* (3,2) DOES get a genuine NQC correction here, exactly like (2,2):
       its own (nu,spin) fit (A0_l3m2_sym/dA0_l3m2_sym/d2A0_l3m2_sym/
       omg0_l3m2_sym/domg0_l3m2_sym) is real, not placeholder, and (since
       comparable_mass_fitter.py's run_primary_fit_multistart dual-fit
       change) targets the SPHERICAL (3,2) mode -- exactly the basis this
       NQC correction (on
       hlm->ampli/phase[RNGV0_K32], the SPHERICAL multipole) needs, matching
       kerrorbits/ringdown.py's own get_nqc_multipole (using
       nqc_point_vals_A22pk, also spherical-basis). This does NOT double
       up with rngv0_attach_mixed_mode_with_target's own use of
       QNMHybridFitCab_rngv0_lm(k32,...)'s A0/dA0/d2A0/omg0/domg0 output as
       Y(3,2)'s "natural" mixing target -- that target is read DIRECTLY
       from the fit, not by re-reading hlm->ampli[RNGV0_K32][idx] (which
       this correction also updates, but only its resulting PHASE is
       still used downstream, via hlm->phase[RNGV0_K32][idx] -- matching
       kerrorbits' own phases_Y[lm] = rm2pi_from_phase(phase of the
       NQC-corrected signal at t_match), which is exactly why this
       correction is needed here, not skippable in favor of the raw
       untouched array).
       (4,3) still gets NO NQC correction (ai0=ai1=bi0=bi1=0 identically,
       skipped below): no dedicated fit exists for it yet
       (QNMHybridFitCab_rngv0_lm's k43 case is identically 0) -- its
       spherical trajectory is simply left as whatever the standard, mode-
       independent factorized-resummed PN inspiral-plunge machinery
       already gives it, and rngv0_attach_mixed_mode_with_target's own
       cA2==0.0 fallback reads THIS untouched value/phase as Y(4,3)'s
       own "natural" target. */
    if (k != RNGV0_K43) {
      D0(hlm_mrg->phase[k], dt, size, omg);
      D0(omg, dt, size, domg);

      double ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai;
      double max_A, max_dA, max_d2A, max_omg, max_domg;
      QNMHybridFitCab_rngv0_lm(k, nu, X1, X2, chi1, chi2, Mbh, abh,
                             &ca1,&ca2,&ca3,&ca4,&ca5,&cb1,&cb2,&cb3,&sigmar,&sigmai,
                             &max_A, &max_dA, &max_d2A, &max_omg, &max_domg,
                             NULL, NULL, NULL, NULL);

      /* max_A/max_dA/max_omg (and max_domg for (2,2)) are ALWAYS
         replaced below by this mode's own calibrated template,
         evaluated analytically via eob_wav_ringdown_ADeriv_rngv0 (at
         x=A22_t0_shift for (2,2), the only mode whose matching point
         can move; x=0 for every other mode, the same point the fit
         already targets, so this is a no-op there for A/dA/omg -- they
         match the fit's x=0 output to machine precision). domg is
         handled separately, see rngv0_HM_domg_use_fit above. */
      double Aa,dAa,d2Aa,omga,domga;
      eob_wav_ringdown_ADeriv_rngv0(is_k22 ? A22_t0_shift : 0.0, Mbh,
                                  ca1,ca2,ca3,ca4,ca5,cb1,cb2,cb3,sigmar,sigmai,
                                  &Aa,&dAa,&d2Aa,&omga,&domga);
      max_A = Aa; max_dA = dAa; max_d2A = d2Aa; max_omg = omga;
      if (is_k22 || !rngv0_HM_domg_use_fit) max_domg = domga;

      double P[2], M[4], oodetM;

      for (int j=0; j<size; j++) p1tmp[j] = fabs(hlm_mrg->ampli[k][j]);
      for (int j=0; j<size; j++) { m11[j] = n1[j]*p1tmp[j]; m12[j] = n2[j]*p1tmp[j]; }
      D0(m11, dt, size, m21);
      D0(m12, dt, size, m22);
      D0(p1tmp, dt, size, p2tmp);

      P[0] = max_A  - p1tmp[jmax_k];
      P[1] = max_dA - p2tmp[jmax_k];
      M[0] = m11[jmax_k]; M[1] = m12[jmax_k]; M[2] = m21[jmax_k]; M[3] = m22[jmax_k];
      oodetM = 1.0/(M[0]*M[3]-M[1]*M[2]);
      if (isfinite(oodetM)) {
        ai0 = (M[3]*P[0] - M[1]*P[1])*oodetM;
        ai1 = (M[0]*P[1] - M[2]*P[0])*oodetM;
      }

      P[0] = omg[jmax_k]  - max_omg;
      P[1] = domg[jmax_k] - max_domg;
      M[0] = d_n4[jmax_k]; M[1] = d_n5[jmax_k]; M[2] = d2_n4[jmax_k]; M[3] = d2_n5[jmax_k];
      oodetM = 1.0/(M[0]*M[3]-M[1]*M[2]);
      if (isfinite(oodetM)) {
        bi0 = (M[3]*P[0] - M[1]*P[1])*oodetM;
        bi1 = (M[0]*P[1] - M[2]*P[0])*oodetM;
      }
    }

    if (VERBOSE) {
      printf("NQC coefficients for mode k=%d (rngv0 model):\n", k);
      PRFORMd("a1",ai0); PRFORMd("a2",ai1);
      PRFORMd("b1",bi0); PRFORMd("b2",bi1);
    }
    for (int j=0; j<size; j++) {
      hnqc->ampli[k][j] = 1. + gate_k[j]*(ai0*n1[j] + ai1*n2[j]);
      hnqc->phase[k][j] =      gate_k[j]*(bi0*n4[j] + bi1*n5[j]);
    }
    for (int j=0; j<size; j++) {
      hlm_mrg->ampli[k][j] *= hnqc->ampli[k][j];
      hlm_mrg->phase[k][j] -= hnqc->phase[k][j];
    }

    /* Apply the SAME (ai0,ai1,bi0,bi1) to the full waveform/dynamics --
       skipped entirely when all four are exactly 0 (k32/k43's own no-op,
       see above): NOT just an optimization -- n1f..n5f below are
       evaluated fresh, per-j, straight from dyn's own (FULL-length, not
       dyn_mrg's merger-segment-only) r/prstar/Omega/ddotr, unlike n1/n2/
       n4/n5 above (precomputed ONCE from dyn_mrg, already confirmed
       finite by every other mode's own genuinely-nonzero correction).
       For some configurations dyn's own arrays are 0/ill-defined at
       some j outside the merger segment (e.g. verified: high-spin,
       unequal-mass SXS:BBH:0293-like parameters), which 0.0*(0/0 or
       Inf) turns into a genuine NaN via IEEE-754 (0*NaN=NaN, not 0) --
       invisible for every OTHER mode, whose ai0..bi1 are never exactly
       0.0, but a real, silent corruption of hlm->ampli/phase[k] (from
       j=0, i.e. the WHOLE array, not just the ringdown tail) once k32/
       k43 started deliberately using an EXACT 0.0 no-op. */
    if (ai0 != 0.0 || ai1 != 0.0 || bi0 != 0.0 || bi1 != 0.0) {
    double *rf       = dyn->data[EOB_RAD];
    double *wf       = dyn->data[EOB_MOMG];
    double *pr_starf = dyn->data[EOB_PRSTAR];
    double *ddotrf   = dyn->data[EOB_DDOTR];
    const double fact_sigmoid_k = is_k22 ? fact_sigmoid_22 : fact_sigmoid;
    const int fullsize = hlm->size;
    for (int j=0; j<fullsize; j++) {
      const double pr_star2f = SQ(pr_starf[j]);
      const double r2f       = SQ(rf[j]);
      const double w2f       = SQ(wf[j]);
      const double n1f = pr_star2f/(r2f*w2f);
      const double n2f = ddotrf[j]/(rf[j]*w2f);
      const double n4f = pr_starf[j]/(rf[j]*wf[j]);
      const double n5f = n4f*r2f*w2f;
      const double gatef = fact_sigmoid_k/(1. + exp(-alpha_sigmoid*(hlm->time[j] - t0_sigmoid)));
      hlm->ampli[k][j] *= (1. + gatef*(ai0*n1f + ai1*n2f));
      hlm->phase[k][j] -= gatef*(bi0*n4f + bi1*n5f);
    }
    }
  }

  free(n1); free(n2); free(n4); free(n5);
  free(d_n4); free(d_n5); free(d2_n4); free(d2_n5);
  free(gate); free(gate22);
  free(omg); free(domg); free(m11); free(m12); free(m21); free(m22);
  free(p1tmp); free(p2tmp);
}
