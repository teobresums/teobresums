/** \file TEOBResumS.h
 *  \brief Header file of the TEOBResumS C code
 *
 * This file contains all the macros, typdef, and routine prototype.
 *
 */

#define _GNU_SOURCE /* This is just for getline() */
#include <stdlib.h>
#include <stdio.h>
#include <stdbool.h>
#include <unistd.h>
#include <complex.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <ctype.h>

#include <gsl/gsl_math.h>
#include <gsl/gsl_sf.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_roots.h>
#include <gsl/gsl_multiroots.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_multifit.h>

#ifdef _OPENMP
#include <omp.h>
#define omp ignore
#endif

/** Following macros can be set during compilation for special feats */
/* NOTE: below are the defaults; macros should be changed exclusively from makefile */

#ifndef USETIMERS
#define USETIMERS (0) /* This requires OMP otherwise do nothing! */
#endif

#ifndef VERBOSE
#define VERBOSE (0) /* verbose mode is off by default */
#endif

#ifndef POSTPOSTCIRCULAR
#define POSTPOSTCIRCULAR (1) /* use post-post-circular initial conditions by default */
#endif

#ifndef EXCLUDESPINSPINTIDES
#define EXCLUDESPINSPINTIDES (0) /* use tidally deformed centr. radius with self-spin and tides by default */
#endif

#ifndef USEBTIDALPOTENTIAL
#define USEBTIDALPOTENTIAL (1) /* add B LO tidal potential */
#endif

#ifndef USERK45
#define USERK45 (1) /* use GSL rkf45 instead of rk8pd */
#endif

#ifndef DEBUG 
#define DEBUG (0) /* global debug option */ 
#endif

#ifndef USERFUNCS
#define USERFUNCS (0)
#endif

#ifndef PROFILING
#define PROFILING (0) /* section timers and r.h.s. call counters */
#endif

/** Macros */
#define TEOBResumS_Info "TEOBResumS code (c) 2017-2022"
#define TEOBResumS_Usage "COMMAND LINE USAGE:\n\
./TEOBResumS.x [options] or ./TEOBResumS.x -p [parfile_name]\n\n\
Options:\n\
  -M [total mass]\n\
  -q [mass ratio]\n\
  -Z [chi1z]\n\
  -z [chi2z]\n\
  -X [chi1x]\n\
  -x [chi2x]\n\
  -Y [chi1y]\n\
  -y [chi2y]\n\
  -L [lambda1]\n\
  -l [lambda2]\n\
  -d [distance]\n\
  -i [inclination]\n\
  -f [initial frequency]\n\
  -R [sampling rate]\n\
  -o [output:yes/no]\n\
  -g [geometric_units:yes/no]\n\n\
Note: if a parfile is specified together with other options, the latter are overwritten by the parfile.\n"

#define STRLEN 1024 /** Standard string length */
 
#define SIGN(x,y) ((y) >= 0.0 ? fabs(x) : -fabs(x)) 
#define typeof __typeof__
#define MAX(a,b)				\
  ({ typeof (a) _a = (a);			\
    typeof (b) _b = (b);			\
    _a > _b ? _a : _b; })       
#define MIN(a,b)				\
  ({ typeof (a) _a = (a);			\
    typeof (b) _b = (b);			\
    _a < _b ? _a : _b; })       
#define MAX3(a,b,c) (((a) > (b)) ? MAX(a,c) : MAX(b,c))
#define MIN3(a,b,c) (((a) < (b)) ? MIN(a,c) : MIN(b,c))
#define SQ(a) ((a)*(a))
#define DISZERO(a,eps) (fabs((a))<(eps)) /** Is double = 0 to precision eps ?*/
#define DEQUAL(a,b,eps) (fabs((a)-(b))<(eps)) /** double compare */
#define DUNEQUAL(a,b,eps) (fabs((a)-(b))>(eps))
#define STREQUAL(s,t) ((strcmp((s),(t))==0)) /** string compare */  
#define SWAPTRS(a,b)				\
  ({						\
    typeof(a) temp;				\
    temp = a;					\
    a = b;					\
    b = temp;					\
  })
/* helpers for formatted printf */
#define PRSECTN(s) {printf("#\n# %s\n#\n",s);} /* Print section */
#define PRFORMd(s,x) {printf("%-40s = %.16e\n", s,x);} /* Print double */
#define PRFORMi(s,x) {printf("%-40s = %d\n", s,x);} /* Print int */
#define PRWARN(s) {printf("# WARNING: %s\n",s);} 
#define INT2YESNO(i)((i)?"yes":"no")
#define YESNO2INT(s)((strcmp(s,"yes")==0)?1:0)
/* helpers for debug */
#define DBGPR(s) printf("DEBUG: %s\n",s);
#define DBGSTOP errorexit("DEBUG: STOP");

/* indexes of 3-vectors */
enum{Ix, Iy, Iz, IN3};

/* Useful constants */
#define Pi (3.1415926535897932384626433832795028)
#define TwoPi (6.283185307179586476925286766559)
#define Sqrt2 (1.41421356237309504880168872420969808)
#define Sqrt3 (1.73205080756887729352744634150587237)
#define ooSqrt2 (0.707106781186547524400844362104849039284836)
#define Log1  (0.)
#define Log2  (0.693147180559945309417232)
#define Log3  (1.09861228866810969139525)
#define Log4  (1.38629436111989061883446)
#define Log5  (1.60943791243410037460076)
#define Log6  (1.79175946922805500081248)
#define Log7  (1.94591014905531330510535)
#define MSUN_M (1.476625061404649406193430731479084713e3)  /* G/c^3 */
#define MSUN_S (4.925491025543575903411922162094833998e-6) /* G/c^3 */
#define MPC_M  (3.085677581491367278913937957796471611e22) 
#define EulerGamma (0.5772156649015328606065121)
#define EulerGamma_Log2 (1.27036284546147817002374) /** EulerGamma + Log2 */
#define Zeta3 (1.20205690315959428539) /** Riemman Z of 3*/ 
#define TEOB_LAMBDA_TOL (1.0)   /* Minimum tidal Lambda_2 value */
#define TEOB_R0_THRESHOLD (14)  /* PA minimum tolerated radius */
#define POSTADIABATIC_NSTEP_MIN (10) /* Minimum requires PA steps, any less than this, the code switches off PA */

/* Eccentric post-adiabatic stage (TEOBResumSPostAdiabEcc.c) */
#define ECCPA_NODES_MAX         (64)      /* max nodes of an orbit average (initial data) */
#define ECCPA_NODES_DIM         (2*ECCPA_NODES_MAX) /* per-node arrays: gap series uses 2N nodes */
#define ECCPA_HARMONICS_DIM     (ECCPA_NODES_DIM/2) /* max harmonic of a series on N nodes */
#define ECCPA_ORDER_MAX         (3)       /* highest order of rates and oscillating parts */
#define ECCPA_HARMONICS_MAX     (16)      /* harmonics kept in stored series */
#define ECCPA_NPER_MIN          (2)       /* min samples per orbital period */
#define ECCPA_NPER_FLOOR        (16)      /* min samples per period of reconstruction, if run starts above it */
#define ECCPA_NEWTON_RTOL       (1e-14)   /* Newton relative tolerance (r_circ, r_c) */
#define ECCPA_E_DIRECT          (0.02)    /* e_geo above which g(r_c), gap are differences of H */
#define ECCPA_E_TAYLOR          (2e-4)    /* e_geo below which dr_c/dr_a, dr_c/dpphi take their e -> 0 limit */
#define ECCPA_PROBE_RA          (1e-3)    /* r_a/r_c of the probe orbit for kappa_m */
#define ECCPA_DU_RA             (1e-3)    /* U step of map derivatives = (this * r_c)^2 */
#define ECCPA_DPPHI_REL         (1e-6)    /* relative pphi step of map, n, omega derivatives */
#define ECCPA_CKPT_MAX          (32)      /* max checkpoints */

/** Simple/generic error handler */
#define ERROR (1) /** generic error int */
enum{OK,                       /**< No error */
     ERROR_OUTOFMEM,           /**< Out of memory */
     ERROR_FILEOPEN,           /**< Error opening file */
     ERROR_MKDIR,              /**< Error while making directory */
     ERROR_ROOTFINDER,         /**< Root finder failed */
     ERROR_ODEINT,             /**< ODE solver failed */
     ERROR_SPIN_DYN,           /**< Spin dynamics failed */
     ERROR_INITIAL_CONDITIONS, /**< Initial conditions failed */
     ERROR_SET_PARAMS,         /**< Error setting parameters */
     ERROR_RINGDOWN,           /**< Ringdown failed */
     NERROR                    /**< Number of errors */
};
static const char* eob_error_msg[] = {
  "ok",
  "out of memory", "error opening file", "error while making directory",
  "root finder failed.", "ODE solver failed.", "Error in spin dynamics.", "initial conditions failed.",
  "error setting parameters.", "ringdown failed."
};

/** Index list of EOB evolved variables */
enum{
  EOB_EVOLVE_RAD,          /**< index of r */
  EOB_EVOLVE_PHI,          /**< index of phi */
  EOB_EVOLVE_PRSTAR,       /**< index of Prstar */
  EOB_EVOLVE_PPHI,         /**< index of Pphi */
  EOB_EVOLVE_NVARS         /**< number of EOB evolved variables */
};
static const char* eob_evolve_var[] = {"r","phi","Prstar","Pphi"};

/** Index list of EOB variables for initial data */
enum{
  EOB_ID_RAD,          /**< index of r */
  EOB_ID_PHI,          /**< index of phi */
  EOB_ID_PPHI,         /**< index of Pphi */
  EOB_ID_PRSTAR,       /**< index of Prstar */
  EOB_ID_PR,           /**< index of Pr */
  EOB_ID_J,            /**< index of j */
  EOB_ID_E0,           /**< index of E0 */
  EOB_ID_OMGJ,         /**< index of Omega */
  EOB_ID_NVARS         /**< number of EOB variables for initial data */
};
static const char* eob_id_var[] = {"r","phi","Pphi","Prstar","Pr","j","E0","Omega"};

/** Index list of EOB dynamical variables (to be stored in arrays) */ 
enum{
  EOB_RAD,               /**< index of r */
  EOB_PHI,               /**< index of phi */
  EOB_PPHI,              /**< index of Pphi */
  EOB_MOMG,              /**< index of M Omega */
  EOB_DDOTR,             /**< index of ddotr */
  EOB_PRSTAR,            /**< index of Prstar */
  EOB_OMGORB,            /**< index of pure orbital frequency Omega orb */
  EOB_E0,                /**< index of E0 */
  EOB_DYNAMICS_NVARS     /**< number of EOB dynamical variables */
};
static const char* eob_var[] = {"r","phi","Pphi","MOmega","ddor","Prstar","MOmega_orb","E"};

#define KMAX (35) /** Multipolar linear index, max value */
#define PMTERMS_eps (1) /** Switch on Fujita-Iyer point-mass terms. This is hard-coded here */

/** List for binary type */
enum{
  BINARY_BBH,            /**< binary black hole */
  BINARY_BNS,            /**< binary neutron star */
  BINARY_BHNS,           /**< black hole-neutron star */
  BINARY_BHNS_TD,        /**< black hole-neutron star, tidal disruption */
  BINARY_NOPT            /**< number of binary types */
};

/** List for fits Lambda_ell(Lambda2) */
enum{
  Lambda234_fits_NO,                /**< no fits */
  Lambda234_fits_YAGI13,            /**< Yagi et al. 2013, ell < 5 */
  Lambda234_fits_GODZIEBA20,        /**< Godzieba et al. 2020, ell < 5 */
  Lambda2345678_fits_GODZIEBA20,    /**< Godzieba et al. 2020, ell < 9 */
  Lambda234_fits_NOPT               /**< number of fits */
};
static const char* const use_lambda234_fits_opt[] = {"no","YAGI13","GODZIEBA20_ell4", "GODZIEBA20_ell8", "undefined"};

/** List of options for orbital A potential */
enum{
  A_5PNlog,            /**< 5PNlog resummed with P15 */
  A_GSF,               /**< GSF A, Pade' resummed */
  A_5PNlogP33,         /**< 5PNlog resummed with P33 */
  A_5PNlogP33_newlogs, /**< 5PNlog resummed with P33, separate log resummation */
  A_NOPT               /**< number of options */
};
static const char* const A_opt[] = {"PN", "GSF", "5PNlogP33", "5PNlogP33_newlogs", "undefined"};

/** List of options for orbital D potential */
enum{
  D_3PN,            /**< 3PN, Pade' resummed */
  D_GSF,            /**< GSF D, Pade' resummed */
  D_5PNP32,         /**< 5PN, Pade' resummed with P32*/ 
  D_5PNP32_newlogs, /**< 5PN, Pade' resummed with P32, separate log resummation*/ 
  D_NOPT            /**< number of options */
};
static const char* const D_opt[] = {"PN", "GSF", "5PNP32", "5PNP32_newlogs", "undefined"};

/** List of options for orbital Q potential */
enum{
  Q_3PN,          /**< 3PN, Taylor exp */
  Q_GSF,          /**< GSF Q, Pade' resummed */
  Q_5PNloc,       /**< 5PN local, Taylor exp */
  Q_5PN,          /**< 5PN, Taylor exp */
  Q_NOPT          /**< number of options */
};
static const char* const Q_opt[] = {"PN", "GSF", "5PNloc", "5PN", "undefined"};

enum{
  a6c_fits_NO,                /**< no fits */
  a6c_fits_V0,                /**< V0 fits, Nagar et al 2018 */
  a6c_fits_HM,                /**< HM fits, Nagar et al 2020 */
  a6c_fits_HM_2023,           /**< HM fits, Nagar et al 2023 */
  a6c_fits_ecc,               /**< ecc fits, Nagar et al TODO add ref */
  a6c_fits_P33_HM4PN22,       /**< ecc fits, Nagar et al in prep */
  a6c_fits_P33_newlogs,       /**< Fit with separate log resummation, 2407.04762 */
  a6c_fits_P33_impqc,         /**< Fit with separate log resummation, 2407.04762, but using P33_impqc instead of P33_newlogs for the A potential */
  a6c_fits_NOPT               /**< number of fits */
};
static const char* const use_a6c_fits_opt[] = {"no", "v0", "HM", "HM_2023", "ecc", "HM4PN22", "newlogs", "impqc", "undefined"};

enum{
  cN3LO_fits_NO,              /**< no fits */
  cN3LO_fits_V0,              /**< V0 fits, Nagar et al 2018 */
  cN3LO_fits_HM,              /**< HM fits, Nagar et al 2020 */
  cN3LO_fits_HM_2023_420,     /**< HM fits, Nagar et al 2023, v420 */
  cN3LO_fits_HM_2023_430,     /**< HM fits, Nagar et al 2023, v430 */
  cN3LO_fits_HM_2023_431,     /**< HM fits, Nagar et al 2023, v431 */
  cN3LO_fits_HM_2023_432,     /**< HM fits, Nagar et al 2023, v432 */
  cN3LO_fits_ecc,             /**< ecc fits, Nagar et al TODO add ref */
  cN3LO_fits_P33_HM4PN22,     /**< ecc fits, Nagar et al in prep */
  cN3LO_fits_P33_newlogs,     /**< Fits with separate log resummation, 2407.04762 */
  cN3LO_fits_P33_impqc,       /**< Fits with separate log resummation, 2407.04762, but using P33_impqc instead of P33_newlogs for the A potential */
  cN3LO_fits_NOPT             /**< number of fits */
};
static const char* const use_cN3LO_fits_opt[] = {"no", "v0", "HM", "HM_420", "HM_430", "HM_431", "HM_432", "ecc", "HM4PN22", "newlogs", "impqc", "undefined"};

/** List of options for tidal potential */
enum{
  TIDES_OFF,               /**< no tides , keep first to allow syntax: if(use_tidal) { ... */
  TIDES_NNLO,              /**< NNLO PN tides */
  TIDES_TEOBRESUM,         /**< TEOBResum tides */
  TIDES_TEOBRESUM3,        /**< TEOBResum3 tides, Akcay et al 2018 */
  TIDES_TEOBRESUM_BHNS,    /**< TEOBResum BHNS tides */
  TIDES_NOPT               /**< number of tides options */
};
static const char* const tides_opt[] = {"no","NNLO","TEOBRESUM", "TEOBRESUM3", "TEOBRESUM_BHNS","undefined"};

/** List of options for the gravitomagnetic tidal potential */
enum{
  TIDES_GM_OFF,            /**< no GM tides, keep first to allow syntax: if(use_tidal_gravitomagnetic) { ... */
  TIDES_GM_PN,             /**< PN GM tides */
  TIDES_GM_GSF,            /**< GSF GM tides */
  TIDES_GM_NOPT            /**< number of GM tides options */
};
static const char* const tides_gravitomagnetic_opt[] = {"no","PN","GSF","undefined"};

/** List of options for centrifugal radius */
enum{
  CENTRAD_LO,             /**< LO centrifugal radius */
  CENTRAD_NLO,            /**< NLO centrifugal radius */
  CENTRAD_NNLO,           /**< NNLO centrifugal radius */
  CENTRAD_NNLOS4,         /**< NNLO centrifugal radius with spin^4 */
  CENTRAD_NOSPIN,         /**< No spin in centrifugal radius */
  CENTRAD_NOTIDES,        /**< No tides in centrifugal radius */
  CENTRAD_NOPT            /**< number of centrifugal radius options */
};
static const char* const centrifugal_radius_opt[] = {"LO", "NLO", "NNLO", "NNLOS4", "NOSPIN", "NOTIDES"};

/** List of options for the time the Newtonian and NQC sigmoids are centred on */
enum{
  SIGMOID_TIME_OMGPEAK,     /**< Newtonian at tOmg_pk - delta, NQC at t_NQC - delta */
  SIGMOID_TIME_SEPARATRIX,  /**< both at t_sep + delta, the separatrix crossing */
  SIGMOID_TIME_NOPT         /**< number of sigmoid time options */
};
static const char* const sigmoid_time_opt[] = {"Omg_peak", "separatrix", "undefined"};

/** List of options for eccentric initial frequency */
enum{
  ECCFREQ_PERIASTRON,     /**< Initial frequency specified at periastron */
  ECCFREQ_AVERAGE,        /**< Initial frequency specified at average between r+ and r- */
  ECCFREQ_APASTRON,       /**< Initial frequency specified at apastron */
  ECCFREQ_ORBAVGD,        /**< Initial orbit-averaged frequency  */
  ECCFREQ_NOPT            /**< number of eccentric initial frequency options */
};
static const char* const ecc_freq_opt[] = {"periastron", "average", "apastron", "orbitaveraged"};

/** List of options for eccentric initial conditions */
enum{
  ECCICS_0PA,      /**< Adiabatic ICs */
  ECCICS_1PA,      /**< 1PA ICs */
  ECCICS_MA,       /**< Anomaly ICs */
  ECCICS_PAEQ,     /**< Post-adiabatic ICs from equinoctial maps, any anomaly */
  ECCICS_NOPT      /**< number of eccentric initial conditions options */
};
static const char* const ecc_ics_opt[] = {"0PA", "1PA", "MA", "PAeq", "undefined"};

/** Level of eccentric PA stage: LO (0, 1, 0), NLO (1, 2, 1), NNLO (2, 3, 2), NNLOp (3, 3, 2) in (map, rate, phase) */
enum { ECCPA_LEVEL_LO, ECCPA_LEVEL_NLO, ECCPA_LEVEL_NNLO, ECCPA_LEVEL_NNLOP, ECCPA_LEVEL_NOPT };
static const char* const eccpa_level_opt[] = {"LO", "NLO", "NNLO", "NNLOp", "undefined"};

/** List of options for flm amplitudes */
enum{
  USEFLM_SSLO,            /**< SSLO amplitudes */
  USEFLM_SSNLO,           /**< SSNLO amplitudes */
  USEFLM_SSNNLO,          /**< SSNNLO amplitudes */
  USEFLM_HM,              /**< HM amplitudes */
  USEFLM_HM_4PN22,        /**< HM amplitudes with 4PN in 22 */
  USEFLM_HM_6PN3p3,       /**< HM amplitudes with 4PN in 22, 3p3 in the other main modes, New Log Res */
  USEFLM_KERR,            /**< Kerr amplitudes */
  USEFLM_NOPT             /**< number of flm amplitudes options */
};
static const char* const use_flm_opt[] = {"SSLO", "SSNLO", "SSNNLO", "HM", "HM4PN22", "HM6PN3p3", "Kerr"};

/** List of options for flm_nc */
enum{
  USEFLM_NC_NO,            /**< No NC corrections to anything */
  USEFLM_NC_22,            /**< NC corrections to 22 mode only, and only to the Newtonian prefactor */
  USEFLM_NC_IMPQC,         /**< ImpQC NC corrections to flm amplitudes */
  USEFLM_NC_NOPT           /**< number of flm_nc amplitudes options */
};
static const char* const use_flm_nc_opt[] = {"no", "l2m2", "impqc", "undefined"};

/** List of options for flux_nc_order */
enum{
  FLUX_NC_ORDER_0PN,           /**< 0PN */
  FLUX_NC_ORDER_1PN,           /**< 1PN */
  FLUX_NC_ORDER_15PN,          /**< 1.5PN */
  FLUX_NC_ORDER_2PN,           /**< 2PN */
  FLUX_NC_ORDER_25PN,          /**< 2.5PN */
  FLUX_NC_ORDER_3PN,           /**< 3PN */
  FLUX_NC_ORDER_NOPT           /**< Number of delta lm nc orders */
};
static const char* const flux_nc_order_opt[] = {"0PN", "1PN", "1.5PN", "2PN", "2.5PN", "3PN"};

/** List of options for Fr */
enum{
  USE_FR_NO,            /**< No radial flux */
  USE_FR_ECC,           /**< Resummed, 2PN noncircular Fr */
  USE_FR_BD,            /**< Resummed, 2PN circular Fr */
  USE_FR_NEXT,          /**< Resummed, 2PN, Fphi-factorized Fr */
  USE_FR_FULL,          /**< Resummed, 2PN, Fphi-factorized full noncircular Fr */
  USE_FR_NOPT           /**< number of Fr options */
};
static const char* const use_Fr_opt[] = {"no", "ecc", "BD", "next", "full", "undefined"};

/** List of options for use_Fr_order */
enum{
  USE_FR_ORDER_0PN,           /**< 0PN */
  USE_FR_ORDER_1PN,           /**< 1PN */
  USE_FR_ORDER_15PN,          /**< 1.5PN */
  USE_FR_ORDER_2PN,           /**< 2PN */
  USE_FR_ORDER_25PN,          /**< 2.5PN */
  USE_FR_ORDER_3PN,           /**< 3PN */
  USE_FR_ORDER_NOPT           /**< Number of delta lm nc orders */
};
static const char* const use_Fr_order_opt[] = {"0PN", "1PN", "1.5PN", "2PN", "2.5PN", "3PN"};

/** List of options for hathlm_nc */
enum{
  USEHLM_NC_NO,            /**< No NC corrections to anything */
  USEHLM_NC_IMPQC,         /**< ImpQC NC corrections to hlm amplitudes */
  USEHLM_NC_NOPT           /**< number of flm_nc amplitudes options */
};
static const char* const use_hlm_nc_opt[] = {"no", "impqc"};

/** List of options for deltalm_nc */
enum{
  USEDELTALM_NC_NO,            /**< No NC corrections to anything */
  USEDELTALM_NC_IMPQC,         /**< ImpQC NC corrections to hlm phase */
  USEDELTALM_NC_NOPT           /**< number of hlm phase options */
};
static const char* const use_dlm_nc_opt[] = {"no", "impqc"};

/** List of options for deltalm_nc */
enum{
  DELTALM_NC_ORDER_1PN,           /**< 1PN */
  DELTALM_NC_ORDER_15PN,          /**< 1.5PN */
  DELTALM_NC_ORDER_2PN,           /**< 2PN */
  DELTALM_NC_ORDER_2PN_NOTAIL,    /**< 2PN, without 1.5PN tail term */
  DELTALM_NC_ORDER_NOPT           /**< Number of delta lm nc orders */
};
static const char* const use_dlm_nc_order_opt[] = {"1PN", "1.5PN", "2PN", "2PN_notail"};

/** List of options for ODE timestepping */
enum{
  ODE_TSTEP_UNIFORM,                       /**< uniform timestep */
  ODE_TSTEP_ADAPTIVE,                      /**< adaptive timestep */
  ODE_TSTEP_ADAPTIVE_UNIFORM_AFTER_LSO,    /**< adaptive timestep, uniform after LSO */
  ODE_TSTEP_NOPT                           /**< number of ODE timestepping options */
};
static const char* const ode_tstep_opt[] = {"uniform","adaptive","adaptive+uniform_after_LSO","undefined"};

/** List of options for the ODE stepper (GSL odeiv2 step type) */
enum{
  ODE_STEPPER_RKF45,       /**< explicit embedded Runge-Kutta-Fehlberg 4(5) */
  ODE_STEPPER_RK8PD,       /**< explicit embedded Runge-Kutta Prince-Dormand 8(9) */
  ODE_STEPPER_RKCK,        /**< explicit embedded Runge-Kutta Cash-Karp 4(5) */
  ODE_STEPPER_MSADAMS,     /**< variable-order, variable-step Adams multistep */
  ODE_STEPPER_RK4,         /**< explicit 4th order (classical) Runge-Kutta */
  ODE_STEPPER_AUTO,        /**< chosen per system in eob_set_params */
  ODE_STEPPER_NOPT         /**< number of ODE stepper options */
};
static const char* const ode_stepper_opt[] = {"rkf45","rk8pd","rkck","msadams","rk4","auto","undefined"};

/** List of options for 'usespin' parameter */
enum{
MODE_SPINS_NOSPIN,                       /**< no spin, deprecated */     
  MODE_SPINS_ALIGNED,                    /**< aligned spin */
  MODE_SPINS_GENERIC,                    /**< Precessing spin */
  MODE_SPINS_NOPT,                       /**< number of 'usespin' options */
};
static const char* const mode_spin_opt[] = {"nospin","aligned","generic","undefined"};

/** List for precesing vars indexes */
enum{
  EOB_EVOLVE_SPIN_SxA,                     /**< index of Sx for body 1 */
  EOB_EVOLVE_SPIN_SyA,                     /**< index of Sy for body 1 */
  EOB_EVOLVE_SPIN_SzA,                     /**< index of Sz for body 1 */
  EOB_EVOLVE_SPIN_SxB,                     /**< index of Sx for body 2 */
  EOB_EVOLVE_SPIN_SyB,                     /**< index of Sy for body 2 */
  EOB_EVOLVE_SPIN_SzB,                     /**< index of Sz for body 2 */
  EOB_EVOLVE_SPIN_Lx,                      /**< index of Lx */
  EOB_EVOLVE_SPIN_Ly,                      /**< index of Ly */
  EOB_EVOLVE_SPIN_Lz,                      /**< index of Lz */
  EOB_EVOLVE_SPIN_alp,                     /**< index of alpha euler angle */
  EOB_EVOLVE_SPIN_bet,                     /**< index of beta euler angle */
  EOB_EVOLVE_SPIN_gam,                     /**< index of gamma euler angle */
  EOB_EVOLVE_SPIN_Momg,                    /**< index of M Omega */
  EOB_EVOLVE_SPIN_NVARS,                   /**< number of precessing variables */
};
static const char* eob_prec_var[] = {
  "SxA","SyA","SzA",
  "SxB","SyB","SzB",
  "Lx","Ly","Lz",
  "alpha","beta","gamma",
  "Momega"};

/** List of options for beyond-merger euler angles extension */
enum{
  RD_EULERANGLES_CONSTANT,            /**< constant euler angles */
  RD_EULERANGLES_QNMs,                /**< QNMs euler angles */
  RD_EULERANGLES_NOPT,                /**< number of beyond-merger euler angles extension options */
};
static const char* ringdown_eulerangles_opt[] = {"constant", "QNMs", "undefined"};

/** List of merger-ringdown models */
enum{
  RINGDOWN_NAGAR20,        /**< BBH, Nagar+ 2020, arXiv:2001.09082 */
  RINGDOWN_GONZALEZ25,     /**< BHNS, Gonzalez+ 2025, arXiv:2507.00113 */
  RINGDOWN_POMPILI23,      /**< BBH, Pompili+ 2023, arXiv:2303.18039, all modes at the (2,2) peak, (3,2), (4,3) mixed */
  RINGDOWN_ALBANESI26,      /**< BBH, Albanesi+ 2026, arXiv:XXXX.YYYYY, all modes at the (2,2) peak, (3,2) mixed */
  RINGDOWN_AUTO,           /**< Gonzalez25 for BHNS, Nagar20 otherwise, see eob_set_params */
  RINGDOWN_NOPT,           /**< number of merger-ringdown models */
};
static const char* const ringdown_model_opt[] = {"Nagar20", "Gonzalez25", "Pompili23", "Albanesi26", "auto", "undefined"};

/** Omegadot for spin dynamics */
enum{
  SPIN_FLX_PN,              /**< PN Omegadot */
  SPIN_FLX_EOB,             /**< EOB Omegadot */
  SPIN_FLX_EOB_HYBRIDv1,    /**< EOB+PN Omegadot, hybrid, v1 */
  SPIN_FLX_EOB_HYBRIDv2,    /**< EOB+PN Omegadot, hybrid, v2 */
  SPIN_FLX_NOPT,            /**< number of Omegadot options */
};
static const char* spin_flx_opt[] = {"PN", "EOB", "HYBv1","HYBv2","undefined"};

/** Error handler for root finders */
enum{ 
  ROOT_ERRORS_NO,            /**< no error */
  ROOT_ERRORS_BRACKET,       /**< root is not bracketed */
  ROOT_ERRORS_MAXITS,        /**< root finder did not converge */
  ROOT_ERRORS_NOSUCC,        /**< root finder failed */
  ROOT_ERRORS                /**< number of root finder errors */
};
static const char* const root_errors[] = {"none","root is not bracketed.","root finder did not converged.","root finder failed."};
/* #define ROOTFINDER(i, x) {if ( ((i) = (x)) && ((i)>ROOT_ERRORS_NO) )  { errorexit(root_errors[(i)]); }} */
#define ROOTFINDER(i, x) {if ( ((i) = (x)) && ((i)>ROOT_ERRORS_NO) )  { printf("%s\n",root_errors[(i)]); }}

/** Maps between linear index and the corresponding (l, m) multipole indices */
extern const int LINDEX[KMAX]; /* defined in TEOBResumS.c */
extern const int MINDEX[KMAX]; /* defined in TEOBResumS.c */
extern const int KINDEX[9][9]; /* defined in TEOBResumS.c */ //FIXME: hardcoded for KMAX=35

/** Multipolar coefficients for NQC waveform */
typedef struct tagNQCcoefs
{
  double a1[KMAX];       /**< array of a1 amplitude coefficient */
  double a2[KMAX];       /**< array of a2 amplitude coefficient */
  double a3[KMAX];       /**< array of a3 amplitude coefficient */
  double b1[KMAX];       /**< array of b1 phase coefficient */
  double b2[KMAX];       /**< array of b2 phase coefficient */
  double b3[KMAX];       /**< array of b3 phase coefficient */
  double n[KMAX][6];
  int activemode[KMAX];  /**< mask for modes with nonzero NQC */
  int maxk;              /**< index of maximum active mode */
  int add;               /**< flag */
} NQCcoefs;

/** NQC basis on a time grid, per mode, built by the NQC solvers */
typedef struct tagNQCbasis
{
  int size;             /**< number of time samples */
  int n36;              /**< n3, n6 allocated (three-condition NQC) */
  int nder;             /**< time derivatives allocated, 0, 2 or 3 */
  double *n[6][KMAX];   /**< n[0..5][k] = n1..n6 of mode k */
  double *dn[6][KMAX];  /**< first time derivatives, phase basis only (dn[3..5]) */
  double *d2n[6][KMAX]; /**< second time derivatives, phase basis only */
  double *d3n[6][KMAX]; /**< third time derivatives, phase basis only */
} NQCbasis;

/** NQC data for flux and waveform */
typedef struct tagNQCdata
{
  NQCcoefs *flx;     /**< NQC coefficients for flux */
  NQCcoefs *hlm;     /**< NQC coefficients for waveform */
  NQCbasis *basis;   /**< NQC basis on a time grid */
} NQCdata;

/** Ringdown template coefficients of one mode */
typedef struct tagRingdownCoefs
{
  double a1, a2, a3, a4;  /**< amplitude coefficients */
  double a5;              /**< amplitude coefficient of the 1/cosh term, Albanesi26 template only */
  double b1, b2, b3, b4;  /**< phase coefficients */
  double sigmar, sigmai;  /**< QNM frequency, real and imaginary part */
  double alpha2, Apeak;   /**< tidal-disruption template only */
  int kbase;              /**< base mode (l-1,m) of a spheroidal template, -1 for a spherical one */
} RingdownCoefs;

extern NQCdata *NQC; /* defined in TEOBResumS.c */
extern int nNegAmp[KMAX]; /* modes stored with a negative amplitude, defined in TEOBResumSWaveform.c */

enum{
  NQC_NO,               /**< NQCs off */
  NQC_AUTO,             /**< NQCs automatically set */
  NQC_MANUAL,           /**< NQCs manually set */
  NQC_NOPT              /**< number of NQC options */
};
static const char* const nqc_opt[] = {"no", "auto", "manual"};

enum{
  NQC_FLX_NONE,                    /**< no NQCs */
  NQC_FLX_NRFIT_NOSPIN_201602,     /**< NQCs from NRfit, no spin  */
  NQC_FLX_NRFIT_SPIN_202002,       /**< NQCs from NRfit, spin  */
  NQC_FLX_FROMFILE,                /**< NQCs from file (iterative method)*/
  NQC_FLX_NOPT                     /**< number of NQC options */
};
static const char* const nqc_flx_opt[] = {"none", "nrfit_nospin201602", "nrfit_spin202002", "fromfile"};

enum{
  NQC_HLM_NONE,                    /**< no NQCs */
  NQC_HLM_NRFIT_NOSPIN_201602,     /**< NQCs from NRfit, no spin  */
  NQC_HLM_NRFIT_SPIN_202002,       /**< NQCs from NRfit, spin  */
  NQC_HLM_FROMFILE,                /**< NQCs from file (iterative method) */
  NQC_HLM_COMPUTE,                 /**< NQCs computed during merger attachment */
  NQC_HLM_NOPT                     /**< number of NQC options */
};
static const char* const nqc_hlm_opt[] = {"none", "nrfit_nospin201602", "nrfit_spin202002", "fromfile", "compute"};

/** Per-mode changes to the NQC basis n1, n2, n4, n5 (eob_set_nqc_basis) */
enum{
  NQC_BASIS_PLAIN,  /**< no per-mode change */
  NQC_BASIS_GIOTTO, /**< n2 and n5 of (2,1), and n5 of l>=3, times Omg^(2/3) */
  NQC_BASIS_DALI,   /**< as GIOTTO, l>=3 only if a spin is not positive; plus n2 of (3,2), (4,2), (4,3) */
  NQC_BASIS_NOPT    /**< number of NQC basis options */
};

/** Fits for the NR values at the NQC point (eob_set_nqc_point) */
enum{
  NQC_POINT_22,     /**< (2,2) only, eob_nqc_point */
  NQC_POINT_HM,     /**< higher modes, template coefficients at the (2,2) peak for knqcpeak22 */
  NQC_POINT_HM_D2,  /**< higher modes, also second derivatives (three-condition NQC) */
  NQC_POINT_BHNS,   /**< higher modes, BHNS fits */
  NQC_POINT_NOPT    /**< number of NQC point options */
};

enum { 
  FIRSTCALL_EOBWAVFLMV1,          /**< first call to eob_wav_flm_v1 */
  FIRSTCALL_EOBWAVFLMHM,          /**< first call to eob_wav_flm_HM */
  FIRSTCALL_EOBWAVFLMHM4PN22,     /**< first call to eob_wav_flm_HM_4PN22 */
  FIRSTCALL_EOBWAVFLMHM6PN3P3,    /**< first call to eob_wav_flm_HM_6PN3P3 */
  FIRSTCALL_EOBWAVFLMKERR,        /**< first call to eob_wav_flm_Kerr */
  FIRSTCALL_EOBWAVFLMKERRS,       /**< first call to eob_wav_flm_s_Kerr */ 
  FIRSTCALL_EOBDYNSGS,            /**< first call to eob_dyn_s_gs */
  FIRSTCALL_SPINDYN,              /**< first call to spin_dyn */
  FIRSTCALL_PNMOMG,               /**< first call to PN omega in spin dyn rhs */
  NFIRSTCALL                      /**< number of firstcalls */
};

enum {
  DOMAIN_TD,                   /**< time domain */
  DOMAIN_FD,                   /**< frequency domain */
};

enum {
  MODEL_DALI,                   /**< Dalì (eccentric) model */
  MODEL_GIOTTO,                 /**< Giotto (quasi-circ) model */
  MODEL_NOPT,                   /**< number of options for model */
};
static const char* const model_opt[] = {"Dali", "Giotto", "undefined"};

/** Waveform data type */
typedef struct tagWaveform
{
  int size;          /**< size of arrays */
  double *time;      /**< time array */
  double *real;      /**< real part */
  double *imag;      /**< imaginary part */
  double *ampli;     /**< amplitude */
  double *phase;     /**< phase */
  char name[STRLEN]; /**< name of waveform */
}  Waveform;

/** FD Waveform data type */
typedef struct tagWaveformFD
{
  int size;           /**< size of arrays */
  double *freq;       /**< frequency array */
  double *preal;      /**< real part of plus polarization */
  double *pimag;      /**< imaginary part of plus polarization */
  double *creal;      /**< real part of cross polarization */
  double *cimag;      /**< imaginary part of cross polarization */
  double *ampli;      /**< amplitude */
  double *phase;      /**< phase */
  char name[STRLEN];  /**< name of waveform */
}  WaveformFD;

/** Multipolar waveform data type */
typedef struct tagWaveform_lm
{
  int size;              /**< size of arrays */
  double *time;          /**< time array */
  double *ampli[KMAX];   /**< amplitude */
  double *phase[KMAX];   /**< phase */
  char name[STRLEN];     /**< name of waveform */
  int kmask[KMAX];       /**< mask for multipoles */
  int kmask_nqc[KMAX];   /**< mask for NQCs */
}  Waveform_lm;

/** Multipolar FD waveform data type */
typedef struct tagWaveformFD_lm
{
  int size;
  double *freq;                  /**< frequency array */
  double *ampli[KMAX];           /**< amplitude */
  double *phase[KMAX];           /**< phase */
  double *F[KMAX], *Fdot[KMAX];  /**< Freq, and drvts for SPA */
  char name[STRLEN];             /**< name of waveform */
  int kmask[KMAX];               /**< mask for multipoles */
  int kmask_nqc[KMAX];           /**< mask for NQCs */
}  WaveformFD_lm;


/** Multipolar waveform at given time or frequency, comes at handy */
typedef struct tagWaveform_lm_t
{
  double time;         /**< time */
  double freq;         /**< frequency */
  double ampli[KMAX];  /**< amplitude */
  double phase[KMAX];  /**< phase */
  int kmask[KMAX];     /**< mask for multipoles */
  int kmask_nqc[KMAX]; /**< mask for NQCs */
}  Waveform_lm_t;

/** Data type for spin dynamics */
typedef struct tagDynamicsSpin
{
  int size;                                                    /**< size of arrays */
  double *time;                                                /**< time array */
  double *data[EOB_EVOLVE_SPIN_NVARS];                         /**< spin dynamics data array */
  double y[EOB_EVOLVE_SPIN_NVARS], dy[EOB_EVOLVE_SPIN_NVARS];  /**< spin eqns dynamics variables and rhs */
  double t, dt;                                                /**< current time and timestep */
  double t_stop;                                               /**< stopping time, if >0 */
  double omg_stop;                                             /**< stopping frequency Momega */
  double omg_backward;                                         /**< omega which divides backward from forward spin evolution */
  double time_backward;                                        /**< time  which divides backward from forward spin evolution */
  gsl_spline *spline[EOB_EVOLVE_SPIN_NVARS];                   /**< splines for spin dynamics */
  gsl_interp_accel *accel[EOB_EVOLVE_SPIN_NVARS];              /**< accelerators for spin dynamics */
} DynamicsSpin;

/** eob_metric_s cache, slots and outputs per slot */
#define EOB_METRIC_CACHE_NSLOTS 2
#define EOB_METRIC_CACHE_NOUT   15

/** Chebyshev table of nfunc functions of one variable v. v is split into intervals of width dv,
    each with its own fit of CHEB_N coefficients, fitted on first use. See cheb_table_eval */
#define CHEB_N 12
typedef struct tagChebTable {
  int    nfunc;                 /**< number of functions, 0 until the owner sets the table up */
  double dv;                    /**< interval width */
  int    imin, imax;            /**< intervals in the table, imin <= i < imax */
  int    *ok;                   /**< fitted intervals, allocated on first use */
  double *c;                    /**< coefficients [(i*nfunc + k)*CHEB_N + n], allocated on first use */
  double w[CHEB_N][CHEB_N];     /**< fit weights cos(Pi n (j + 1/2)/N) */
} ChebTable;

/** f_lm table in x. It skips the first interval, whose edge x = 0 is singular for the log(x) of rho_lm */
#define EOB_FLM_CHEB_DX        (0.0025)
#define EOB_FLM_CHEB_NINTERVAL 137 /* the table ends at x = 0.3425, beyond it eob_wav_flm_tab computes f_lm without the table */

/** Metric table in u = 1/r, for the nine r-only outputs of eob_metric_s (A, B, their derivatives,
    r_c and its derivatives). It fits r_c - r rather than r_c, which is smooth in u */
#define EOB_METRIC_CHEB_NFUNC       9
#define EOB_METRIC_CHEB_DU         (0.02)
#define EOB_METRIC_CHEB_NINTERVAL  10    /* the table ends at u = 0.2, r = 5, inside it the code computes the metric without the table */
#define EOB_METRIC_CHEB_RMIN_TIDES (9.)  /* with tides only beyond r = 9, else a binary stopping on a join between intervals gets a corrupted peak */

/** Tail-phase table in w = Omega H, arg Gamma(l + 1 - 2 i m w) of KMAX modes */
#define EOB_TAIL_CHEB_DW        (0.01)
#define EOB_TAIL_CHEB_NINTERVAL 50    /* table ends at w = 0.5, beyond it phase is computed without table */

/** r.h.s. quantities stored for the wvf, see Dynamics.wavc */
enum{
  WAVC_H,
  WAVC_HEFF,
  WAVC_JHAT,
  WAVC_ROMEGA,
  WAVC_OMG,
  WAVC_DDOTR,
  WAVC_RDOT,
  WAVC_R2DOT,
  WAVC_R3DOT,
  WAVC_OMEGADOT,
  WAVC_OMEGA2DOT,
  WAVC_PRSDOT,
  EOB_WAVC_NVARS
};

/** Dynamics data type */
typedef struct tagDynamics
{
  char name[STRLEN];
  
  /* various pointwise variables */
  int store; /* store following values? */
  int noflx; /* compute rhs without flux */
  double t, r, phi, pphi, prstar, ddotr, Omg, Omg_orb;
  double rdot, r2dot, r3dot, r4dot, r5dot, Omegadot, Omega2dot, Omega3dot, Omega4dot, prsdot;
  double tOmg_pk;
  double t_sep;                                         /**< separatrix crossing time, valid if sep_found */
  int sep_found;                                        /**< 1 if a separatrix crossing was found */
  double H, Heff, Heff_orb, E, jhat, r_omega, psi, v_phi;     /**< current Hamiltonian, angular momentum and derived variables */
  double A,dA,d2A, B,dB;                                      /**< current A,B and derived variables */
  double MOmg, MOmg_prev, tMOmgpeak;                          /**< current M Omega and previous value, time of the Omega peak */
  double dress_tides_fmode_A[6], dress_tides_fmode_B[6];      /**< dressing factors for adiabatic tidal pars  */
  double dress_tides_fmode_A_u[6], dress_tides_fmode_B_u[6];  /**< dressing factors for adiabatic tidal pars, drvts wrt u   */
  double dressed_C_Q1, dressed_C_Q1_u, dressed_C_Q1_uu;       /**< dressing factors for spin-induced quadrupole and drvts   */
  double dressed_C_Q2, dressed_C_Q2_u, dressed_C_Q2_uu;       /**< dressing factors for spin-induced quadrupole and drvts   */
  double dressed_C_Oct1, dressed_C_Oct1_u, dressed_C_Oct1_uu; /**< dressing factors for spin-induced octupole and drvts   */
  double dressed_C_Oct2, dressed_C_Oct2_u, dressed_C_Oct2_uu; /**< dressing factors for spin-induced octupole and drvts   */
  double dressed_C_Hex1, dressed_C_Hex1_u, dressed_C_Hex1_uu; /**< dressing factors for spin-induced hexadecapole and drvts   */
  double dressed_C_Hex2, dressed_C_Hex2_u, dressed_C_Hex2_uu; /**< dressing factors for spin-induced hexadecapole and drvts   */

  /* eob_metric_s values stored for the last two (r, prstar) */
  int    mcache_next;
  int    mcache_valid[EOB_METRIC_CACHE_NSLOTS];
  double mcache_r[EOB_METRIC_CACHE_NSLOTS];
  double mcache_prstar[EOB_METRIC_CACHE_NSLOTS];
  double mcache_out[EOB_METRIC_CACHE_NSLOTS][EOB_METRIC_CACHE_NOUT];
  int    rcache_valid;                         /**< eob_metric_s_r_part, cached on r alone */
  double rcache_r, rcache_out[EOB_METRIC_CHEB_NFUNC];

  /* f_lm and metric Chebyshev tables (setup by eob_wav_flm_tab and eob_metric_s_r_part at first call) */
  ChebTable flmt;
  ChebTable metrict;
  ChebTable tailt;

  /* stuff for ODE solver */
  double y[EOB_EVOLVE_NVARS];   /**< rhs storage */
  double dy[EOB_EVOLVE_NVARS];  /**< rhs storage */
  double y0[EOB_ID_NVARS];      /**< ID storage */
  double dt, t_stop, ti;        /**< timestep, stopping time, current time */
  int ode_timestep;             /**< ODE timestep type */
  bool ode_stop, ode_stop_MOmgpeak, ode_stop_radius;  /**< flag to stop ode, stop after Omgpeak, stop after radius */

  /* r.h.s. quantities per step for the wvf, allocated only with the cache (Dali + NQC) */
  double *wavc[EOB_WAVC_NVARS];

  /* arrays */
  int size;
  double *time;                        /**< time array */
  double *data[EOB_DYNAMICS_NVARS];    /**< dynamics data array */

  DynamicsSpin *spins;  /**< Ptr to reference spin dynamics, do not allocate mem to this one */

  
} Dynamics;

/** Merger-ringdown model, set in eob_set_params from ringdown_model */
typedef struct tagRDdata
{
  int model;                 /**< RINGDOWN_*, with "auto" resolved from the binary */
  int peak22_ok[KMAX];       /**< modes it can attach at the (2,2) peak, allowed in knqcpeak22 */
  int postpeak_ok[KMAX];     /**< modes whose NQC values can be read off the template, allowed in kpostpeak */
  int d2A_ok[KMAX];          /**< modes with a fit of d2A at the (2,2) peak; the others are constrained without it, a5 = 0 */
  double dt_peak22[KMAX];    /**< template start minus tmrg22, for the modes in knqcpeak22 */
  int kbase[KMAX];           /**< base mode (l-1,m) of the modes with a spheroidal template at the (2,2) peak, -1 otherwise */
  double dt_nqc;             /**< NQC point (= attachment) minus template start, for the modes not in knqcpeak22 */
  /** template coefficients of every mode; coefs_peak22 overwrites the modes in knqcpeak22 */
  void (*coefs)(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
  /** NQC targets of every mode at its NQC time; targets_peak22 overwrites the modes in knqcpeak22,
      the template values the modes in kpostpeak */
  void (*targets)(Dynamics *dyn, double *A, double *dA, double *d2A, double *omg, double *domg);
  /** NQC targets of the modes in knqcpeak22, at their NQC time */
  void (*targets_peak22)(Dynamics *dyn, double *A, double *dA, double *d2A, double *omg, double *domg);
  /** template coefficients of the modes in knqcpeak22 */
  void (*coefs_peak22)(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
  int knqcpeak22[KMAX], knqcpeak22_size;  /**< default knqcpeak22 of the model */
  int kpostpeak[KMAX], kpostpeak_size;    /**< default kpostpeak of the model */
  RingdownCoefs coef[KMAX];  /**< template coefficients, filled by eob_wav_ringdown_coefs */
  int nqc_set;               /**< the NQC targets below are set, by eob_set_nqc_point */
  double A_nqc[KMAX], dA_nqc[KMAX], d2A_nqc[KMAX], omg_nqc[KMAX], domg_nqc[KMAX]; /**< NQC targets of the run, RWZ-normalized, in M */
} RDdata;

extern RDdata *RD; /* defined in TEOBResumSPars.c */

/** Slow variables c_mu, App. A (E is not evolved) */
enum { ECCPA_C_PPHI, ECCPA_C_ALPHA, ECCPA_C_BETA, ECCPA_C_N };

/** Angles, App. A: Lambda = X + T(X), lambda = phi - V(X) */
enum { ECCPA_TH_LAMBDA_MEAN, ECCPA_TH_AZIMUTH, ECCPA_TH_N };

/** Stored components of an oscillating part; z from periastron */
enum { ECCPA_OSC_PPHI, ECCPA_OSC_Z_RE, ECCPA_OSC_Z_IM, ECCPA_OSC_TH, ECCPA_OSC_N = ECCPA_OSC_TH + ECCPA_TH_N };

/** PostAdDynamics.node[quantity][node] */
enum {
  ECCPA_NODE_R, ECCPA_NODE_PRSTAR, ECCPA_NODE_OMG, ECCPA_NODE_DTDX, ECCPA_NODE_SQRTAB,
  ECCPA_NODE_X, ECCPA_NODE_DRDX, ECCPA_NODE_WSTAR, ECCPA_NODE_DH_DPRS2,
  ECCPA_NODE_FR, ECCPA_NODE_FE,
  ECCPA_NODE_F,                 /**< + mu: rates F_mu */
  ECCPA_NODE_NVARS = ECCPA_NODE_F + ECCPA_C_N
};

/** PostAdDynamics.cons_orb[slot][]: constants of one conservative orbit */
enum {
  ECCPA_ORB_E, ECCPA_ORB_PPHI, ECCPA_ORB_R_C, ECCPA_ORB_R_A, ECCPA_ORB_E_GEO,
  ECCPA_ORB_R_CIRC, ECCPA_ORB_C_RA, ECCPA_ORB_HRR, ECCPA_ORB_HRRR, ECCPA_ORB_HR_PPHI,
  ECCPA_ORB_HR_M,              /**< H_r at periastron */
  ECCPA_ORB_FULL,              /**< slot filled by eob_eccpa_cons_orbit */
  ECCPA_ORB_GAP_OK,            /**< gap series in cons_gap[slot] */
  ECCPA_ORB_GAP0,              /**< gap series constant, gap(0) = 0 */
  ECCPA_ORB_NVARS
};

/** Orbit slots: ECCPA_ORB_CUR in use, ECCPA_ORB_AUX scratch */
enum { ECCPA_ORB_CUR, ECCPA_ORB_AUX, ECCPA_ORB_NSLOT };

/** Orbits of the map stencil PostAdDynamics.map_coefs_fd[] */
enum { ECCPA_MAPFD_00, ECCPA_MAPFD_PPHI_P, ECCPA_MAPFD_PPHI_M, ECCPA_MAPFD_RA2_P, ECCPA_MAPFD_RA2_M, ECCPA_MAPFD_CORNER, ECCPA_MAPFD_N };

/** PostAdDynamics.mean_node[][], from eob_eccpa_rates_higher */
enum {
  ECCPA_MEAN_NODE_LAM,                                /**< Lambdabar */
  ECCPA_MEAN_NODE_CTILDE2,                            /**< + mu: c~(2) */
  ECCPA_MEAN_NODE_THTILDE2 = ECCPA_MEAN_NODE_CTILDE2 + ECCPA_C_N, /**< + th: theta~(2) */
  ECCPA_MEAN_NODE_S3_C = ECCPA_MEAN_NODE_THTILDE2 + ECCPA_TH_N,   /**< + mu: S^(3) of c~(3) */
  ECCPA_MEAN_NODE_S3_TH = ECCPA_MEAN_NODE_S3_C + ECCPA_C_N,       /**< + th: S^(3) of theta~(3) */
  ECCPA_MEAN_NODE_NVARS = ECCPA_MEAN_NODE_S3_TH + ECCPA_TH_N
};

/** PostAdDynamics.data[][], evolution samples */
enum {
  ECCPA_EVO_E, ECCPA_EVO_PPHI, ECCPA_EVO_TH, ECCPA_EVO_OMEGA = ECCPA_EVO_TH + ECCPA_TH_N,
  ECCPA_EVO_E_GEO = ECCPA_EVO_OMEGA + ECCPA_TH_N, ECCPA_EVO_ADIAB,
  ECCPA_EVO_ALPHA, ECCPA_EVO_BETA, ECCPA_EVO_DALPHA_DPPHI, ECCPA_EVO_DBETA_DPPHI,
  ECCPA_EVO_FBAR_PPHI, ECCPA_EVO_FBAR_TH,
  ECCPA_EVO_RCIRC = ECCPA_EVO_FBAR_TH + ECCPA_TH_N,
  ECCPA_EVO_HRR, ECCPA_EVO_HRRR, ECCPA_EVO_RC, ECCPA_EVO_C_RA,
  ECCPA_EVO_NVARS
};

/** DEBUG export: columns of eccpa_secular.txt (time, then EVO_*) */
static const char* const eccpa_sec_var[] = {
  "pa_t",
  [1+ECCPA_EVO_E]              = "pa_E",             [1+ECCPA_EVO_PPHI]               = "pa_pphi",
  [1+ECCPA_EVO_TH+ECCPA_TH_LAMBDA_MEAN] = "pa_Lambda",     [1+ECCPA_EVO_TH+ECCPA_TH_AZIMUTH]      = "pa_lambda",
  [1+ECCPA_EVO_OMEGA+ECCPA_TH_LAMBDA_MEAN] = "pa_n",       [1+ECCPA_EVO_OMEGA+ECCPA_TH_AZIMUTH]   = "pa_omg",
  [1+ECCPA_EVO_E_GEO]          = "pa_e_geo",         [1+ECCPA_EVO_ADIAB]              = "pa_adiab",
  [1+ECCPA_EVO_ALPHA]          = "pa_alpha",         [1+ECCPA_EVO_BETA]               = "pa_beta",
  [1+ECCPA_EVO_DALPHA_DPPHI]           = "pa_dalpha_dpphi",  [1+ECCPA_EVO_DBETA_DPPHI]               = "pa_dbeta_dpphi",
  [1+ECCPA_EVO_FBAR_PPHI]      = "pa_jdot",          [1+ECCPA_EVO_FBAR_TH+ECCPA_TH_LAMBDA_MEAN] = "pa_gL",
  [1+ECCPA_EVO_FBAR_TH+ECCPA_TH_AZIMUTH] = "pa_gl",        [1+ECCPA_EVO_RCIRC]              = "pa_rcirc",
  [1+ECCPA_EVO_HRR]            = "pa_Hrr",           [1+ECCPA_EVO_HRRR]               = "pa_Hrrr",
  [1+ECCPA_EVO_RC]             = "pa_rc",            [1+ECCPA_EVO_C_RA]               = "pa_c_ra",
};
/** DEBUG export: columns of eccpa_phase.txt */
enum { ECCPA_FINE_PPHI, ECCPA_FINE_T, ECCPA_FINE_LAM_RAD, ECCPA_FINE_LAM_AZI, ECCPA_FINE_DT, ECCPA_FINE_DLAM_RAD, ECCPA_FINE_DLAM_AZI, ECCPA_FINE_NVARS };
static const char* const eccpa_fine_var[] = {
  [ECCPA_FINE_PPHI] = "pa_fine_pphi", [ECCPA_FINE_T] = "pa_fine_t", [ECCPA_FINE_LAM_RAD] = "pa_fine_Lambda",
  [ECCPA_FINE_LAM_AZI] = "pa_fine_lambda", [ECCPA_FINE_DT] = "pa_fine_dt_dpphi",
  [ECCPA_FINE_DLAM_RAD] = "pa_fine_dLambda_dpphi", [ECCPA_FINE_DLAM_AZI] = "pa_fine_dlambda_dpphi",
};
/** DEBUG export: columns of eccpa_nodes.txt (modes follow as re/im pairs) */
enum { ECCPA_EXP_X, ECCPA_EXP_LAM, ECCPA_EXP_V, ECCPA_EXP_DTDX, ECCPA_EXP_R, ECCPA_EXP_PRSTAR, ECCPA_EXP_OMG, ECCPA_EXP_PPHI, ECCPA_EXP_RA,
       ECCPA_EXP_RDOT, ECCPA_EXP_R2DOT, ECCPA_EXP_R3DOT, ECCPA_EXP_OMGDOT, ECCPA_EXP_OMG2DOT, ECCPA_EXP_PRSDOT,
       ECCPA_EXP_YJ, ECCPA_EXP_YZR, ECCPA_EXP_YZI, ECCPA_EXP_V1, ECCPA_EXP_W1, ECCPA_EXP_NVARS };
static const char* const eccpa_node_var[] = {
  [ECCPA_EXP_X]      = "pa_node_X",      [ECCPA_EXP_LAM]     = "pa_node_Lambda", [ECCPA_EXP_V]       = "pa_node_V",
  [ECCPA_EXP_DTDX]   = "pa_node_dtdX",   [ECCPA_EXP_R]       = "pa_node_r",      [ECCPA_EXP_PRSTAR]  = "pa_node_prstar",
  [ECCPA_EXP_OMG]    = "pa_node_Omg",    [ECCPA_EXP_PPHI]       = "pa_node_pphi",   [ECCPA_EXP_RA]      = "pa_node_ra",
  [ECCPA_EXP_RDOT]   = "pa_node_rdot",   [ECCPA_EXP_R2DOT]   = "pa_node_r2dot",  [ECCPA_EXP_R3DOT]   = "pa_node_r3dot",
  [ECCPA_EXP_OMGDOT] = "pa_node_Omgdot", [ECCPA_EXP_OMG2DOT] = "pa_node_Omg2dot", [ECCPA_EXP_PRSDOT] = "pa_node_prsdot",
  [ECCPA_EXP_YJ]     = "pa_node_YJ",     [ECCPA_EXP_YZR]     = "pa_node_Yzr",    [ECCPA_EXP_YZI]     = "pa_node_Yzi",
  [ECCPA_EXP_V1]     = "pa_node_v1",     [ECCPA_EXP_W1]      = "pa_node_w1",
};

/** Real Fourier series a[0] + sum_m a[m] cos(m x) + b[m] sin(m x), on midpoint grid */
typedef struct tagEccSeries
{
  int    nharm;                 /**< highest harmonic actually set */
  double a[ECCPA_HARMONICS_DIM];     /**< a[0] is mean */
  double b[ECCPA_HARMONICS_DIM];     /**< b[0] unused */
} EccSeries;

/** n, omega and kappa_m of maps M_theta (T, -V), Eq. (44) */
typedef struct tagEccMapCoefs
{
  double omega[ECCPA_TH_N];                /**< frequencies of angles: n = 2 pi/P_r, and (1 + k) n */
  double kappa[ECCPA_TH_N][2][ECCPA_HARMONICS_MAX+1];  /**< kappa_m of M_theta, [th][re/im][m], m = 1 .. M */
  int    nharm;                          /**< highest harmonic actually resolved */
} EccMapCoefs;

/** Fourier coefficients in chi of one component of an oscillating part, up to ECCPA_HARMONICS_MAX. */
typedef struct tagEccOscCoefs
{
  double a[ECCPA_HARMONICS_MAX+1];
  double b[ECCPA_HARMONICS_MAX+1];
  int    nharm;
} EccOscCoefs;

/** Everything one run of the eccentric PA stage computes */
typedef struct tagPostAdDynamics
{
  int    nmax;                       /**< node ceiling: ECCPA_NODES_MAX, lowered for the stage */

  /* conservative orbit: ECCPA_ORB_CUR in use, ECCPA_ORB_AUX scratch */
  double cons_orb[ECCPA_ORB_NSLOT][ECCPA_ORB_NVARS];
  EccSeries cons_gap[ECCPA_ORB_NSLOT];      /**< gap series of each orbit, built when first read */

  /* last point evaluated (eccpa_cons_state_at_chi) */
  double X, r, prstar, rdot, Omg, ddotr;
  double dt_dX;            /**< Jacobian dt/dX at point */
  double H, Heff, Heff_orb, Hr, sqrtAbyB, rc, drc, d2rc, A, dA;
  double drdX, Wstar, dH_dprs2;                              /**< dr/dX, prstar/(dr/dX), dH/d(prstar^2) */
  /* eob_eccpa_recon: time, phi, pphi of the point */
  double t_at, phi, pphi;
  /* (Lambda, X) of the last two reconstructed points, seeds of the anomaly solve */
  double rec_L1, rec_X1, rec_L2, rec_X2;
  int    rec_nseed;
  double Fr;                           /**< radial force; F_phi is F[ECCPA_C_PPHI] */
  double FE, F[ECCPA_C_N];                   /**< rates F_E, F_mu at this point */

  /* values on nodes, [ECCPA_NODE_*][j] */
  int    nnodes;
  double node[ECCPA_NODE_NVARS][ECCPA_NODES_DIM];

  /* frequencies of the orbit of the last eob_eccpa_rates */
  double    omega[ECCPA_TH_N], P_r;       /**< frequencies of angles (omega[ECCPA_TH_LAMBDA_MEAN] = n) */

  /* averaged rates (eob_eccpa_rates, eob_eccpa_rates_higher) */
  double FbarE;                        /**< first-order rate of E, for adiabaticity and first step */
  double Fbar[ECCPA_C_N];                    /**< averaged rates, first order plus Fbarcorr once corrected */
  double kappa_re[ECCPA_HARMONICS_MAX+1], kappa_im[ECCPA_HARMONICS_MAX+1];   /**< kappa_m of dt/dX on orbit of last eob_eccpa_rates */
  double Fbarcorr[ECCPA_C_N];                /**< orders beyond first */
  double Fbar2[ECCPA_C_N];                   /**< second order alone, for rate order 2 */
  double dc_dpphi[ECCPA_C_N];                /**< dc/dpphi = Fbar/Fbar[ECCPA_C_PPHI], RHS of the evolution */
  double Fbar2_th[ECCPA_TH_N];               /**< second-order rates of angles */
  double adiab;

  /* first-order oscillating parts on nodes (eob_eccpa_osc1) */
  double ctilde1[ECCPA_C_N][ECCPA_NODES_DIM]; /**< c~(1) */
  double thtilde1[ECCPA_TH_N][ECCPA_NODES_DIM]; /**< theta~(1) */
  double M_ctilde1[ECCPA_NODES_DIM];   /**< M_Lambda,mu c~(1)_mu */
  double F_th[ECCPA_TH_N][ECCPA_NODES_DIM];  /**< F_theta on nodes */
  double Fbar_th[ECCPA_TH_N];                /**< Fbar^(1) of angles */
  double domega_dpphi[ECCPA_TH_N], domega_dra2[ECCPA_TH_N]; /**< frequencies differentiated in pphi and in U */
  EccOscCoefs osc1_coef[ECCPA_OSC_N];        /**< Fourier coefficients of first-order parts */
  EccMapCoefs map_coefs;               /**< map coefficients of this orbit */
  EccMapCoefs map_coefs_ra2_nbr;            /**< same at U + map_coefs_ra2_step, for their derivative in U */
  double    map_coefs_ra2_step;
  int    osc1_nnodes;

  /* intermediate results of eob_eccpa_rates_higher */
  /* map stencil, MAPFD_* */
  EccMapCoefs map_coefs_fd[ECCPA_MAPFD_N];
  double    map_coefs_fd_h_pphi, map_coefs_fd_h_ra2, map_coefs_fd_ra2;   /**< its two steps, and U it is centred on */

  /* values on nodes of mean orbit, [MEAN_NODE_*][j] */
  double mean_node[ECCPA_MEAN_NODE_NVARS][ECCPA_NODES_DIM];

  /* checkpoints and corrections (eob_eccpa_corr_build) */
  int    ckpt_n;
  double ckpt_pphi[ECCPA_CKPT_MAX], corr2_rel_pphi[ECCPA_CKPT_MAX];
  double corr2_zr[ECCPA_CKPT_MAX], corr2_zi[ECCPA_CKPT_MAX];
  double corr2_relth[ECCPA_TH_N][ECCPA_CKPT_MAX];   /**< Fbar2_th/omega_th */
  /* second-order oscillating parts, [OSC_*][cos/sin][harmonic][k] */
  double corr2_osc_coef[ECCPA_OSC_N][2][ECCPA_HARMONICS_MAX+1][ECCPA_CKPT_MAX];
  /* third order; corr3_n = 0 if it could not be built */
  int    corr3_n;
  double corr3_osc_coef[ECCPA_OSC_N][2][ECCPA_HARMONICS_MAX+1][ECCPA_CKPT_MAX];
  double corr3_src_c[ECCPA_C_N][ECCPA_CKPT_MAX][ECCPA_NODES_DIM], corr3_src_th[ECCPA_TH_N][ECCPA_CKPT_MAX][ECCPA_NODES_DIM];
  double corr3_X[ECCPA_CKPT_MAX][ECCPA_NODES_DIM], corr3_dtdX[ECCPA_CKPT_MAX][ECCPA_NODES_DIM];
  double corr3_Lam[ECCPA_CKPT_MAX][ECCPA_NODES_DIM];
  int    corr3_nnodes[ECCPA_CKPT_MAX], corr3_isample[ECCPA_CKPT_MAX];
  double corr3_Fbar1_pphi[ECCPA_CKPT_MAX], corr3_Pr[ECCPA_CKPT_MAX];
  double corr3_domega_dpphi[ECCPA_TH_N][ECCPA_CKPT_MAX], corr3_domega_dra2[ECCPA_TH_N][ECCPA_CKPT_MAX];
  int    s3_ok;                       /**< eob_eccpa_rates_higher computed them */
  /* osculating initial state, to redo map at third order (ic_valid 1, then 2) */
  int    ic_valid;
  double ic_pphi0, ic_r_a, ic_X0, ic_phi0, ic_th_off[ECCPA_TH_N];

  /* evolution samples */
  int     size;                                          /**< capacity of arrays below */
  int     n_samples;
  double *evo_block;                                     /**< one allocation behind time, data and evo_* tables */
  double  rmin_last;                                     /**< r_c - r_a of last sample eccpa_store_sample stored, for rmin stop */
  double *time;
  double *data[ECCPA_EVO_NVARS];
  /* first-order oscillating parts at each sample, [OSC_*][cos/sin][harmonic][sample] */
  double *evo_osc1_coef[ECCPA_OSC_N][2][ECCPA_HARMONICS_MAX+1];
  double *evo_kappa[ECCPA_TH_N][2][ECCPA_HARMONICS_MAX+1];     /**< kappa_m of M_theta, [th][re/im][m][sample] */
  double *evo_kappa_dra2[ECCPA_TH_N][2][ECCPA_HARMONICS_MAX+1];  /**< their derivatives in U */
  int    *evo_nharm;
  /* fine grid of phases (eob_eccpa_phases) */
  int     fine_n;
  double *fine_arrays;
  double *fine_pphi, *fine_t, *fine_th[ECCPA_TH_N], *fine_dt_dpphi, *fine_dth_dpphi[ECCPA_TH_N];
} PostAdDynamics;

/** Parameters of the turning-point search, H(r, 0, pphi) - E */
typedef struct tagEccTpPar { double pphi, E; Dynamics *dyn; } EccTpPar;

/** Parameters of the eccentric PA evolution RHS */
typedef struct tagEccEvoPar
{
  Dynamics  *dyn;
  PostAdDynamics *pa;
  double     pphi0;     /**< evolution variable u = pphi(0) - pphi, which increases */
  const PostAdDynamics *corr; /**< holds checkpoint corrections; NULL in first pass */
  /* rates of the last accepted evaluation */
  double last_FbarE, last_Fbar_pphi, last_dc_dpphi[ECCPA_C_N];   /* last_dc_dpphi[ECCPA_C_PPHI] is not set */
  double last_omega[ECCPA_TH_N], last_adiab;
  int    last_N;
  /* last evaluation, which GSL requests again as next step's start */
  double last_u, last_y[2], last_dy[2];
  int    last_ok;
} EccEvoPar;

/** Parameter data type */
typedef struct tagEOBParameters
{

/* binary parameters */
  
  /**@{*/
  /** Mass parameters */
  double M, nu, q, X1, X2;                            
  /**@}*/ 

  /**@{*/
  /** Spin parameters */
  double chi1, chi2, S1,S2, S,Sstar, a1, a2, aK, aK2;
  double chi1x,chi1y,chi1z;     /* Spin components (body 1) */                   
  double chi2x,chi2y,chi2z;     /* Spin components (body 2) */       
  /**@}*/ 

  /**@{*/
  /** Tidal parameters */
  double C_Q1, C_Q2, C_Oct1, C_Oct2, C_Hex1, C_Hex2;                            /* Spin-induced multipoles*/
  double LambdaAl2,LambdaAl3,LambdaAl4,LambdaAl5,LambdaAl6,LambdaAl7,LambdaAl8; /* Multipolar electric adiabatic tidal parameters (body 1)*/
  double LambdaBl2,LambdaBl3,LambdaBl4,LambdaBl5,LambdaBl6,LambdaBl7,LambdaBl8; /* Multipolar electric adiabatic tidal parameters (body 2)*/
  double SigmaAl2,SigmaBl2;                                                     /* ell = 2 magnetic adiabatic tidal parameters*/
  double kapA2,kapA3,kapA4,kapA5,kapA6,kapA7,kapA8;                             /* EOB Multipolar electric adiabatic tidal parameters (body 1)*/
  double kapB2,kapB3,kapB4,kapB5,kapB6,kapB7,kapB8;                             /* EOB Multipolar electric adiabatic tidal parameters (body 2)*/
  double kapT2,kapT3,kapT4,kapT5,kapT6,kapT7,kapT8;                             /* EOB Multipolar electric effective adiabatic tidal parameters */
  double japA2,japA3,japA4, japB2,japB3,japB4, japT2,japT3,japT4;               /* EOB Multipolar magnetic adiabatic tidal parameters */
  double khatA2,khatB2;                                                         //FIXME: redundant, =0.5*kapB2,  should be removed and defined locally
  double bar_alph2_1, bar_alph2_2, bar_alph3_1, bar_alph3_2, bar_alph2j_1;      /* Tidal parameters combinations entering the EOB A potential*/
  double rLR_tidal, pGSF_tidal;                                                 /* Tidal light ring and GSF exponent */
  double bomgfA[6], bomgfB[6];                                                  /* f-mode frequencies star A,B (ell=2,3,4; indexes 0,1 not used) */
  /**@}*/

  /**@{*/
  /** NR-informed conservative variables */
  double a6c, cN3LO;         
  /** Deviations from NR-fitted parameters */
  double delta_a6c, delta_cN3LO;
  /**@}*/ 

  /** User-input peak quantities */
  double *Alm_mrg,     *omglm_mrg;
  int    *Alm_mrg_k,   *omglm_mrg_k;
  int     Alm_mrg_size, omglm_mrg_size;

  /** User-input NQC-time quantities */
  double *Alm_nqc,     *dAlm_nqc,     *d2Alm_nqc;
  int    *Alm_nqc_k,   *dAlm_nqc_k,   *d2Alm_nqc_k;
  int     Alm_nqc_size, dAlm_nqc_size, d2Alm_nqc_size;

  double *omglm_nqc,     *domglm_nqc,     *d2omglm_nqc;
  int    *omglm_nqc_k,   *domglm_nqc_k,   *d2omglm_nqc_k;
  int     omglm_nqc_size, domglm_nqc_size, d2omglm_nqc_size;

  /** User-input ringdown template coefficients */
  double *c3A_lm,     *c3phi_lm,     *c4phi_lm;
  int    *c3A_lm_k,   *c3phi_lm_k,   *c4phi_lm_k;
  int     c3A_lm_size, c3phi_lm_size, c4phi_lm_size;

  /** Peak-time delay w.r.t. 22 mode */
  double *deltat_lm;
  int    *deltat_lm_k;
  int     deltat_lm_size;

  double r0;                    /**< Initial radial separation */
  double initial_frequency;     /**< initial frequency */
  double f0;                    /**< initial frequency in geom units */
  double distance;              /**< distance */
  double inclination;           /**< inclination */
  double polarization;          /**< polarization */
  double coalescence_angle;     /**< coalescence angle */
  double rLR;                   /**< Location of the light ring */ 
  double rLSO;                  /**< Location of the LSO */
  int compute_LR;               /**< Flag to compute the LR */
  int compute_LSO;              /**< Flag to compute the LSO */
  double compute_LR_guess;      /**< Guess for the LR */
  double compute_LSO_guess;     /**< Guess for the LSO */
  double ecc, anomaly, r_hyp, H_hyp, j_hyp;
  int prs_sign_hyp;             /**< Sign of the radial momentum for hyp-like ICs */
  int ecc_freq, ecc_ics;
  double alpha_sigmoid_NQC, delta_t0_sigmoid_NQC;
  double alpha_sigmoid_Newt, delta_t0_sigmoid_Newt;
  int sigmoid_time;                                   /**< INDEX FOR # {Omg_peak, separatrix} */
  int A_pot, D_pot, Q_pot;
  int compute_ringdown;
  
  /* options/settings */
  int binary;                                           /**< binary type (BBH, BNS, BHNS) */
  int model;                                            /**< model (Dalì, Giotto) */
  int centrifugal_radius;                               /**< NEW, INDEX FOR # {LO, NLO, NNLO, NNLOS4, NOSPIN, NOTIDES} */
  int use_flm;                                          /**< NEW, INDEX FOR  # "SSLO", "SSNLO", "SSNNLO", "HM" */
  int use_flm_nc;                                       /**< NEW, INDEX FOR  # "l2m2", "impqc" */
  int flux_nc_order;                                    /**< NEW, INDEX FOR  # "0PN", "1PN", "1.5PN", "2PN", "2.5PN", "3PN" */
  int use_f22_nc_pade;                                  /**< NEW, Flag for Padé resummation of f22_nc */
  int use_f22_nc_odd_prs;                               /**< Flag for the terms of f22_nc odd in prstar (2.5PN, 3PN) */
  int use_hlm_nc;                                       /**< NEW, INDEX FOR  # "no", "impqc" */
  int use_dlm_nc;                                       /**< NEW, INDEX FOR  # "no", "impqc" */
  int use_dlm_nc_pade;                                  /**< NEW, Flag for pade approximation of d22_nc */
  int use_dlm_nc_order;                                 /**< NEW, INDEX FOR  # "1PN", "1.5PN", "2PN", "2PN_notail" */
  int use_h22_nc_complex;                               /**< NEW, Flag for complex resummed h22_nc */
  int use_Fr;                                           /**< NEW, INDEX FOR  # "no", "ecc", "BD", "next", "full" */
  int use_Fr_order;                                     /**< NEW, INDEX FOR  # "0PN", "1PN", "1.5PN", "2PN", "2.5PN", "3PN" */
  int use_Fr_pade;                                      /**< NEW, Flag for resummed Fr */
  int use_tidal, use_spins, use_tidal_gravitomagnetic;  /**< Flag for tides, spins and gravito-magnetic tides */
  int use_geometric_units;                              /**< Flag for geometric vs SI units */
  int use_speedytail;                                   /**< Flag for fast computation of tail (speedytail) */
  int use_lambda234_fits;                               /**< Flag for fits Lambda_ell(Lambda2) */
  int use_tidal_fmode_model;                            /**< Flag for f-mode tidal model */
  int use_a6c_fits;                                     /**< Flag for fits a6c */
  int use_cN3LO_fits;                                   /**< Flag for fits cN3LO */
  
  double dt_merger_interp;                              /**< timestep for merger interpolation */ 
  double dt_interp;                                     /**< timestep for interpolation */
  double srate_interp;                                  /**< sampling rate for interpolation */
  int interp_uniform_grid;                              /**< Flag for uniform grid interpolation (yes/no) */

  int omg_peak_poly_fit;                                /**< Flag for omgorb peak determination via polynomial fit */
  int omg_peak_poly_deg, omg_peak_fit_npts;             /**< Degree of polynomial fit and number of points (on either side of initial estimate) */

  int *use_mode_lm, use_mode_lm_size;                   /**< Co-precessing modes array and size of co-precessing modes array*/
  int *use_mode_lm_inertial, use_mode_lm_inertial_size; /**< Inertial modes assay and size of Inertial modes assay*/
  int *use_mode_lm_nqc, use_mode_lm_nqc_size;           /**< multipoles to attach NQCs */
  int *kpostpeak, kpostpeak_size;                       /**< multipoles where NQCs are extracted at t_peak_lm + 2 from the RD template */
  int *knqcpeak22, knqcpeak22_size;                     /**< multipoles where NQCs are extracted at t_peak_22  from global fits */
  int kpostpeak_user, knqcpeak22_user;                  /**< kpostpeak, knqcpeak22 set by the user, not by the ringdown model */
  int ringdown_model;                                   /**< merger-ringdown model, RINGDOWN_* */

  int size;                                             /**< size of arrays */
  int ode_timestep;                                     /**< ODE timestep type */
  int ode_stepper;                                      /**< ODE stepper (GSL odeiv2 step type) */
  double ode_stepper_hmax;                              /**< max ODE step, <= 0 for none */
  int use_metric_cache;                                 /**< cache eob_metric_s */
  int use_flm_cheb;                                     /**< use the Chebyshev table for the f_lm */
  int use_metric_cheb;                                  /**< use the Chebyshev table for the r-only part of the metric */
  double srate;                                         /**< sampling rate */
  double dt;                                            /**< timestep */
  double ode_abstol;                                    /**< ODE solver absolute tolerance */
  double ode_reltol;                                    /**< ODE solver relative tolerance */
  double spin_ode_abstol;                               /**< Spin dynamics ODE solver absolute tolerance */
  double spin_ode_reltol;                               /**< Spin dynamics ODE solver relative tolerance */
  double ode_tmax;                                      /**< ODE solver max time */
  int ode_stop_afterNdt;                                /**< Number of steps to take after peal of omega */
  int ode_stop_after_peak;                              /**< Flag to check if solver is after the peak (yes/no) */
  int ode_stop;                                         /**< Flag to stop ODE solver (yes/no) */
  int ode_stop_MOmgpeak;                                /**< Flag to stop ODE solver after MOmg peak (yes/no) */
  double ode_stop_radius;                               /**< Radius to stop ODE solver,note: this is *different* in meaning from dyn->ode_stop_radius! */
  int ode_max_iter;                                     /**< Maximum number of iterations for ODE solver */

  /* post-adiabatic */
  int postadiabatic_dynamics;                           /**< Flag to switch on/off post-adiabatic dynamics */
  int postadiabatic_dynamics_stop;                      /**< Flag to stop post-adiabatic dynamics */
  int postadiabatic_dynamics_N;                         /**< Number of PA iterations to take (default=8)*/
  int postadiabatic_dynamics_size;                      /**< Size of PA arrays */
  double postadiabatic_dynamics_dr;                     /**< Radial step for PA */
  double postadiabatic_dynamics_rmin;                   /**< Minimum radius to reach for PA (default=14)*/
  /* Eccentric post-adiabatic stage (TEOBResumSPostAdiabEcc.c) */
  int postadiabatic_dynamics_ecc;                       /**< Switch on eccentric PA stage */
  int postadiabatic_dynamics_ecc_level;                 /**< ECCPA_LEVEL_LO, _NLO, _NNLO or _NNLOP */
  int postadiabatic_dynamics_ecc_map_order;             /**< override of map order, 0..3; -1 = from level */
  int postadiabatic_dynamics_ecc_rate_order;            /**< override of constants' rate order, 1..3; -1 = from level */
  int postadiabatic_dynamics_ecc_phase_order;           /**< override of phase-rate order, 0..2; -1 = from level */
  /* resolved by eob_set_params, read by stage */
  int postadiabatic_dynamics_ecc_map;                   /**< derived: map order actually applied */
  int postadiabatic_dynamics_ecc_rate;                  /**< derived: constants' rate order actually applied */
  int postadiabatic_dynamics_ecc_phase;                 /**< derived: phase-rate order actually applied */
  int postadiabatic_dynamics_ecc_osc_order;             /**< derived: order of oscillating parts stage builds, max of three */
  int postadiabatic_dynamics_ecc_stop;                  /**< end run AT handoff: no ODE after it */
  int postadiabatic_dynamics_ecc_nper;                  /**< Reconstructed samples per orbital period; 0 emits only from handoff */
  int postadiabatic_dynamics_ecc_interp_freqs;          /**< debug only, leave at 1: phases read n and omega off evolution samples; 0 solves orbit at every point of phase grid, slow reference */
  int postadiabatic_dynamics_ecc_export;                /**< DEBUG builds only: write stage's evolution and phase grid to output_dir */
  int postadiabatic_dynamics_ecc_export_nodes;          /**< DEBUG, with export: nodes per orbit at which multipoles of mean orbit are written; 0 = none */
  double postadiabatic_dynamics_ecc_export_window;      /**< DEBUG, with export: rebuild inspiral only over this many SPA widths of (2,2) carrier before handoff; 0 = all of it */
  double postadiabatic_dynamics_ecc_adiab;              /**< Handoff threshold on adiabaticity |FbarE| P_r/|E_bind| */
  double postadiabatic_dynamics_ecc_rmin;               /**< Handoff if periapsis falls below this */

  /* spin dynamics */
  int spin_dyn_size;                                    /**< Size of spin dynamics arrays */
  double spin_odes_omg_stop, spin_odes_t_stop;          /**< Stopping frequency and time for spin dynamics */
  double spin_odes_dt;                                  /**< Timestep for spin dynamics */
  int spin_interp_domain;                               /**< Domain for spin dynamics interpolation (time/frequency) */
  int project_spins;                                    /**< Flag to project spins during EOB dynamics (yes/no) */
  int ringdown_eulerangles;                             /**< Flag to choose which beyond-merger euler angles extension to employ */
  int spin_flx;                                         /**< Flag to choose which Omegadot for spin dynamics */

  int backwards;                                        /**< Flag to switch on/off backwards dynamics */ 

  /* final state */
  double Mbhf;       /**< Final BH mass */
  double abhf;       /**< Final BH spin */
  int use_prec_abhf; /**< Flag to use precessing remnant spin */

  /* Deviations from final BH mass, spin */
  double delta_Mbhf, delta_abhf;

  /* Deviations from fits of QNM frequencies */
  double *delta_alphalm0, *delta_omglm0, *delta_taulm0;
  int    *delta_alphalm0_k, delta_alphalm0_size;
  int    *delta_taulm0_k,   delta_taulm0_size;
  int    *delta_omglm0_k,   delta_omglm0_size;

  /* Deviations from merger amplitude, frequency */
  double *delta_Alm_mrg, *delta_omglm_mrg;
  int    *delta_Alm_mrg_k, delta_Alm_mrg_size;
  int    *delta_omglm_mrg_k, delta_omglm_mrg_size;

  /* waveform */
  int ringdown_extend_array; /**< Extend ringdown array */

  /**@{*/
  /** NQC variables and options*/
  int nqc, nqc_coefs_flx, nqc_coefs_hlm; // NEW, INDEXES
  int nqc_npars; // Number of parameters for NQC fits, for both amplitude and phase
  char nqc_coefs_flx_file[STRLEN], nqc_coefs_hlm_file[STRLEN];
  double d_delta_t_nqc;
  /**@}*/

  /* Deviations from NQC point quantities */
  double *delta_Alm_nqc, *delta_dAlm_nqc, *delta_Omglm_nqc, *delta_dOmglm_nqc;
  int    *delta_Alm_nqc_k, *delta_dAlm_nqc_k, *delta_Omglm_nqc_k, *delta_dOmglm_nqc_k;
  int    delta_Alm_nqc_size, delta_dAlm_nqc_size, delta_Omglm_nqc_size, delta_dOmglm_nqc_size;

  /**@{*/
  /** output options*/
  char output_dir[STRLEN];
  int output_hpc, output_multipoles, output_dynamics, output_nqc, output_nqc_coefs, output_ringdown;
  int *output_lm, output_lm_size; 
  /**@}*/

  /* msc */
  int lal_tetrad_conventions;/**< Use the LALSimulation Tetrad convention */
  int openmp_threads;        /**< Number of OpenMP threads */
  int openmp_timeron;        /**< Flag to switch on/off OpenMP timers */
  int firstcall[NFIRSTCALL]; /**< Flag to check if first call to functions */
  int errors_to_warnings;    /**< Flag to change some errors to warnings */

  int domain;                /**< Time or frequency domain */
  double tc;                 /**< Coalescence time */
  double t_pa_handoff;       /**< Output: dynamics time at which ODE took over from eccentric PA stage, 0 if it did not run */
  int    pa_tab3_n;          /**< Output: checkpoints of its third-order map; 0 = map was read at second order */
  int time_shift_FD;         /**< Time shift FD waveform to have merger at t=0 */
  int time_shift_TD;         /**< Time shift TD waveform to have merger at t=0 */
  double df;                 /**< Frequency step */
  int interp_freqs;          /**< Flag to interpolate on a user-given frequency array */
  double *freqs;             /**< Frequency array */
  int freqs_size;            /**< Size of frequency array */
} EOBParameters;

extern EOBParameters *EOBPars; /* defined in TEOBResumSPars.c */ 

/* Function protoypes grouped based on file */

/* TEOBResumS.c */
int EOBRun(Waveform **hpc, WaveformFD **hfpc, 
	   Waveform_lm **hmodes, WaveformFD_lm **hfmodes, Dynamics **dynf,
	   Waveform_lm **hT_modes, Waveform_lm **hTneg_modes, Waveform_lm **hT0_modes,
     WaveformFD_lm **hfTmodes,
	   int default_choice, int firstcall);

/* TEOBResumSPars.c */
int eob_set_params(int default_choice, int firstcall);
void EOBParameters_alloc (EOBParameters **eobp);
void EOBParameters_free (EOBParameters *eobp);
void EOBParameters_defaults (int binary, int orbit, EOBParameters *eobp);
void EOBParameters_parse_file(char *fname, EOBParameters *eobp);
int EOBParameters_parse_commandline(EOBParameters *eobp, int argc, char **argv);
void EOBParameters_set_key_val(EOBParameters *eobp, char *key, char *val);
void EOBParameters_tofile(EOBParameters *eobp,char *fname);

/* TEOBResumSUtils.c */
double q_to_nu(const double q);
double nu_to_X1(const double nu);
double tidal_kappa_of_Lambda(double q, double XA, double XB, double LamA, double LamB, int ell, double *kapA, double *kapB);
void set_spin_vars(double X1, double X2, double chi1, double chi2, double *S1, double *S2, double *a1, double *a2, double *aK, double *aK2, double *S, double *Sstar);
double Eulerlog(const double x,const int m);
double Pade02(double x, double *a);
double Pade21(double x, double *a);
double Pade12(double x, double *a);
double Pade32(double x, double *a);
double Pade22(double x, double *a);
double Pade23(double x, double *a);
double Pade51(double x, double *a);
double Pade42(double x, double *a);
double Pade33(double x, double *a);
double Pade15(double x, double *a);
double Pade62(double x, double *a);
void Pade33_forGSF(double coeffs[6], double Dcoeffs[6], double D2coeffs[6], double u, double *P, double *DP, double *D2P);
void Pade76v1_forGSF(double coeffs[4], double Dcoeffs[2], double D2coeffs[2], double u, double *P, double *DP, double *D2P);
void Pade76v2_forGSF(double coeffs[5], double Dcoeffs[3], double D2coeffs[3], double u, double *P, double *DP, double *D2P);
double Taylorseries(double x, double *a, int N);
void overwrite_mode_array(double *v, double *u, int *k, int size);
void vect_dot(double ax, double ay, double az, double bx, double by, double bz, double *s);
void vect_dot3(double *a, double *b, double *s);
void vect_cross(double ax, double ay, double az, double bx, double by, double bz, double *cx, double *cy, double *cz);
void vect_cross3(double *a, double *b, double *c);
void vect_rotate(int axis, double angle, double *vx_p, double *vy_p, double *vz_p);
void vect_rotate3(int axis, double angle, double *v);
double interp_spline_pt(double *t, double *y, int n, double ti);
void interp_spline(double *t, double *y, int n, double *ti, int ni, double *yi);
void interp_spline_checklim(double *t, double *y, int n, double *ti, int ni, double *yi);
void interp_spline_omp(double *t, double *y, int n, double *ti, int ni, double *yi);
int find_point_bisection(double x, int n, double *xp, int o);
double baryc_f(double xx, int n, double *f, double *x);
void baryc_weights(int n, double *x, double *omega);
double baryc_f_weights(double xx, int n, double *f, double *x, double *omega);
double interp1d (const int order, double xx, int nx, double *f, double *x);
double find_max (const int n, double dx, double x0, double *f, double *fmax);
double find_max_grid (double *x, double *f);
int find_last_peak_index(const double *f, int n);
double find_max_grid_poly_fit (double *x, double *f, int deg, int n_grid);
int cheb_table_eval(ChebTable *tab, double v, void (*f)(double, void *, double *), void *ctx, double *out);
int D0(double *f, double dx, int n, double *df);
int D2(double *f, double dx, int n, double *d2f);
int D0_x(double *f, double *x, int n, double *df);
int D0_x_4(double *f, double *x, int n, double *df);
double d4(double *x, double *y, int i);
double l_deriv(double *x,int i,int j);
double cumtrapz(double *f, double *x, const int n, double *sum);
double cumint3(double *f, double *x, const int n, double *sum);
void unwrap(double *p, const int size);
void unwrap_HM(double *p, const int size);
void unwrap_euler(double *p, const int size);
void unwrap_proxy(double *p, double *r, const int size, const int shift0);
void rmap (double *re, double *im, double *p, double *a, const int mode);
void rmap_twist (double *re, double *im, double *p, double *a, const int mode);
void set_multipolar_idx_mask_old(int *kmask, int n);
void set_multipolar_idx_mask(int *kmask, int n, const int *idx, int m, int on);
long int get_uniform_size(const double tf, const double t0, const double dt);
int intersect_int (int *a, int size_a, int *b, int size_b, int *result);
void lal_tetrad_conventions(Waveform *hpc);
void Waveform_alloc (Waveform **wav, const int size, const char *name);
void Waveform_push (Waveform **wav, int size);
void Waveform_rmap (Waveform *h, const int mode, const int unw);
void Waveform_interp (Waveform *h, const int size, const double t0, const double dt, const char *name);                                                        
void Waveform_interp_ap (Waveform *h, const int size, const double t0, const double dt, const char *name);
void Waveform_output (Waveform *wav);
void Waveform_free (Waveform *wav);
void Waveform_lm_alloc (Waveform_lm **wav, int size, const char *name, int *use_mode_lm, int use_mode_lm_size);
void Waveform_lm_push (Waveform_lm **wav, int size);
void Waveform_lm_output (Waveform_lm *wav);
void Waveform_lm_output_reim (Waveform_lm *wav);
void Waveform_lm_free (Waveform_lm *wav);
void Waveform_lm_interp (Waveform_lm *hlm, const int size, const double t0, const double dt, const char *name);
/* void Waveform_lm_alloc_interp (Waveform_lm *hlm, Waveform_lm **hlm_new, const int size, const double t0, const double dt, const char *name); */
void Waveform_lm_extract (Waveform_lm *hlma, const double to, const double tn, Waveform_lm **hlmb, const char *name);
void Waveform_lm_join (Waveform_lm *hlma, Waveform_lm *hlmb, double to); 
void WaveformFD_alloc (WaveformFD **wav, const int size, const char *name);
void WaveformFD_push (WaveformFD **wav, int size);
void WaveformFD_interp_ap (WaveformFD *h, const int size, const double f0, const double df, const char *name);
void WaveformFD_output (WaveformFD *wav);
void WaveformFD_free (WaveformFD *wav);
void WaveformFD_lm_alloc (WaveformFD_lm **wav, int size, const char *name);
void WaveformFD_lm_push (WaveformFD_lm **wav, int size);
void WaveformFD_lm_output (WaveformFD_lm *wav);
void WaveformFD_lm_output_reim (WaveformFD_lm *wav);
void WaveformFD_lm_free (WaveformFD_lm *wav);
void WaveformFD_lm_interp_ap (WaveformFD_lm *hlm, const int size, const double f0, const double df, const char *name);
void WaveformFD_lm_interp_ap_freqs (WaveformFD_lm *hlm, const char *name);
void Waveform_lm_t_alloc (Waveform_lm_t **wav);
void Waveform_lm_t_free (Waveform_lm_t *wav);
void Dynamics_alloc (Dynamics **dyn, int size, const char *name);
void Dynamics_push (Dynamics **dyn, int size);
void Dynamics_output (Dynamics *dyn);
void Dynamics_free (Dynamics *dyn);
void Dynamics_interp (Dynamics *dyn, const int size, const double t0, const double dt, const char *name);
void Dynamics_extract (Dynamics *dyna, const double to, const double tn, Dynamics **dynb, const char *name);
void Dynamics_join (Dynamics *dyna, Dynamics *dynb, double to);
void DynamicsSpin_alloc (DynamicsSpin **dyn, int size);
void DynamicsSpin_push (DynamicsSpin **dyn, int size);
void DynamicsSpin_free (DynamicsSpin *dyn);
void DynamicsSpin_output (DynamicsSpin *dyn);
void DynamicsSpin_join (DynamicsSpin *dyn, DynamicsSpin *dynb, double to);
void Dynamics_set_params (Dynamics *dyn);
int NQCdata_alloc (NQCdata **nqc);
void NQCdata_free (NQCdata *nqc);
int NQCbasis_alloc (NQCbasis *b, int *kmask, int size, int n36, int nder);
void NQCbasis_free (NQCbasis *b);
double time_units_factor(double M);
double time_units_conversion(double M, double t);
double radius0(double M, double fHz);
int system_mkdir(const char *name);
int is_blank(const char *line);
void remove_white_spaces(char *str);
void remove_comments(char *line, const char *delimiters);
char *trim(char *str);
int getkv(char *line, char **key, char **val);
int is_string(const char *str);
char *string_trim(char *str);
double herm_cubic (double th, double h, double ya, double dya, double yb, double dyb);
void   eob_ecc_series_fit  (const double *vals, int nnodes, EccSeries *series);
double eob_ecc_series_eval (const EccSeries *series, double xs);
void   eob_ecc_series_prim (const EccSeries *series, EccSeries *out);
int par_get_i (char *val);
int par_get_b (char *val);
double par_get_d (char *val);
int par_get_s (char * dest, char *src);
int noentries(const char *string);
int str2iarray(const char *string, int **a);
int str2darray(const char *string, double **a);
void print_date_time();
double return_one();
double return_zero();
void errorexit(char *file, int line, const char *s);
#define errorexit(s) errorexit(__FILE__, __LINE__, (s))
void errorexits(char *file, int line, const char *s, const char *t);
#define errorexits(s,t) errorexits(__FILE__, __LINE__, (s), (t))

/* TEOBResumSFits.c */
double eob_a6c_fit(double nu);
double eob_a6c_fit_HM(double nu);
double eob_a6c_fit_HM_2023(double nu);
double eob_a6c_fit_ecc(double nu);
double eob_a6c_fit_next(double nu);
double eob_a6c_fit_ecc_P33_4PNh22(double nu);
double eob_a6c_fit_ecc_P33_newlogs(double nu);
double eob_a6c_fit_ecc_P33_impqc(double nu);
double eob_c3_fit_global(double nu, double a1, double a2);
double eob_c3_fit_HM(double nu, double a1, double a2);
double eob_c3_fit_HM_2023(double nu, double a1, double a2);
double eob_c3_fit_ecc(double nu, double a1, double a2);
double eob_c3_fit_ecc_P33_4PNh22(double nu, double a1, double a2);
double eob_c3_fit_ecc_P33_newlogs(double nu, double a1, double a2);
double eob_c3_fit_ecc_P33_impqc(double nu, double a1, double a2);
double eob_mrg_momg(double nu, double X1, double X2, double chi1, double chi2);
void eob_nqc_point(Dynamics *dyn, double *A_tmp, double *dA_tmp, double *omg_tmp, double *domg_tmp);
void eob_nqc_point_HM(Dynamics *dyn, double *A_tmp, double *dA_tmp, double *d2A_tmp, double *omg_tmp, double *domg_tmp);
void eob_nqc_point_HM_peak22_Pompili23(Dynamics *dyn, double *A_tmp, double *dA_tmp, double *d2A_tmp, double *omg_tmp, double *domg_tmp);
void eob_nqc_point_HM_peak22_Albanesi26(Dynamics *dyn, double *A_tmp, double *dA_tmp, double *d2A_tmp, double *omg_tmp, double *domg_tmp);
double eob_nqc_dtfit(const double chi, const double chi0);
extern void (*eob_nqc_deltat_lm)(); /* defined in TEOBResumSPars.c*/
void eob_nqc_deltat_lm_bbh(double *Dt_lm);
extern double (*eob_nqc_timeshift)(); /* defined in TEOBResumSPars.c*/
double eob_nqc_timeshift_bbh(double nu, double chi1);
void eob_nqc_setcoefs(NQCdata *nqc);
void eob_nqc_setcoefs_nospin201602(NQCcoefs *nqc);
void eob_nqc_setcoefs_fromfile(NQCcoefs *nqc, const char *fname);
void eob_nqc_setcoefs_spin202002(NQCcoefs *nqc);
double get_a1_fit_22(double nu, double chi1, double chi2);
double get_a2_fit_22(double nu, double chi1, double chi2);
void YagiYunes13_fit_logQ_coefs(double *c);
double YagiYunes13_fit_logQ(double x);
void YagiYunes13_fit_logQ_drvts(double Lam, double Lam_u, double Lam_uu, double *Q, double *Q_u, double *Q_uu);
double Yagi13_fit_barlamdel(double barlam2, int ell);
double Yagi13_fit_barsigmalambda(double barlam2);
double Yagi14_fit_Coct(double C_Q);
double Yagi14_fit_Chex(double C_Q);
double JFAPG_fit_Sigma_Irrotational(double barlam2);
double JFAPG_fit_Sigma_Static(double barlam2);
double Godzieba20_fit_barlamdel(double barlam2, int ell);
double Chang14_fit_omegaf(double lam, int ell);
void HealyBBHFitRemnant(double chi1,double chi2, double q, double *mass, double *spin);
double JimenezFortezaRemnantMass(double nu, double X1, double X2, double chi1, double chi2);
double JimenezFortezaRemnantSpin(double nu, double X1, double X2, double chi1, double chi2);
double PrecessingRemnantSpin(Dynamics *dyn);
void QNMHybridFitCab(double nu, double X1, double X2, double chi1, double chi2, double aK,
		     double Mbh, double abh,  
		     double *ca1, double *ca2, double *ca3, double *ca4, double *cb1, double *cb2, double *cb3, double *cb4, 
		     double *sigmar, double *sigmai);
void QNMHybridFitCab_HM(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
double complex eob_wav_ringdown_mixing_mu(int m, int l, int lp, double af);
void QNMHybridFitCab_Pompili23_constrained(double A, double dA, double omg, double sigmar, double sigmai,
                                           double c1f, double c2f, double d1f, double d2f,
                                           double *ca1, double *ca4, double *cb1);
void QNMHybridFitCab_HM_Pompili23(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
void QNMHybridFitCab_Albanesi26_constrained(double A, double dA, double d2A, double omg, double sigmar, double sigmai,
                                            double c1f, double c2f, double d1f, double d2f,
                                            double *ca1, double *ca4, double *ca5, double *cb1);
void QNMHybridFitCab_HM_Albanesi26(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
void QNM_coefs(double af, double *alpha21, double *alpha1, double *omega1);
double eob_approxLR(const double nu);
double get_mrg_timestep(double q, double chi1, double chi2);
double get_mrg_timestop(double q, double chi1, double chi2);
double fmode_resonance_dress_Love(double nu, double r, double bomgf, int ell, double *dtides, double *dtides_u);
void fmode_resonance_dressing_factors(double r, Dynamics *dyn);
void fmode_resonance_dress_QOH(Dynamics *dyn);
void eob_bhns_fit(double a, double nu, double *mass, double *spin, double lambda, double m_bh, double a_bh);
void bhns_cases(double nu, double af, double chi1, double lambda, int *binary, int *usetidal);
void QNMHybridFitCab_BHNS_HM(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
void postpeak_coef(double nu, double X1, double X2, double chi1, double chi2, double aK, double Mbh, double abh, RingdownCoefs *c);
void peak_bhns(double nu, double kt2, double chi1, double X1, double X2, double abh, double *Apeak, double *Opeak);
void QNM_bhns_td(double af, double *alpha1, double *alpha2, double *omega1, double *omega2, double *alpha21, double lambda, double nu, double chi1);
void eob_nqc_point_BHNS_HM(Dynamics *dyn, double *A_tmp, double *dA_tmp, double *d2A_tmp, double *omg_tmp, double *domg_tmp);
void eob_nqc_point_test(double Mbh, double c1A, double c2A, double c3A, double c4A, 
			    double c1phi, double c2phi, double c3phi, double c4phi,
			    double alpha1, double omega1,
			    double *A_tmp, double *dA_tmp, double *d2A_tmp, double *omg_tmp, double *domg_tmp, double *d2omg_tmp);
double horizon_radius(const double nu);
double pph_lso_orbital(const double nu);
double pph_lso_spin(const double nu, const double a0);
double eob_nqc_timeshift_bhns(double nu, double chi1);
void eob_nqc_deltat_lm_bhns(double *Dt_lm);
void QNM_deviations(double *alpha1, double *omega1, double *alpha21);
void apply_mode_deviations(double *x_mrg, double *delta_x, int *klm, int Nk);

/* TEOBResumSDynamics.c */
extern int (*p_eob_dyn_rhs)(); /* defined in TEOBResumSPars.c */
int eob_dyn_rhs(double t, const double y[], double dy[], void *params);
void eob_ham(double nu, double r, double pphi, double prstar, double A, double dA, double Q, double dQ, double dQ_dprstar,
	           double *H, double *Heff, double *dHeff_dr, double *dHeff_dprstar, double *dHeff_dpphi);
int eob_dyn_rhs_s(double t, const double y[], double dy[], void *params);
int eob_dyn_rhs_ecc(double t, const double y[], double dy[], void *params);
void eob_ecc_ham_rr(double r, double pphi, Dynamics *dyn,
                    double *dH_dr, double *dH_dpphi, double *d2H_dr2);
void eob_ecc_ham(double r, double prstar, double pphi, Dynamics *dyn,
                 double *H, double *dH_dr, double *dH_dprstar, double *dH_dpphi,
                 double *sqrtAbyB, double *d2H_dprstar2_0, double *Heff_out,
                 double *rc_out, double *drc_dr_out, double *d2rc_dr2_out,
                 double *A_out, double *dA_out, double *Heff_orb_out);
void eob_ham_s(double nu, double r, double rc, double drc_dr, double d2rc_dr2, double pphi, double prstar, double S, double Sstar, double chi1, double chi2, double X1, double X2, double aK2, double c3, double A, double dA, double d2A, double Q, double dQ, double dQ_dprstar, double d2Q, double d2Q_dprstar2,
               double *H, double *Heff, double *Heff_orb, double *dHeff_dr, double *dHeff_dprstar, double *dHeff_dpphi, double *d2Heff_dprstar20, double *d2Heff_dr2);
void eob_dyn_s_GS(double r, double rc, double drc_dr, double d2rc_rd2, double aK2, double prstar, double pph, double nu, double chi1, double chi2, double X1, double X2, double cN3LO, int ham_only, double *ggm);

extern void (*eob_dyn_s_get_rc)(); /* defined in TEOBResumSPars.c*/
void eob_dyn_s_get_rc_LO(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_get_rc_NLO(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_get_rc_NNLO(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_get_rc_NNLO_S4(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_get_rc_NOSPIN(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_get_rc_NOTIDES(double r, double nu, double at1,double at2, double aK2, double C_Q1, double C_Q2, double C_Oct1, double C_Oct2, double C_Hex1, double C_Hex2, int usetidal, double *rc, double *drc_dr, double *d2rc_dr2);
void eob_dyn_s_rc_add_QOH_drvts(Dynamics *dyn, double rc, double u, double at1, double at2, double *drc_dr, double *d2rc_dr2);
double eob_dyn_get_romg(double r, double prstar, double pphi, Dynamics *dyn, double rc_in, double drc_dr_in, double A_in, double dA_in);
double eob_dyn_fLR(double r, void * params);
int eob_dyn_adiabLR(Dynamics *dyn, double *rLR);
double eob_dyn_fLSO(double r, void * params);
int eob_dyn_fLSO_s(const gsl_vector *x, void * params, gsl_vector *f);
int eob_dyn_adiabLSO(Dynamics *dyn, double *rLSO);
double eob_dyn_W(double r, double pphi, Dynamics *dyn);
int eob_dyn_barrier(double pphi, double rmax, double dr, int i0, int i1, int step, Dynamics *dyn, double *Wmax, int *imax);
int eob_dyn_sep_crossed(Dynamics *dyn, int j);
int eob_dyn_separatrix_time(Dynamics *dyn, double tOmg_pk, double *t_sep);
int eob_dyn_LSO_s(Dynamics *dyn, double *rLSO, double *pphiLSO);
double eob_spin_dyn_alpha(double Lhx, double Lhy, double Lhz);
double alpha_initial_condition(EOBParameters *eobp); 
double eob_spin_dyn_beta(double Lhx, double Lhy, double Lhz);
extern int (*p_eob_spin_dyn_rhs)(); /* defined in TEOBResumSPars.c */
int eob_spin_dyn_rhs_PN(double t, const double y[], double dy[], void *d);
int eob_spin_dyn_rhs_PN_abc(double t, const double y[], double dy[], void *d);
int eob_spin_dyn_rhs_EOB(double t, const double y[], double dy[], void *d);
int eob_spin_dyn_integrate(DynamicsSpin *dyn, Dynamics *eobdyn, Waveform_lm *hlm);
int eob_spin_dyn_integrate_backwards(DynamicsSpin *dyn, Dynamics *eobdyn, Waveform_lm *hlm, double omega_stop);
int eob_spin_dyn(DynamicsSpin *dyn, Dynamics *eobdyn, Waveform_lm *hlm, double omg0);
void eob_spin_dyn_abc_interp(DynamicsSpin *dyn, Dynamics *eobdyn, Waveform_lm *hlm, double time, double *alpha_p, double *beta_p, double *gamma_p, int continue_integration);
void eob_spin_dyn_Sproj_interp(DynamicsSpin *dyn, double time,
			       double *SApara, double *SBpara, double *Spara,
			       double *SAperp, double *SBperp, double *Sperp,
			       int continue_integration);

/* TEOBResumSPostAdiabatic.c */
int eob_dyn_Npostadiabatic(Dynamics *dyn, double r0, DynamicsSpin *spin);

/* TEOBResumSPostAdiabEcc.c */
extern int (*p_eob_dyn_postadiabatic_ecc)(); /* defined in TEOBResumSPars.c */
void PostAdDynamics_free (PostAdDynamics **pa);
int PostAdDynamics_alloc(PostAdDynamics **pa, int size);
int  eob_eccpa_nper(double e_geo);
int  eob_eccpa_cons_orbit (PostAdDynamics *pa, double pphi, double r_a, Dynamics *dyn, int oslot);
int  eob_eccpa_cons_sample_nodes   (PostAdDynamics *pa, int oslot, double alpha, double beta,
                                    int nnodes, int with_flux, Dynamics *dyn,
                                    double *out_dt, double *out_Omg);
int  eob_eccpa_cons_sample_point  (PostAdDynamics *pa, int oslot, double alpha, double beta,
                                   double X, int with_flux, Dynamics *dyn);
int  eob_eccpa_cons_turning_points     (PostAdDynamics *pa, double E, double pphi, double rseed,
                                        Dynamics *dyn, int slot);
int  eob_eccpa_rates  (PostAdDynamics *pa, double pphi, double alpha, double beta, int nnodes_min,
                       Dynamics *dyn);
int  eob_eccpa_osc1   (PostAdDynamics *pa, double pphi, double alpha, double beta, int nnodes_fix,
                       Dynamics *dyn);
int  eob_eccpa_phases (PostAdDynamics *pa, int nsamples, int n_sub_per_interval, Dynamics *dyn);
int  eob_eccpa_recon  (PostAdDynamics *pa, int nsamples, double t, Dynamics *dyn);
int  eob_eccpa_dF_order2 (PostAdDynamics *pa, PostAdDynamics *pa_nbr, double pphi, double alpha, double beta,
                          int nnodes, Dynamics *dyn, double *dX1,
                          double dF[][ECCPA_C_N][ECCPA_NODES_DIM], double domega[][ECCPA_TH_N][ECCPA_NODES_DIM],
                          double dF_th[][ECCPA_TH_N][ECCPA_NODES_DIM], double mean_dF[][ECCPA_C_N], double Fbar_th[][ECCPA_TH_N]);
int  eob_eccpa_dF_order3 (PostAdDynamics *pa, PostAdDynamics *pa_nbr, double pphi, double alpha, double beta,
                          int nnodes, int want_th, Dynamics *dyn, const double *dX1,
                          double dF[][ECCPA_C_N][ECCPA_NODES_DIM], double domega[][ECCPA_TH_N][ECCPA_NODES_DIM],
                          double dF_th[][ECCPA_TH_N][ECCPA_NODES_DIM], double mean_dF[][ECCPA_C_N], double Fbar_th[][ECCPA_TH_N]);
int  eob_eccpa_rates_higher (PostAdDynamics *pa, double pphi, double alpha, double beta, int rates,
                             Dynamics *dyn);
int  eob_eccpa_corr_build   (PostAdDynamics *pa, int nsamples, Dynamics *dyn);
void eob_eccpa_corr_apply(const PostAdDynamics *corr_pa, PostAdDynamics *pa,
                          double pphi, double alpha, double beta);
int  eob_eccpa_to_mean(PostAdDynamics *pa, double pphi0, double r_a, double X0, double phi0,
                       int order, Dynamics *dyn,
                       double *pphi_mean, double *alpha_mean, double *beta_mean, double *th_m,
                       const PostAdDynamics *tab);
int  eob_eccpa_evolve  (PostAdDynamics *pa, double pphi0, double alpha0, double beta0,
                        int order, Dynamics *dyn);
int  eob_dyn_postadiabatic_ecc(Dynamics **dynp, int *n_pa);
int  eob_eccpa_ic_state(double e, double omg_tgt, double X, int order, Dynamics *dyn, double y_init[]);

/* TEOBResumSInitialCondition.c */
extern int (*eob_dyn_ic)(); /* defined in TEOBResumSPars.c*/
int eob_dyn_ic_circ(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_circ_s(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_ecc(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_ecc_ma(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_ecc_ma_split(double r0_kepl, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_ecc_PA(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_ecc_pa_eq(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_hyp(double r0, Dynamics *dyn, double y_init[]);
int eob_dyn_ic_hyp_s(double r0, Dynamics *dyn, double y_init[]);
double eob_dyn_j0(double r0, Dynamics *dyn);
double eob_dyn_ecc_j0(double r0, Dynamics *dyn);
double eob_dyn_circ_j0(double r0, Dynamics *dyn);
double eob_dyn_bisecHeff0_s(double nu, double chi1, double chi2, double X1, double X2, double c3, double pph, double rorb, double A, double dA, double rc, double drc_dr, double ak2, double S, double Ss);
double eob_dyn_DHeff0(double x, void *params);
double eob_dyn_omg_from_omgbar(double omgbar, double zeta, double ecc);
double eob_dyn_r0_Kepler (double f0);
extern double (*eob_dyn_r0_eob)(); /* defined in TEOBResumSPars.c*/
double eob_dyn_r0_circ (double f0, Dynamics *dyn);
double eob_dyn_r0_ecc (double f0, Dynamics *dyn);
double eob_dyn_Omegaorb0(double r, void *params);
double eob_dyn_Omegaecc0(double r, void *params);
double eob_dyn_Ham0(double pr, void *params);
double eob_dyn_bisecOmegaorb0(Dynamics *dyn, double omg_orb0,double r0_kepl);
double eob_dyn_bisecOmegaecc0(Dynamics *dyn, double omg_orb0,double r0_kepl);
double eob_dyn_bisecHam0(Dynamics *dyn, double pr0PN, double j0, double Hap, double rma);
int eob_dyn_rpr(const gsl_vector *x, void * params, gsl_vector *f);
int eob_dyn_rootfind_rpr(Dynamics *dyn, double *r0, double *pr0, double omg_orb0, double rKepl, double pr0PN);


/* TEOBResumSMetric.c */
extern void (*eob_metric_Apotential)(); /* defined in TEOBResumSPars.c*/
extern void (*eob_metric_Dpotential)(); /* defined in TEOBResumSPars.c*/
extern void (*eob_metric_Qpotential)(); /* defined in TEOBResumSPars.c*/
void eob_metric_A5PNlog(double r, double nu, double *A, double *dA, double *d2A);
void eob_metric_AGSF(double r, double nu, double *A, double *dA, double *d2A);
void eob_metric_A5PNlogP33(double r, double nu, double *A, double *dA, double *d2A);
void eob_metric_A5PNlogP33_newlogs(double r, double nu, double *A, double *dA, double *d2A);
void eob_metric_D3PN(double r, double nu, double *D, double *dD, double *d2D);
void eob_metric_DGSF(double r, double nu, double *D, double *dD, double *d2D);
void eob_metric_D5PNP32(double r, double nu, double *D, double *dD, double *d2D);
void eob_metric_D5PNP32_newlogs(double r, double nu, double *D, double *dD, double *d2D);
void eob_metric_Q3PN(double r, double prstar, double nu, double *Q, double *dQ_du, double *dQ_dprstar, double *d2Q_du2, double *ddQ_drdprstar, double *d2Q_dprstar2, double *d3Q_du2dprstar, double *d3Q_dudprstar2, double *d3Q_dprstar3);
void eob_metric_QGSF(double r, double prstar, double nu, double *Q, double *dQ_du, double *dQ_dprstar, double *d2Q_du2, double *ddQ_drdprstar, double *d2Q_dprstar2, double *d3Q_du2dprstar, double *d3Q_dudprstar2, double *d3Q_dprstar3);
void eob_metric_Q5PNloc(double r, double prstar, double nu, double *Q, double *dQ_du, double *dQ_dprstar, double *d2Q_du2, double *ddQ_drdprstar, double *d2Q_dprstar2, double *d3Q_du2dprstar, double *d3Q_dudprstar2, double *d3Q_dprstar3);
void eob_metric_Q5PN(double r, double prstar, double nu, double *Q, double *dQ_du, double *dQ_dprstar, double *d2Q_du2, double *ddQ_drdprstar, double *d2Q_dprstar2, double *d3Q_du2dprstar, double *d3Q_dudprstar2, double *d3Q_dprstar3);
void eob_metric_Atidal(double r, Dynamics *dyn, double *AT, double *dAT, double *d2AT);
void eob_metric_Btidal(double r, Dynamics *dyn, double *BT, double *dBT, double *d2BT);
void eob_metric(double r, double prstar, Dynamics *dyn, double *A, double *B, double *dA, double *d2A, double *dB, double *d2B,
                double *Q, double *dQ, double *dQ_dprstar, double *d2Q, double *ddQ_drdprstar, double *d2Q_dprstar2,
                double *d3Q_dr2dprstar, double *d3Q_drdprstar2, double *d3Q_dprstar3);
void eob_metric_s_r_part(double r, Dynamics *dyn, double *A, double *B, double *dA, double *d2A, double *dB, double *d2B,
                       double *rc, double *drc, double *d2rc);
void eob_metric_s(double r, double prstar, Dynamics *dyn, double *A, double *B, double *dA, double *d2A, double *dB, double *d2B,
                  double *Q, double *dQ, double *dQ_dprstar, double *d2Q, double *ddQ_drdprstar, double *d2Q_dprstar2,
                  double *d3Q_dr2dprstar, double *d3Q_drdprstar2, double *d3Q_dprstar3);

/* TEOBResumSFlux.c */
extern double (*eob_flx_Fr)(); /* defined in TEOBResumSPars.c*/
extern double (*eob_flx_hatflm_nc[KMAX])();
extern double (*eob_flx_FlmNewt_nc[KMAX])();
extern int eob_flx_nc_active_k[KMAX]; /* modes with a noncircular flux correction */
extern int eob_flx_nc_active_n;
double eob_flx_Flux(double x, double Omega, double r_omega, double E, double Heff, double jhat, double r, double pr_star, double ddotr, Dynamics *dyn);
double eob_flx_Flux_s(double x, double Omega, double r_omega, double E, double Heff, double jhat, double r, double pr_star, double ddotr, Dynamics *dyn);
void eob_flx_Flux_ecc(double x, double Omega, double r_omega, double E, double Heff, double jhat, double r, double pr_star, double pphi, double rdot, double ddotr, double prsdot, double *Fphi, double *Fr, Dynamics *dyn, double rc_in, double drc_dr_in, double d2rc_dr2_in);
void eob_ecc_flux_at(double r, double prstar, double pphi, double rdot, double Omg,
                     double ddotr, double H, double Heff, double sqrtAbyB, double dH_dr,
                     Dynamics *dyn, double rc, double drc_dr, double d2rc_dr2,
                     double A, double dA, double *Fphi, double *Fr);
void eob_flx_Fphi_ecc(double r, double prstar, double pphi, double Omg, double rdot, double Fphi, double Fphi_lo, double *FlmNewt, double *Flm, double Fphi_H, double *Fr, Dynamics *dyn, double *hatflm_NC, double rc_in, double drc_dr_in, double d2rc_dr2_in);
double eob_flx_Fr_ecc(double r, double prstar, double pphi, double prsdot, Dynamics *dyn, double Fphi);
double eob_flx_Fr_ecc_BD(double r, double prstar, double pphi, double prsdot, Dynamics *dyn, double Fphi);
double eob_flx_Fr_ecc_next(double r, double prstar, double pphi, double prsdot, Dynamics *dyn, double Fphi);
double eob_flx_Fr_ecc_impqc_full(double r, double prstar, double pphi, double prsdot, Dynamics *dyn, double Fphi);
double eob_flx_FlmNewt_nc_22_old(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_22(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_21(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_33(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_32(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_31(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_44(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_FlmNewt_nc_42(double r, double Omg, double rdot, double r2dot, double r3dot, double Omgdot, double Omg2dot);
double eob_flx_flm_nc_22(double r, double prstar, double prstardot);
double eob_flx_flm_nc_21(double r, double prstar, double prstardot);
double eob_flx_flm_nc_33(double r, double prstar, double prstardot);
double eob_flx_flm_nc_32(double r, double prstar, double prstardot);
double eob_flx_flm_nc_31(double r, double prstar, double prstardot);
double eob_flx_flm_nc_44(double r, double prstar, double prstardot);
double eob_flx_flm_nc_42(double r, double prstar, double prstardot);
double eob_flx_flm_nc_22_alt(double r, double prstar, double prstardot);
void eob_flx_Tlm(double w, double *MTlm);
void eob_flx_FlmNewt(double x, double nu, double *Nlm);
double eob_flx_HorizonFlux(double x, double Heff, double jhat, double nu);
double eob_flx_HorizonFlux_s(double x, double Heff, double jhat, double nu, double X1, double X2, double chi1, double chi2);

/* TEOBResumSWaveform.c */
void wavc_store(Dynamics *dyn, int i);
void wavc_load(Dynamics *dyn, int i);
extern void (*eob_wav_hlm)(); /* defined in TEOBResumSPars.c */
void eob_wav_hlm_circ(Dynamics *dyn, Waveform_lm_t *hlm);
void eob_wav_hlm_ecc(Dynamics *dyn, Waveform_lm_t *hlm);
void eob_wav_hlm_ecc_sigmoid(Dynamics *dyn, Waveform_lm_t *hlm);
extern void (*eob_wav_deltalm)(); /* defined in TEOBResumSPars.c */
void eob_wav_deltalm_v1(double Hreal,double Omega,double nu, double *dlm);
void eob_wav_deltalm_HM(double Hreal,double Omega,double nu, double *dlm);
extern void (*eob_wav_deltalm_nc)(); /* defined in TEOBResumSPars.c */
void eob_wav_deltalm_nc_no(double r, double prstar, double prstardot, double *dlm);
void eob_wav_deltalm_nc_impqc(double r, double prstar, double prstardot, double *dlm);
void eob_wav_hlmNewt_ecc(Dynamics *dyn,Waveform_lm_t *hlmNewt);
void eob_wav_hlmNewt_ecc_sigmoid(Dynamics *dyn,Waveform_lm_t *hlmNewt);
double eob_wav_sigmoid_t0(Dynamics *dyn, double t_ref, double delta);
void eob_wav_hlmNewt_ecc_fact_sigmoid(Dynamics *dyn, Waveform_lm_t *hlmNewt);
void eob_wav_hhatlmTail(double Omega, double Hreal, double bphys, Dynamics *dyn, Waveform_lm_t *tlm);
void eob_wav_speedyTail(double Omega, double Hreal, double bphys, Waveform_lm_t *tlm);
extern void (*eob_wav_hlmNewt)(); /* defined in TEOBResumSPars.c */
void eob_wav_hlmNewt_v1(double r, double Omega, double phi, double nu, Waveform_lm_t *hNewt);
void eob_wav_hlmNewt_HM(double r, double Omega, double phi, double nu, Waveform_lm_t *hNewt);
void eob_wav_hlmTidal(double x, Dynamics *dyn, double *hTidallm);
extern void (*eob_wav_flm)(); /* defined in TEOBResumSPars.c */
void eob_wav_flm_tab(double x, Dynamics *dyn, double *flm);
void eob_wav_flm_v1(double x,double nu, double *rholm, double *flm);
void eob_wav_flm_old(double x,double nu, double *rholm, double *flm);
void eob_wav_flm_HM(double x,double nu, double *rholm, double *flm);
void eob_wav_flm_HM_4PN22(double x,double nu, double *rholm, double *flm);
void eob_wav_flm_HM_6PN3p3(double x,double nu, double *rholm, double *flm);
void eob_wav_flm_Kerr(double x,double nu, double *rholm, double *flm);
extern void (*eob_wav_flm_s)(); /* defined in TEOBResumSPars.c */
void eob_wav_flm_s_SSNLO(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_SSLO(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_old(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_HM(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_HM_4PN22(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_HM_6PN3p3(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
void eob_wav_flm_s_Kerr(double x, double nu, double X1, double X2, double chi1, double chi2, double a1, double a2, double C_Q1, double C_Q2, int usetidal, double *rholm, double *flm);
extern void (*eob_wav_hathlm_nc)(); /* defined in TEOBResumSPars.c */
void eob_wav_hathlm_nc_no(double r, double prstar, double prstardot, double *hathlm_nc);
void eob_wav_hathlm_nc_impqc(double r, double prstar, double prstardot, double *hathlm_nc);
void eob_wav_hath22_nc_complex(double r, double prstar, double prstardot, double *hath22_nc);
extern int (*eob_wav_hlmNQC_find_a1a2a3)(); /* defined in TEOBResumSPars.c */
int eob_wav_hlmNQC_find_a1a2a3_circ(Dynamics *dyn, Waveform_lm *h, Waveform_lm *hnqc);
void eob_set_nqc_basis(NQCbasis *b, int *kmask, double *r, double *w, double *pr_star, double *ddotr,
                       int nqc_basis, int n2_22);
void eob_nqc_basis_sigmoid(NQCbasis *b, int *kmask, double *t, double t0, double alpha, double *t_match);
void eob_nqc_basis_derivatives(NQCbasis *b, int *kmask, double dt, int use_D2);
void eob_set_nqc_point(Dynamics *dyn, int nqc_point,
                       double *A, double *dA, double *d2A, double *omg, double *domg, double *d2omg);
int eob_solve_system_nqc(Waveform_lm *h, double **ampli_sign, int *kmask, int *j_NQC, double *t_NQC,
                         double *A_nr, double *dA_nr, double *d2A_nr,
                         double *omg_nr, double *domg_nr, double *d2omg_nr,
                         double ai[][3], double bi[][3]);
void eob_nqc_mode_offsets(double *dt_match, double *dt_nqc);
double eob_nqc_times(Dynamics *dyn, double *tmrg, double *t_NQC);
void eob_apply_nqc(Waveform_lm *h, int *kmask, double ai[][3], double bi[][3], Waveform_lm *hnqc);
int eob_apply_nqc_full(Dynamics *dyn, Waveform_lm *hlm, int *kmask, int nqc_basis, int n2_22,
                       double t0, double alpha, double *t_match, double ai[][3], double bi[][3]);
void eob_output_nqc_coefs(int *kmask, double ai[][3], double bi[][3]);
void eob_output_nqc_basis(NQCbasis *b, double *t, int k, int derivatives);
int eob_wav_hlmNQC_find_a1a2a3_ecc(Dynamics *dyn, Waveform_lm *h, Waveform_lm *hnqc);
extern int (*eob_wav_hlmNQC_find_a1a2a3_mrg)(); /* defined in TEOBResumSPars.c */
int eob_wav_hlmNQC_find_a1a2a3_mrg_HM(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm);
int eob_wav_hlmNQC_find_a1a2a3_mrg_22(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm);
int eob_wav_hlmNQC_find_a1a2a3_mrg_ecc(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm);
int eob_wav_hlmNQC_find_a1a2a3_mrg_ecc_d2(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm);
void eob_wav_hlmNQC(double  nu, double  r, double  prstar, double  Omega, double  ddotr, NQCcoefs *nqc, Waveform_lm_t *hlmnqc);
void eob_wav_hlmNQC_ecc_sigmoid(double  nu, double  r, double  prstar, double  Omega, double  ddotr, double t, Dynamics *dyn, NQCcoefs *nqc, Waveform_lm_t *hlmnqc);
void eob_wav_hlmNQC_nospin201602(double  nu, double  r, double  prstar, double  Omega, double  ddotr, Waveform_lm_t *hlmnqc);
void eob_wav_ringdown_template(double x, RingdownCoefs *c, double *psi);
void eob_wav_ringdown_template_Albanesi26(double x, RingdownCoefs *c, double *psi);
void eob_wav_ringdown_template_derivs(double x, RingdownCoefs *c,
                                      double *A, double *dA, double *d2A, double *omg, double *domg, double *d2omg);
void eob_wav_ringdown_template_derivs_Albanesi26(double x, RingdownCoefs *c,
                                                 double *A, double *dA, double *d2A, double *omg, double *domg, double *d2omg);
extern int (*eob_wav_ringdown)(); /* defined in TEOBResumSPars.c */
extern void (*p_eob_wav_ringdown_template)(); /* defined in TEOBResumSPars.c */
extern void (*p_eob_wav_ringdown_template_derivs)(); /* defined in TEOBResumSPars.c */
extern void (*eob_wav_ringdown_coefs)(); /* defined in TEOBResumSPars.c */
extern void (*eob_wav_ringdown_coefs_point)(); /* defined in TEOBResumSPars.c */
void eob_wav_ringdown_coefs_point_Pompili23(RingdownCoefs *c, double A, double dA, double d2A, double omg);
void eob_wav_ringdown_coefs_point_Albanesi26(RingdownCoefs *c, double A, double dA, double d2A, double omg);
void eob_wav_ringdown_coefs_HM(RingdownCoefs *coef);
void RDdata_set(RDdata *rd, int model);
void eob_wav_ringdown_attach(int k, Waveform_lm *hlm, int dynsize, double tmrg, double t_NQC, RingdownCoefs *c);
int eob_wav_ringdown_v1(Dynamics *dyn, Waveform_lm *hlm);
int eob_wav_ringdown_HM(Dynamics *dyn, Waveform_lm *hlm);
double eob_wav_hlmTidal_fmode_fact22A(double x, double alpha, double bomgf, double XB);
void SPA(Waveform_lm *TDlm, WaveformFD_lm *FDlm);
void twist_hlm_TD(Dynamics *dyn, Waveform_lm *hlm, DynamicsSpin *spin, int interp_spin_abc, Waveform_lm *hTlm, Waveform_lm *hTlm_neg, Waveform_lm *hTl0);
void twist_hlm_FD(WaveformFD_lm *hlm, DynamicsSpin *spin, double M, double amplitude_prefactor, double phi, double iota, WaveformFD *hpc);
void compute_hpc_old(Waveform_lm *hlm, double nu, double M, double distance, double amplitude_prefactor, double psi, double iota, Waveform *hpc);
void compute_hpc(Waveform_lm *hlm,Waveform_lm *hlm_neg, Waveform_lm *hl0, double nu, double M, double distance, double amplitude_prefactor, double psi, double iota, Waveform *hpc);
void SPA(Waveform_lm *TDlm, WaveformFD_lm *FDlm);
void prolong_euler_angles_TD(double *alpha, double *beta, double *gamma, Dynamics *dyn, DynamicsSpin *spin, Waveform_lm *hlm);
void prolong_euler_angles(double *alpha, double *beta, double *gamma, Dynamics *dyn, DynamicsSpin *spin, Waveform_lm *hlm);
void compute_hpc_FD(WaveformFD_lm *hlm, double nu, double M, double distance, double amplitude_prefactor, double phi, double iota, WaveformFD *hpc);
double time_shift_mrg_to_0(Waveform_lm *hlm, double tOmg_pk);
void time_shift_TD(double *t, double tc, int size);
void time_shift_FD(WaveformFD *hpc, double tc);
void eob_wav_hlmNQC_test_bhns(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm, bool *bhns);
int eob_wav_hlmNQC_find_a1a2a3_mrg_BHNS_HM(Dynamics *dyn_mrg, Waveform_lm *hlm_mrg, Waveform_lm *hnqc,
				       Dynamics *dyn, Waveform_lm *hlm);
void eob_wav_ringdown_template_td(double x, RingdownCoefs *c, double *psi);
void eob_wav_ringdown_coefs_bhns(RingdownCoefs *coef);

/* SpecialFuns.c */
double fact(int n);
double doublefact(int n);
double wigner_d_function(int l, int m, int s, double i);
int spinsphericalharm(double *rY, double *iY, int s, int l, int m, double phi, double i);
double Fresnel_Sine_Integral( double x );
double Fresnel_Cosine_Integral( double x );

#ifdef USERFUNCS
int set_user_pointers();
#endif 

#ifdef _OPENMP
/* TEOBResumSOMP.c */
void openmp_init(const int verbose);
void openmp_timer_start(char *name);
void openmp_timer_stop(char *name);
void openmp_free();
#endif

/* TEOBResumSProf.c, timers and r.h.s. counters */
enum {
  PROF_ODE,        /**< whole ODE evolution loop */
  PROF_RHS,        /**< dynamics r.h.s. evaluations */
  PROF_FLUX,       /**< radiation-reaction flux (eob_flx_Flux*) */
  PROF_FPHI_ECC,   /**< eccentric non-circular flux correction (eob_flx_Fphi_ecc) */
  PROF_METRICRC,   /**< metric + centrifugal radius inside the r.h.s. */
  PROF_WAVSTORE,   /**< per-step storage r.h.s. + eob_wav_hlm */
  PROF_NQC,        /**< post-evolution NQC determination */
  PROF_INTERP,     /**< spline interpolation to uniform grid */
  PROF_HPC,        /**< h+/hx polarization assembly */
  PROF_ECCPA_SEC,  /**< eccentric PA: secular solve (both passes + table) */
  PROF_ECCPA_RECON,/**< eccentric PA: reconstruction of dyn->data over skipped inspiral */
  PROF_ECCPA_WAV,  /**< eccentric PA: RHS + eob_wav_hlm on reconstructed samples */
  PROF_ECCPA_ORBIT,  /**< eccentric PA: eob_eccpa_cons_turning_points, nested in the two above */
  PROF_NTIMERS
};
extern long prof_rhs_calls;        /**< all r.h.s. entries (stepper + storage + IC) */
extern long prof_rhs_store_calls;  /**< per-accepted-step storage r.h.s. calls only */
void prof_init(void);
void prof_timer_start(int i);
void prof_timer_stop(int i);
void prof_timer_output(void);

#if (PROFILING)
#define PROF_INIT()   prof_init()
#define PROF_START(i) prof_timer_start(i)
#define PROF_STOP(i)  prof_timer_stop(i)
#define PROF_TIC(c)   ((c)++)
#define PROF_OUTPUT() prof_timer_output()
#else
#define PROF_INIT()
#define PROF_START(i)
#define PROF_STOP(i)
#define PROF_TIC(c)
#define PROF_OUTPUT()
#endif
