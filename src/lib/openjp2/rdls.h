/*
 * RDLS-SS-DWT (reversible denoising and lifting steps, step skipping and
 * subband predictors) for the reversible 5-3 DWT of OpenJPEG.
 *
 * Port of R. Starosolski's patch for IRIS-JP3D 1.1.1 (2D subset).
 *
 * This is an internal header: nothing here is part of the public API/ABI.
 *
 * Activation (both encoder and decoder): set the environment variable
 * OPJ_RDLS_CONFIG to the path of a configuration file in the format of the
 * original RS__transfpar.dat. If it is unset, OpenJPEG behaves exactly as
 * without this module.
 */

#ifndef OPJ_RDLS_H
#define OPJ_RDLS_H

#include <stddef.h>

/** Max. number of decomposition levels supported (as in the original patch) */
#define OPJ_RDLS_MAX_LEVELS      5
/** Step ids are 1..14 as in the original patch (index 0 unused) */
#define OPJ_RDLS_NUM_STEPS       15
/** Row of transfParams: [0]=step id, [1]=filter type tt, [2..6]=filter parameters */
#define OPJ_RDLS_NUM_PARAMS      7
/** Size of the 1031 (fixed predictors) tables of the configuration file */
#define OPJ_RDLS_NUM_FIXED       (OPJ_RDLS_MAX_LEVELS * 7 + 1)
/** 2D predictors: 0 none, 1 left, 2 upper, 3 AVG(left,upper), 4 MED */
#define OPJ_RDLS_NUM_PREDICTORS  5

/**
 * Step ids (2D subset of the original 3D numbering). A DWT step is either a
 * prediction (computes H from L) or an update (computes L from H).
 * Y direction (done first by the encoder):
 */
#define OPJ_RDLS_STEP_Y_PREDICT      3
#define OPJ_RDLS_STEP_Y_UPDATE       5
/** X direction, for rows lying in the L half (after the Y transform) ... */
#define OPJ_RDLS_STEP_X_PREDICT_L    7
#define OPJ_RDLS_STEP_X_UPDATE_L    11
/** ... and in the H half. */
#define OPJ_RDLS_STEP_X_PREDICT_H    8
#define OPJ_RDLS_STEP_X_UPDATE_H    12

/** Indices into a transfParams row */
#define OPJ_RDLS_P_ID   0
#define OPJ_RDLS_P_TT   1
#define OPJ_RDLS_P_RX   2
#define OPJ_RDLS_P_RY   3
#define OPJ_RDLS_P_RZ   4
#define OPJ_RDLS_P_WC   5
#define OPJ_RDLS_P_WN   6

/** Filter types (tt) reserved by the framework, not implemented as denoisers */
#define OPJ_RDLS_TT_NONE        0
#define OPJ_RDLS_TT_SKIP_STEP   100
#define OPJ_RDLS_TT_SKIP_PAIR   101

/** Environment variables */
#define OPJ_RDLS_ENV_CONFIG         "OPJ_RDLS_CONFIG"
#define OPJ_RDLS_ENV_PRED_PREFIX    "OPJ_RDLS_PRED_PREFIX"
#define OPJ_RDLS_ENV_ALLOW_EXTERNAL "OPJ_RDLS_ALLOW_EXTERNAL"
#define OPJ_RDLS_ENV_EXTERNAL_CMD   "OPJ_RDLS_EXTERNAL_CMD"

/** Parsed content of the configuration file (RS__transfpar.dat format) */
typedef struct opj_rdls_config {
    OPJ_INT32 max_level_denoise;      /* 1001, -1: no denoising */
    OPJ_INT32 fdwt_output_save;       /* 1002 */
    OPJ_INT32 idwt_input_save;        /* 1003 */
    OPJ_INT32 fdwt_calc_entropy;      /* 1004 */
    OPJ_INT32 fdwt_entropy_predictor; /* 1005 (must be 0) */
    OPJ_INT32 transf_params[OPJ_RDLS_MAX_LEVELS][OPJ_RDLS_NUM_STEPS][OPJ_RDLS_NUM_PARAMS]; /* 1010-1012 */
    OPJ_INT32 step_do[OPJ_RDLS_MAX_LEVELS][OPJ_RDLS_NUM_STEPS]; /* 1020-1022, 1: perform the step */
    OPJ_INT32 find_or_use_predictors; /* 1030 */
    OPJ_INT32 is_predictor_fixed[OPJ_RDLS_NUM_FIXED]; /* 1031, indexed by final subband id */
    OPJ_INT32 fixed_predictor[OPJ_RDLS_NUM_FIXED];    /* 1031 */
} opj_rdls_config_t;

/* ------------------------------------------------------------------------ */
/* Denoiser plug-in interface                                               */
/* ------------------------------------------------------------------------ */

/**
 * Read-only strided 2D view of the samples a denoiser works on (the L or the H
 * samples of one DWT step, in band coordinates). Sample (x,y) is
 * p[y * sy + x * sx]; x is the horizontal image axis.
 */
typedef struct opj_rdls_view {
    const OPJ_INT32 *p;
    OPJ_UINT32 nx, ny;
    ptrdiff_t sx, sy;
} opj_rdls_view_t;

/** Context of the DWT step being denoised */
typedef struct opj_rdls_step {
    OPJ_UINT32 tileno, compno;
    OPJ_UINT32 tile_w, tile_h;   /* size of the tile-component */
    OPJ_INT32 level;             /* 0 = finest decomposition level */
    OPJ_INT32 step_id;           /* OPJ_RDLS_STEP_* */
    OPJ_BOOL forward;            /* OPJ_TRUE when called from the encoder */
    const OPJ_INT32 *params;     /* transfParams row, see OPJ_RDLS_P_* */
} opj_rdls_step_t;

/**
 * A denoiser reads the view and must write a denoised version of EVERY sample
 * to out (dense, row-major: out[y * nx + x]). out never aliases the view.
 * It must be a deterministic function of the view and of the step context
 * only, because the decoder re-computes it from the reconstructed samples.
 * Returns OPJ_FALSE on error (the codec then fails).
 */
typedef OPJ_BOOL(*opj_rdls_denoise_fn)(const opj_rdls_view_t *in,
                                       OPJ_INT32 *out,
                                       const opj_rdls_step_t *step);

/** Registry entry. apply == NULL means identity (no denoising). */
typedef struct opj_rdls_denoiser {
    OPJ_INT32 tt;                /* number used in the configuration file */
    const char *name;
    opj_rdls_denoise_fn apply;
    OPJ_BOOL external;           /* runs an external program, opt-in */
} opj_rdls_denoiser_t;

/**
 * Helper for neighbourhood (window) filters: for every sample gathers the
 * (2*rx+1)x(2*ry+1) window clipped to the band (rx, ry from the step params)
 * and stores fn(...) in out. fn may reorder win[]; win[center_idx] is the
 * central sample before any reordering.
 */
typedef OPJ_INT32(*opj_rdls_window_fn)(OPJ_INT32 *win, OPJ_UINT32 count,
                                       OPJ_UINT32 center_idx,
                                       const opj_rdls_step_t *step);
OPJ_BOOL opj_rdls_apply_window(const opj_rdls_view_t *in, OPJ_INT32 *out,
                               const opj_rdls_step_t *step,
                               opj_rdls_window_fn fn);

/** Looks the filter type up in the registry (NULL if unknown) */
const opj_rdls_denoiser_t *opj_rdls_find_denoiser(OPJ_INT32 tt);

/** OPJ_TRUE if running external programs (tt 11..14) is allowed by the user */
OPJ_BOOL opj_rdls_external_allowed(void);

/**
 * Debug helper: dumps a view as raw OPJ_INT32 (raw_name), and optionally as a
 * text description (descr_name) and as an 8-bit PGM (pgm_name). NULL names
 * are skipped. info is an optional text inserted into the description.
 */
OPJ_BOOL opj_rdls_save_view(const opj_rdls_view_t *v, const char *raw_name,
                            const char *descr_name, const char *pgm_name,
                            const char *info);

/* ------------------------------------------------------------------------ */
/* Predictors (rdls_pred.c)                                                 */
/* ------------------------------------------------------------------------ */

/**
 * Encoder: chooses (or takes from the configuration) a predictor for each
 * subband of the transformed tile-component, replaces the samples by the
 * prediction residuals and writes the choices to the side file.
 */
OPJ_BOOL opj_rdls_predictors_apply(const opj_rdls_config_t *cfg,
                                   opj_tcd_tilecomp_t *tilec,
                                   OPJ_UINT32 tileno, OPJ_UINT32 compno);

/**
 * Decoder: reads the side file and undoes the prediction in the decoded
 * subbands (numres resolutions, stride is the row stride of tilec->data).
 */
OPJ_BOOL opj_rdls_predictors_undo(const opj_rdls_config_t *cfg,
                                  opj_tcd_tilecomp_t *tilec, OPJ_UINT32 numres,
                                  OPJ_UINT32 stride,
                                  OPJ_UINT32 tileno, OPJ_UINT32 compno);

/**
 * Sum over all subbands of the zero-order entropy (bits) of the transformed
 * tile-component; nbands receives the number of subbands.
 */
double opj_rdls_tile_entropy(const opj_tcd_tilecomp_t *tilec,
                             OPJ_UINT32 numres, OPJ_UINT32 stride,
                             OPJ_UINT32 *nbands);

/* ------------------------------------------------------------------------ */
/* Hooks called from dwt.c                                                  */
/* ------------------------------------------------------------------------ */

/** OPJ_TRUE if OPJ_RDLS_CONFIG is set */
OPJ_BOOL opj_rdls_enabled(void);

/** RDLS replacement of opj_dwt_encode(), reversible 5-3 only */
OPJ_BOOL opj_rdls_encode(opj_tcd_t *p_tcd, opj_tcd_tilecomp_t *tilec);

/** RDLS replacement of opj_dwt_decode(), reversible 5-3 only */
OPJ_BOOL opj_rdls_decode(opj_tcd_t *p_tcd, opj_tcd_tilecomp_t *tilec,
                         OPJ_UINT32 numres);

#endif /* OPJ_RDLS_H */
