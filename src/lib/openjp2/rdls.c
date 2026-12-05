/*
 * RDLS-SS-DWT for OpenJPEG: configuration, split-lifting transform and hooks.
 * See rdls.h and doc/rdls.md.
 *
 * Port of R. Starosolski's patch for IRIS-JP3D 1.1.1 (2D subset).
 */

#include "opj_includes.h"
#include "rdls.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define RDLS_ERR "[RDLS] "

/* ------------------------------------------------------------------------ */
/* Configuration file                                                       */
/* ------------------------------------------------------------------------ */

/* step id of the complementary DWT step (predict <-> update), as in the original */
static const OPJ_INT32 opj_rdls_other_step_id[OPJ_RDLS_NUM_STEPS] =
{ -1, 2, 1, 5, 6, 3, 4, 11, 12, 13, 14, 7, 8, 9, 10 };

static OPJ_BOOL opj_rdls_is_2d_step(OPJ_INT32 id)
{
    return id == OPJ_RDLS_STEP_Y_PREDICT || id == OPJ_RDLS_STEP_Y_UPDATE ||
           id == OPJ_RDLS_STEP_X_PREDICT_L || id == OPJ_RDLS_STEP_X_PREDICT_H ||
           id == OPJ_RDLS_STEP_X_UPDATE_L || id == OPJ_RDLS_STEP_X_UPDATE_H;
}

static OPJ_BOOL opj_rdls_cfg_error(const char *path, const char *msg)
{
    fprintf(stderr, RDLS_ERR "%s: %s\n", path, msg);
    return OPJ_FALSE;
}

static void opj_rdls_cfg_defaults(opj_rdls_config_t *cfg)
{
    OPJ_INT32 l, s;
    memset(cfg, 0, sizeof(*cfg));
    cfg->max_level_denoise = -1;
    for (l = 0; l < OPJ_RDLS_MAX_LEVELS; l++) {
        for (s = 0; s < OPJ_RDLS_NUM_STEPS; s++) {
            cfg->transf_params[l][s][OPJ_RDLS_P_ID] = s;
            cfg->step_do[l][s] = 1;
        }
    }
}

static OPJ_BOOL opj_rdls_read_int(FILE *f, OPJ_INT32 *v)
{
    int x;
    if (fscanf(f, "%d", &x) != 1) {
        return OPJ_FALSE;
    }
    *v = (OPJ_INT32)x;
    return OPJ_TRUE;
}

/* reads nlev levels of the given table (params!=0: transf_params) */
static OPJ_BOOL opj_rdls_read_levels(FILE *f, opj_rdls_config_t *cfg,
                                     OPJ_INT32 nlev, OPJ_BOOL params)
{
    OPJ_INT32 l, s, p;
    for (l = 0; l < nlev; l++) {
        for (s = 0; s < OPJ_RDLS_NUM_STEPS; s++) {
            if (params) {
                for (p = 0; p < OPJ_RDLS_NUM_PARAMS; p++) {
                    if (!opj_rdls_read_int(f, &cfg->transf_params[l][s][p])) {
                        return OPJ_FALSE;
                    }
                }
            } else if (!opj_rdls_read_int(f, &cfg->step_do[l][s])) {
                return OPJ_FALSE;
            }
        }
    }
    return OPJ_TRUE;
}

static void opj_rdls_copy_level0(opj_rdls_config_t *cfg, OPJ_BOOL params)
{
    OPJ_INT32 l;
    for (l = 1; l < OPJ_RDLS_MAX_LEVELS; l++) {
        if (params) {
            memcpy(cfg->transf_params[l], cfg->transf_params[0],
                   sizeof(cfg->transf_params[0]));
        } else {
            memcpy(cfg->step_do[l], cfg->step_do[0], sizeof(cfg->step_do[0]));
        }
    }
}

static OPJ_BOOL opj_rdls_cfg_parse(FILE *f, const char *path,
                                   opj_rdls_config_t *cfg)
{
    OPJ_INT32 cmd = 0, n, i;
    OPJ_BOOL done = OPJ_FALSE;

    while (!done) {
        if (!opj_rdls_read_int(f, &cmd)) {
            return opj_rdls_cfg_error(path, "unexpected end of file or bad data");
        }
        switch (cmd) {
        case 1001:
            if (!opj_rdls_read_int(f, &cfg->max_level_denoise)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1002:
            if (!opj_rdls_read_int(f, &cfg->fdwt_output_save)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1003:
            if (!opj_rdls_read_int(f, &cfg->idwt_input_save)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1004:
            if (!opj_rdls_read_int(f, &cfg->fdwt_calc_entropy)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1005:
            if (!opj_rdls_read_int(f, &cfg->fdwt_entropy_predictor)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1010:
        case 1020:
            if (!opj_rdls_read_levels(f, cfg, OPJ_RDLS_MAX_LEVELS, cmd == 1010)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1011:
        case 1021:
            if (!opj_rdls_read_levels(f, cfg, 1, cmd == 1011)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            opj_rdls_copy_level0(cfg, cmd == 1011);
            break;
        case 1012:
        case 1022:
            if (!opj_rdls_read_int(f, &n) || n < 0 || n > OPJ_RDLS_MAX_LEVELS ||
                    !opj_rdls_read_levels(f, cfg, n, cmd == 1012)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1030:
            if (!opj_rdls_read_int(f, &cfg->find_or_use_predictors)) {
                return opj_rdls_cfg_error(path, "bad data");
            }
            break;
        case 1031:
            for (i = 0; i < OPJ_RDLS_NUM_FIXED; i++) {
                if (!opj_rdls_read_int(f, &cfg->is_predictor_fixed[i])) {
                    return opj_rdls_cfg_error(path, "bad data");
                }
            }
            for (i = 0; i < OPJ_RDLS_NUM_FIXED; i++) {
                if (!opj_rdls_read_int(f, &cfg->fixed_predictor[i])) {
                    return opj_rdls_cfg_error(path, "bad data");
                }
            }
            break;
        case 9999:
            done = OPJ_TRUE;
            break;
        default:
            return opj_rdls_cfg_error(path, "unknown command");
        }
    }
    return OPJ_TRUE;
}

static OPJ_BOOL opj_rdls_cfg_validate(const char *path, opj_rdls_config_t *cfg)
{
    OPJ_INT32 l, s, i;

    if ((cfg->fdwt_output_save & ~1) || (cfg->idwt_input_save & ~1) ||
            (cfg->fdwt_calc_entropy & ~1) || (cfg->find_or_use_predictors & ~1)) {
        return opj_rdls_cfg_error(path,
                                  "1002, 1003, 1004 and 1030 accept only 0 or 1");
    }
    if (cfg->fdwt_entropy_predictor != 0) {
        return opj_rdls_cfg_error(path, "1005 (entropy predictor) must be 0");
    }
    for (l = 0; l < OPJ_RDLS_MAX_LEVELS; l++) {
        for (s = 1; s < OPJ_RDLS_NUM_STEPS; s++) {
            OPJ_INT32 tt = cfg->transf_params[l][s][OPJ_RDLS_P_TT];
            if (cfg->step_do[l][s] != 0 && cfg->step_do[l][s] != 1) {
                return opj_rdls_cfg_error(path, "step flags must be 0 or 1");
            }
            if (cfg->transf_params[l][s][OPJ_RDLS_P_ID] != s) {
                return opj_rdls_cfg_error(path,
                                          "first column of transfParams must be the step id");
            }
            if (tt != OPJ_RDLS_TT_NONE && tt != OPJ_RDLS_TT_SKIP_STEP &&
                    tt != OPJ_RDLS_TT_SKIP_PAIR && !opj_rdls_find_denoiser(tt)) {
                return opj_rdls_cfg_error(path, "unknown filter type (tt)");
            }
            if (opj_rdls_is_2d_step(s) && l <= cfg->max_level_denoise &&
                    opj_rdls_find_denoiser(tt) && opj_rdls_find_denoiser(tt)->external &&
                    !opj_rdls_external_allowed()) {
                return opj_rdls_cfg_error(path,
                                          "external filters (tt 11..14) need " OPJ_RDLS_ENV_ALLOW_EXTERNAL "=1");
            }
        }
    }
    for (i = 0; i < OPJ_RDLS_NUM_FIXED; i++) {
        if (cfg->is_predictor_fixed[i] && !cfg->find_or_use_predictors) {
            return opj_rdls_cfg_error(path,
                                      "fixed predictor set but predictors (1030) are off");
        }
        if (cfg->fixed_predictor[i] && !cfg->is_predictor_fixed[i]) {
            return opj_rdls_cfg_error(path, "predictor value for a non-fixed subband");
        }
        if (cfg->fixed_predictor[i] < 0 ||
                cfg->fixed_predictor[i] >= OPJ_RDLS_NUM_PREDICTORS) {
            return opj_rdls_cfg_error(path,
                                      "predictor not available in 2D (allowed: 0..4)");
        }
    }
    /* tt 100 / 101 are turned into step flags */
    for (l = 0; l < OPJ_RDLS_MAX_LEVELS; l++) {
        for (s = 0; s < OPJ_RDLS_NUM_STEPS; s++) {
            OPJ_INT32 tt = cfg->transf_params[l][s][OPJ_RDLS_P_TT];
            if (tt == OPJ_RDLS_TT_SKIP_STEP) {
                cfg->step_do[l][s] = 0;
            } else if (tt == OPJ_RDLS_TT_SKIP_PAIR) {
                cfg->step_do[l][s] = 0;
                cfg->step_do[l][opj_rdls_other_step_id[s]] = 0;
            }
        }
    }
    return OPJ_TRUE;
}

static OPJ_BOOL opj_rdls_cfg_load(opj_rdls_config_t *cfg)
{
    const char *path = getenv(OPJ_RDLS_ENV_CONFIG);
    FILE *f;
    OPJ_BOOL ok;

    opj_rdls_cfg_defaults(cfg);
    if (!path || !*path) {
        return opj_rdls_cfg_error("(" OPJ_RDLS_ENV_CONFIG ")", "not set");
    }
    f = fopen(path, "rt");
    if (!f) {
        return opj_rdls_cfg_error(path, "cannot open configuration file");
    }
    ok = opj_rdls_cfg_parse(f, path, cfg);
    fclose(f);
    return ok && opj_rdls_cfg_validate(path, cfg);
}

OPJ_BOOL opj_rdls_enabled(void)
{
    const char *path = getenv(OPJ_RDLS_ENV_CONFIG);
    return path != NULL && *path != '\0';
}

/* ------------------------------------------------------------------------ */
/* Split lifting transform                                                  */
/* ------------------------------------------------------------------------ */

typedef struct {
    const opj_rdls_config_t *cfg;
    OPJ_UINT32 tileno, compno, tw, th;
    OPJ_INT32 level;        /* 0 = finest */
    OPJ_BOOL forward;
    OPJ_INT32 *dense;       /* denoiser output */
    size_t dense_cap;       /* in samples */
    OPJ_INT32 *tmp;         /* one line */
} opj_rdls_ctx_t;

/* A set of parallel 1-D lines undergoing the same pair of lifting steps */
typedef struct {
    OPJ_INT32 *base;        /* first sample of the first line */
    ptrdiff_t es;           /* distance between samples of a line */
    ptrdiff_t lp;           /* distance between lines */
    OPJ_UINT32 nlines, len, sn, cas;
    OPJ_BOOL cols;          /* lines are image columns (vertical pass) */
    OPJ_INT32 id[2];        /* step ids: [0] predict, [1] update */
} opj_rdls_group_t;

static OPJ_INT32 opj_rdls_effective_tt(const opj_rdls_ctx_t *c, OPJ_INT32 id)
{
    if (c->level > c->cfg->max_level_denoise) {
        return OPJ_RDLS_TT_NONE;
    }
    return c->cfg->transf_params[c->level][id][OPJ_RDLS_P_TT];
}

static ptrdiff_t opj_rdls_clamp(ptrdiff_t v, ptrdiff_t n)
{
    return v < 0 ? 0 : (v > n - 1 ? n - 1 : v);
}

/*
 * One lifting step on all lines of the group.
 * which: 0 = prediction (H from L), 1 = update (L from H).
 * Forward data is interleaved (L at cas+2i, H at 1-cas+2k); inverse data is
 * in the Mallat layout (L at i, H at sn+k).
 * The values read by the step are either the samples themselves or their
 * denoised version (never written back), see the denoiser interface.
 */
static OPJ_BOOL opj_rdls_step(opj_rdls_ctx_t *c, const opj_rdls_group_t *g,
                              OPJ_UINT32 which)
{
    const OPJ_BOOL upd = which != 0;
    const OPJ_INT32 id = g->id[which];
    const ptrdiff_t sn = (ptrdiff_t)g->sn;
    const ptrdiff_t dn = (ptrdiff_t)(g->len - g->sn);
    const ptrdiff_t cas = (ptrdiff_t)g->cas;
    const ptrdiff_t lb = c->forward ? cas : 0;
    const ptrdiff_t ls = c->forward ? 2 : 1;
    const ptrdiff_t hb = c->forward ? 1 - cas : sn;
    const ptrdiff_t hs = ls;
    const ptrdiff_t sb = upd ? hb : lb, ss = upd ? hs : ls;   /* source band */
    const ptrdiff_t tb = upd ? lb : hb, ts = upd ? ls : hs;   /* target band */
    const ptrdiff_t nsrc = upd ? dn : sn, ntgt = upd ? sn : dn;
    const ptrdiff_t off = upd ? (cas ? 0 : -1) : (cas ? -1 : 0);
    const OPJ_INT32 rnd = upd ? 2 : 0;
    const OPJ_UINT32 shift = upd ? 2U : 1U;
    const OPJ_BOOL add = (upd == c->forward);
    const OPJ_INT32 tt = opj_rdls_effective_tt(c, id);
    const opj_rdls_denoiser_t *den = tt ? opj_rdls_find_denoiser(tt) : NULL;
    const OPJ_INT32 *dense = NULL;
    OPJ_UINT32 nx = 0, line;
    ptrdiff_t k;

    if (den && den->apply) {
        opj_rdls_view_t view;
        opj_rdls_step_t st;
        size_t need;

        view.p = g->base + sb * g->es;
        if (g->cols) {
            view.nx = g->nlines;
            view.ny = (OPJ_UINT32)nsrc;
            view.sx = g->lp;
            view.sy = ss * g->es;
        } else {
            view.nx = (OPJ_UINT32)nsrc;
            view.ny = g->nlines;
            view.sx = ss * g->es;
            view.sy = g->lp;
        }
        nx = view.nx;
        need = (size_t)view.nx * view.ny;
        if (need > c->dense_cap) {
            OPJ_INT32 *p = (OPJ_INT32*)opj_realloc(c->dense, need * sizeof(OPJ_INT32));
            if (!p) {
                fprintf(stderr, RDLS_ERR "out of memory\n");
                return OPJ_FALSE;
            }
            c->dense = p;
            c->dense_cap = need;
        }
        st.tileno = c->tileno;
        st.compno = c->compno;
        st.tile_w = c->tw;
        st.tile_h = c->th;
        st.level = c->level;
        st.step_id = id;
        st.forward = c->forward;
        st.params = c->cfg->transf_params[c->level][id];
        if (!den->apply(&view, c->dense, &st)) {
            fprintf(stderr, RDLS_ERR "filter '%s' failed (level %d, step %d)\n",
                    den->name, c->level, id);
            return OPJ_FALSE;
        }
        dense = c->dense;
    }

    for (line = 0; line < g->nlines; line++) {
        OPJ_INT32 *ln = g->base + (ptrdiff_t)line * g->lp;
        const OPJ_INT32 *src;
        ptrdiff_t sstr;

        if (dense) {
            src = g->cols ? dense + line : dense + (size_t)line * nx;
            sstr = g->cols ? (ptrdiff_t)nx : 1;
        } else {
            src = ln + sb * g->es;
            sstr = ss * g->es;
        }
        for (k = 0; k < ntgt; k++) {
            const ptrdiff_t a = opj_rdls_clamp(k + off, nsrc);
            const ptrdiff_t b = opj_rdls_clamp(k + off + 1, nsrc);
            const OPJ_INT32 v = (src[a * sstr] + src[b * sstr] + rnd) >> shift;
            OPJ_INT32 *t = ln + (tb + ts * k) * g->es;
            if (add) {
                *t += v;
            } else {
                *t -= v;
            }
        }
    }
    return OPJ_TRUE;
}

/* natural interleaved <-> Mallat (L first) layout of every line */
static void opj_rdls_reorder(opj_rdls_ctx_t *c, const opj_rdls_group_t *g)
{
    const ptrdiff_t len = (ptrdiff_t)g->len, sn = (ptrdiff_t)g->sn;
    const ptrdiff_t cas = (ptrdiff_t)g->cas;
    OPJ_UINT32 line;
    ptrdiff_t j;

    for (line = 0; line < g->nlines; line++) {
        OPJ_INT32 *ln = g->base + (ptrdiff_t)line * g->lp;
        for (j = 0; j < len; j++) {
            c->tmp[j] = ln[j * g->es];
        }
        if (c->forward) {
            for (j = 0; j < sn; j++) {
                ln[j * g->es] = c->tmp[cas + 2 * j];
            }
            for (j = 0; j < len - sn; j++) {
                ln[(sn + j) * g->es] = c->tmp[1 - cas + 2 * j];
            }
        } else {
            for (j = 0; j < sn; j++) {
                ln[(cas + 2 * j) * g->es] = c->tmp[j];
            }
            for (j = 0; j < len - sn; j++) {
                ln[(1 - cas + 2 * j) * g->es] = c->tmp[sn + j];
            }
        }
    }
}

/* Lines of length 1: the stock transform scales a lone H sample by 2 */
static void opj_rdls_single(const opj_rdls_ctx_t *c, const opj_rdls_group_t *g)
{
    OPJ_UINT32 line;
    if (g->cas != 1) {
        return;
    }
    for (line = 0; line < g->nlines; line++) {
        OPJ_INT32 *p = g->base + (ptrdiff_t)line * g->lp;
        *p = c->forward ? *p * 2 : *p / 2;
    }
}

static OPJ_BOOL opj_rdls_group(opj_rdls_ctx_t *c, const opj_rdls_group_t *g)
{
    const OPJ_BOOL do_a = c->cfg->step_do[c->level][g->id[0]] != 0;
    const OPJ_BOOL do_b = c->cfg->step_do[c->level][g->id[1]] != 0;

    /* with both steps skipped the lines stay untouched, also interleaved */
    if (g->nlines == 0 || g->len == 0 || (!do_a && !do_b)) {
        return OPJ_TRUE;
    }
    if (g->len == 1) {
        opj_rdls_single(c, g);
        return OPJ_TRUE;
    }
    if (c->forward) {
        if ((do_a && !opj_rdls_step(c, g, 0)) || (do_b && !opj_rdls_step(c, g, 1))) {
            return OPJ_FALSE;
        }
    } else if ((do_b && !opj_rdls_step(c, g, 1)) ||
               (do_a && !opj_rdls_step(c, g, 0))) {
        return OPJ_FALSE;
    }
    opj_rdls_reorder(c, g);
    return OPJ_TRUE;
}

/* the three groups of one decomposition level: Y pass, X pass in L_y rows and
 * X pass in H_y rows */
static void opj_rdls_make_groups(opj_rdls_group_t g[3], OPJ_INT32 *data,
                                 OPJ_UINT32 stride,
                                 const opj_tcd_resolution_t *cur,
                                 const opj_tcd_resolution_t *last)
{
    const OPJ_UINT32 rw = (OPJ_UINT32)(cur->x1 - cur->x0);
    const OPJ_UINT32 rh = (OPJ_UINT32)(cur->y1 - cur->y0);
    const OPJ_UINT32 rw1 = (OPJ_UINT32)(last->x1 - last->x0);
    const OPJ_UINT32 rh1 = (OPJ_UINT32)(last->y1 - last->y0);

    g[0].base = data;
    g[0].es = (ptrdiff_t)stride;
    g[0].lp = 1;
    g[0].nlines = rw;
    g[0].len = rh;
    g[0].sn = rh1;
    g[0].cas = (OPJ_UINT32)(cur->y0 & 1);
    g[0].cols = OPJ_TRUE;
    g[0].id[0] = OPJ_RDLS_STEP_Y_PREDICT;
    g[0].id[1] = OPJ_RDLS_STEP_Y_UPDATE;

    g[1].base = data;
    g[1].es = 1;
    g[1].lp = (ptrdiff_t)stride;
    g[1].nlines = rh1;
    g[1].len = rw;
    g[1].sn = rw1;
    g[1].cas = (OPJ_UINT32)(cur->x0 & 1);
    g[1].cols = OPJ_FALSE;
    g[1].id[0] = OPJ_RDLS_STEP_X_PREDICT_L;
    g[1].id[1] = OPJ_RDLS_STEP_X_UPDATE_L;

    g[2] = g[1];
    g[2].base = data + (size_t)rh1 * stride;
    g[2].nlines = rh - rh1;
    g[2].id[0] = OPJ_RDLS_STEP_X_PREDICT_H;
    g[2].id[1] = OPJ_RDLS_STEP_X_UPDATE_H;
}

/* ------------------------------------------------------------------------ */
/* Debug dumps and entropy diagnostics                                      */
/* ------------------------------------------------------------------------ */

static void opj_rdls_dump_tile(const opj_rdls_config_t *cfg,
                               const opj_tcd_tilecomp_t *tilec, OPJ_UINT32 w,
                               OPJ_UINT32 h, OPJ_UINT32 stride,
                               const char *tag, OPJ_UINT32 tileno,
                               OPJ_UINT32 compno)
{
    char raw[128], descr[128], pgm[128], info[128];
    opj_rdls_view_t v;

    (void)cfg;
    v.p = tilec->data;
    v.nx = w;
    v.ny = h;
    v.sx = 1;
    v.sy = (ptrdiff_t)stride;
    snprintf(raw, sizeof(raw), "%s_t%u_c%u.raw", tag, tileno, compno);
    snprintf(descr, sizeof(descr), "%s_t%u_c%u.descr", tag, tileno, compno);
    snprintf(pgm, sizeof(pgm), "%s_t%u_c%u.PGM", tag, tileno, compno);
    snprintf(info, sizeof(info), "%s of tile %u component %u", tag, tileno, compno);
    if (!opj_rdls_save_view(&v, raw, descr, pgm, info)) {
        fprintf(stderr, RDLS_ERR "cannot write dump %s\n", raw);
    }
}

static void opj_rdls_write_entropy(const opj_tcd_tilecomp_t *tilec,
                                   OPJ_UINT32 stride, OPJ_UINT32 tileno,
                                   OPJ_UINT32 compno)
{
    char name[128];
    OPJ_UINT32 nbands = 0;
    double h0 = opj_rdls_tile_entropy(tilec, tilec->numresolutions, stride,
                                      &nbands);
    FILE *f;

    snprintf(name, sizeof(name), "FDWTtransformed_t%u_c%u.H0", tileno, compno);
    f = fopen(name, "wt");
    if (!f) {
        fprintf(stderr, RDLS_ERR "cannot write %s\n", name);
        return;
    }
    fprintf(f, "%.0f (H0, bits), predictor: 0 subbands: %u\n\n", ceil(h0), nbands);
    fclose(f);
}

/* ------------------------------------------------------------------------ */
/* Hooks                                                                    */
/* ------------------------------------------------------------------------ */

static void opj_rdls_ctx_init(opj_rdls_ctx_t *c, const opj_rdls_config_t *cfg,
                              const opj_tcd_t *tcd,
                              const opj_tcd_tilecomp_t *tilec, OPJ_BOOL fwd)
{
    memset(c, 0, sizeof(*c));
    c->cfg = cfg;
    c->tileno = tcd->tcd_tileno;
    c->compno = tilec->compno;
    c->tw = (OPJ_UINT32)(tilec->x1 - tilec->x0);
    c->th = (OPJ_UINT32)(tilec->y1 - tilec->y0);
    c->forward = fwd;
}

OPJ_BOOL opj_rdls_encode(opj_tcd_t *p_tcd, opj_tcd_tilecomp_t *tilec)
{
    opj_rdls_config_t cfg;
    opj_rdls_ctx_t c;
    const OPJ_UINT32 nlev = tilec->numresolutions - 1U;
    OPJ_UINT32 i;
    OPJ_BOOL ok = OPJ_TRUE;

    if (!opj_rdls_cfg_load(&cfg)) {
        return OPJ_FALSE;
    }
    if (nlev > OPJ_RDLS_MAX_LEVELS) {
        fprintf(stderr, RDLS_ERR "at most %d decomposition levels are supported "
                "(use -n %d or less)\n", OPJ_RDLS_MAX_LEVELS,
                OPJ_RDLS_MAX_LEVELS + 1);
        return OPJ_FALSE;
    }
    if (cfg.find_or_use_predictors &&
            p_tcd->tcp->tccps[tilec->compno].numgbits < 3) {
        fprintf(stderr, RDLS_ERR "predictors (1030) need 3 guard bits "
                "(opj_compress -GuardBits 3)\n");
        return OPJ_FALSE;
    }
    opj_rdls_ctx_init(&c, &cfg, p_tcd, tilec, OPJ_TRUE);
    if (c.tw == 0 || c.th == 0) {
        return OPJ_TRUE;
    }
    c.tmp = (OPJ_INT32*)opj_malloc((size_t)(c.tw > c.th ? c.tw : c.th) *
                                   sizeof(OPJ_INT32));
    if (!c.tmp) {
        return OPJ_FALSE;
    }
    for (i = 0; ok && i < nlev; i++) {
        opj_rdls_group_t g[3];
        c.level = (OPJ_INT32)i;
        opj_rdls_make_groups(g, tilec->data, c.tw,
                             tilec->resolutions + nlev - i,
                             tilec->resolutions + nlev - i - 1);
        ok = opj_rdls_group(&c, &g[0]) && opj_rdls_group(&c, &g[1]) &&
             opj_rdls_group(&c, &g[2]);
    }
    if (ok && cfg.fdwt_output_save) {
        opj_rdls_dump_tile(&cfg, tilec, c.tw, c.th, c.tw, "FDWTtransformed",
                           c.tileno, c.compno);
    }
    if (ok && cfg.find_or_use_predictors) {
        ok = opj_rdls_predictors_apply(&cfg, tilec, c.tileno, c.compno);
    }
    if (ok && cfg.fdwt_calc_entropy) {
        opj_rdls_write_entropy(tilec, c.tw, c.tileno, c.compno);
    }
    opj_free(c.tmp);
    opj_free(c.dense);
    return ok;
}

OPJ_BOOL opj_rdls_decode(opj_tcd_t *p_tcd, opj_tcd_tilecomp_t *tilec,
                         OPJ_UINT32 numres)
{
    opj_rdls_config_t cfg;
    opj_rdls_ctx_t c;
    const OPJ_UINT32 nlev = tilec->numresolutions - 1U;
    const opj_tcd_resolution_t *top;
    OPJ_UINT32 w, h, r;
    OPJ_BOOL ok = OPJ_TRUE;

    if (!opj_rdls_cfg_load(&cfg)) {
        return OPJ_FALSE;
    }
    if (!p_tcd->whole_tile_decoding) {
        fprintf(stderr, RDLS_ERR "decoding of an image area (-d) is not supported\n");
        return OPJ_FALSE;
    }
    if (nlev > OPJ_RDLS_MAX_LEVELS) {
        fprintf(stderr, RDLS_ERR "at most %d decomposition levels are supported\n",
                OPJ_RDLS_MAX_LEVELS);
        return OPJ_FALSE;
    }
    opj_rdls_ctx_init(&c, &cfg, p_tcd, tilec, OPJ_FALSE);
    top = tilec->resolutions + tilec->minimum_num_resolutions - 1;
    w = (OPJ_UINT32)(top->x1 - top->x0);
    h = (OPJ_UINT32)(top->y1 - top->y0);
    if (w == 0 || h == 0) {
        return OPJ_TRUE;
    }
    if (cfg.find_or_use_predictors &&
            !opj_rdls_predictors_undo(&cfg, tilec, numres, w, c.tileno, c.compno)) {
        return OPJ_FALSE;
    }
    if (cfg.idwt_input_save) {
        opj_rdls_dump_tile(&cfg, tilec, w, h, w, "IDWTuntransformed", c.tileno,
                           c.compno);
    }
    c.tmp = (OPJ_INT32*)opj_malloc((size_t)(w > h ? w : h) * sizeof(OPJ_INT32));
    if (!c.tmp) {
        return OPJ_FALSE;
    }
    for (r = 1; ok && r < numres; r++) {
        opj_rdls_group_t g[3];
        c.level = (OPJ_INT32)(nlev - r);
        opj_rdls_make_groups(g, tilec->data, w, tilec->resolutions + r,
                             tilec->resolutions + r - 1);
        ok = opj_rdls_group(&c, &g[1]) && opj_rdls_group(&c, &g[2]) &&
             opj_rdls_group(&c, &g[0]);
    }
    opj_free(c.tmp);
    opj_free(c.dense);
    return ok;
}
