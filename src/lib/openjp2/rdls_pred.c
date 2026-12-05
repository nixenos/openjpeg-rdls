/*
 * RDLS-SS-DWT for OpenJPEG: subband predictors (2D), zero-order entropy
 * estimation and the predictor side file.
 *
 * Predictors: 0 none, 1 left, 2 upper, 3 (left+upper)>>1,
 *             4 MED(left, upper, left+upper-upper_left).
 * The coefficients of every subband of the transformed tile-component are
 * replaced by the prediction residuals; the predictor of each subband is
 * stored in <prefix>_t<tile>_c<comp>.dat (the original used one global file).
 */

#include "opj_includes.h"
#include "rdls.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define RDLS_ERR "[RDLS] "
/* histogram entropy is used up to this range of values, sorting above it */
#define OPJ_RDLS_MAX_HISTOGRAM (1LL << 24)

typedef struct {
    OPJ_UINT32 x0, x1, y0, y1;  /* rectangle in the data array of the tile-component */
    OPJ_UINT32 res;             /* resolution the band belongs to (LL: 0) */
} opj_rdls_band_t;

/*
 * Lists the subbands in the order of the original (final subband ids): finest
 * level first with HL, LH, HH; the LL band comes first at the coarsest level.
 */
static OPJ_UINT32 opj_rdls_list_bands(const opj_tcd_tilecomp_t *tilec,
                                      opj_rdls_band_t *b)
{
    const OPJ_UINT32 nlev = tilec->numresolutions - 1U;
    OPJ_UINT32 n = 0, lev;

    if (nlev == 0) {
        const opj_tcd_resolution_t *r = tilec->resolutions;
        b[n].x0 = 0;
        b[n].x1 = (OPJ_UINT32)(r->x1 - r->x0);
        b[n].y0 = 0;
        b[n].y1 = (OPJ_UINT32)(r->y1 - r->y0);
        b[n++].res = 0;
        return n;
    }
    for (lev = 0; lev < nlev; lev++) {
        const opj_tcd_resolution_t *cur = tilec->resolutions + nlev - lev;
        const opj_tcd_resolution_t *last = cur - 1;
        const OPJ_UINT32 ex = (OPJ_UINT32)(cur->x1 - cur->x0);
        const OPJ_UINT32 ey = (OPJ_UINT32)(cur->y1 - cur->y0);
        const OPJ_UINT32 mx = (OPJ_UINT32)(last->x1 - last->x0);
        const OPJ_UINT32 my = (OPJ_UINT32)(last->y1 - last->y0);
        const OPJ_UINT32 r = nlev - lev;

        if (lev == nlev - 1) {
            b[n].x0 = 0;
            b[n].x1 = mx;
            b[n].y0 = 0;
            b[n].y1 = my;
            b[n++].res = 0;
        }
        b[n].x0 = mx;
        b[n].x1 = ex;
        b[n].y0 = 0;
        b[n].y1 = my;
        b[n++].res = r;          /* HL */
        b[n].x0 = 0;
        b[n].x1 = mx;
        b[n].y0 = my;
        b[n].y1 = ey;
        b[n++].res = r;          /* LH */
        b[n].x0 = mx;
        b[n].x1 = ex;
        b[n].y0 = my;
        b[n].y1 = ey;
        b[n++].res = r;          /* HH */
    }
    return n;
}

/* ------------------------------------------------------------------------ */
/* Entropy                                                                  */
/* ------------------------------------------------------------------------ */

static int opj_rdls_cmp_int(const void *a, const void *b)
{
    const OPJ_INT32 x = *(const OPJ_INT32*)a, y = *(const OPJ_INT32*)b;
    return (x > y) - (x < y);
}

/* zero-order entropy (bits) of a w x h block of samples */
static double opj_rdls_block_entropy(const OPJ_INT32 *p, ptrdiff_t stride,
                                     OPJ_UINT32 w, OPJ_UINT32 h)
{
    const double n = (double)w * (double)h;
    const double inv_log2 = 1.0 / log(2.0);
    OPJ_INT32 mn, mx;
    OPJ_UINT32 x, y;
    double h0 = 0.0;
    long long range;

    if (w == 0 || h == 0) {
        return 0.0;
    }
    mn = mx = p[0];
    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            const OPJ_INT32 s = p[(ptrdiff_t)y * stride + (ptrdiff_t)x];
            mn = s < mn ? s : mn;
            mx = s > mx ? s : mx;
        }
    }
    range = (long long)mx - mn + 1;
    if (range <= OPJ_RDLS_MAX_HISTOGRAM) {
        OPJ_UINT32 *tab = (OPJ_UINT32*)opj_calloc((size_t)range, sizeof(OPJ_UINT32));
        long long i;
        if (!tab) {
            return -1.0;
        }
        for (y = 0; y < h; y++) {
            for (x = 0; x < w; x++) {
                tab[(long long)p[(ptrdiff_t)y * stride + (ptrdiff_t)x] - mn]++;
            }
        }
        for (i = 0; i < range; i++) {
            if (tab[i]) {
                h0 -= (double)tab[i] * log((double)tab[i] / n) * inv_log2;
            }
        }
        opj_free(tab);
    } else {
        OPJ_INT32 *v = (OPJ_INT32*)opj_malloc((size_t)w * h * sizeof(OPJ_INT32));
        size_t i, k = 0, total = (size_t)w * h;
        if (!v) {
            return -1.0;
        }
        for (y = 0; y < h; y++) {
            for (x = 0; x < w; x++) {
                v[k++] = p[(ptrdiff_t)y * stride + (ptrdiff_t)x];
            }
        }
        qsort(v, total, sizeof(OPJ_INT32), opj_rdls_cmp_int);
        for (i = 0; i < total;) {
            size_t j = i;
            while (j < total && v[j] == v[i]) {
                j++;
            }
            h0 -= (double)(j - i) * log((double)(j - i) / n) * inv_log2;
            i = j;
        }
        opj_free(v);
    }
    return h0;
}

double opj_rdls_tile_entropy(const opj_tcd_tilecomp_t *tilec,
                             OPJ_UINT32 numres, OPJ_UINT32 stride,
                             OPJ_UINT32 *nbands)
{
    opj_rdls_band_t b[OPJ_RDLS_NUM_FIXED];
    const OPJ_UINT32 n = opj_rdls_list_bands(tilec, b);
    double sum = 0.0;
    OPJ_UINT32 i, used = 0;

    for (i = 0; i < n; i++) {
        double e;
        if (b[i].res >= numres) {
            continue;
        }
        e = opj_rdls_block_entropy(tilec->data + (size_t)b[i].y0 * stride + b[i].x0,
                                   (ptrdiff_t)stride, b[i].x1 - b[i].x0,
                                   b[i].y1 - b[i].y0);
        sum += e < 0.0 ? 0.0 : e;
        used++;
    }
    *nbands = used;
    return sum;
}

/* ------------------------------------------------------------------------ */
/* Predictors                                                               */
/* ------------------------------------------------------------------------ */

/* Predictor actually used at [interior, left column, top row, corner] */
static const OPJ_INT32 opj_rdls_border_pred[OPJ_RDLS_NUM_PREDICTORS][4] = {
    { 0, 0, 0, 0 },
    { 1, 2, 1, 0 },
    { 2, 2, 1, 0 },
    { 3, 2, 1, 0 },
    { 4, 2, 1, 0 }
};

static OPJ_INT32 opj_rdls_median3(OPJ_INT32 a, OPJ_INT32 b, OPJ_INT32 c)
{
    const OPJ_INT32 mn = a < b ? a : b, mx = a > b ? a : b;
    const OPJ_INT32 m = mx < c ? mx : c;
    return mn > m ? mn : m;
}

/* prediction of sample (x,y) of the block starting at p */
static OPJ_INT32 opj_rdls_predict(const OPJ_INT32 *p, ptrdiff_t stride,
                                  OPJ_UINT32 x, OPJ_UINT32 y, OPJ_INT32 pred)
{
    const OPJ_INT32 idx = (y == 0 ? 2 : 0) | (x == 0 ? 1 : 0);
    const OPJ_INT32 *s = p + (ptrdiff_t)y * stride + (ptrdiff_t)x;

    switch (opj_rdls_border_pred[pred][idx]) {
    case 1:
        return s[-1];
    case 2:
        return s[-stride];
    case 3:
        return (s[-1] + s[-stride]) >> 1;
    case 4:
        return opj_rdls_median3(s[-1], s[-stride],
                                s[-1] + s[-stride] - s[-stride - 1]);
    default:
        return 0;
    }
}

/* residuals of the block into the dense array dst */
static void opj_rdls_residuals(const OPJ_INT32 *p, ptrdiff_t stride,
                               OPJ_UINT32 w, OPJ_UINT32 h, OPJ_INT32 pred,
                               OPJ_INT32 *dst)
{
    OPJ_UINT32 x, y;
    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            dst[(size_t)y * w + x] = p[(ptrdiff_t)y * stride + (ptrdiff_t)x] -
                                     opj_rdls_predict(p, stride, x, y, pred);
        }
    }
}

/* in place, in raster order, so that the used neighbours are already restored */
static void opj_rdls_undo(OPJ_INT32 *p, ptrdiff_t stride, OPJ_UINT32 w,
                          OPJ_UINT32 h, OPJ_INT32 pred)
{
    OPJ_UINT32 x, y;
    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            p[(ptrdiff_t)y * stride + (ptrdiff_t)x] +=
                opj_rdls_predict(p, stride, x, y, pred);
        }
    }
}

static void opj_rdls_side_name(char *name, size_t size, OPJ_UINT32 tileno,
                               OPJ_UINT32 compno)
{
    const char *prefix = getenv(OPJ_RDLS_ENV_PRED_PREFIX);
    snprintf(name, size, "%s_t%u_c%u.dat",
             (prefix && *prefix) ? prefix : "__RS__predictors", tileno, compno);
}

OPJ_BOOL opj_rdls_predictors_apply(const opj_rdls_config_t *cfg,
                                   opj_tcd_tilecomp_t *tilec,
                                   OPJ_UINT32 tileno, OPJ_UINT32 compno)
{
    const OPJ_UINT32 tw = (OPJ_UINT32)(tilec->x1 - tilec->x0);
    const OPJ_UINT32 th = (OPJ_UINT32)(tilec->y1 - tilec->y0);
    const OPJ_UINT32 nlev = tilec->numresolutions - 1U;
    opj_rdls_band_t b[OPJ_RDLS_NUM_FIXED];
    const OPJ_UINT32 n = opj_rdls_list_bands(tilec, b);
    OPJ_INT32 *tmp;
    char name[256];
    FILE *f;
    OPJ_UINT32 i;
    OPJ_BOOL ok = OPJ_TRUE;

    opj_rdls_side_name(name, sizeof(name), tileno, compno);
    f = fopen(name, "wt");
    if (!f) {
        fprintf(stderr, RDLS_ERR "cannot write %s\n", name);
        return OPJ_FALSE;
    }
    tmp = (OPJ_INT32*)opj_malloc((size_t)tw * th * sizeof(OPJ_INT32));
    if (!tmp) {
        fclose(f);
        return OPJ_FALSE;
    }
    fprintf(f, "Predictors for %u levels in X,Y and 0 levels in Z of volume %u %u 1",
            nlev, tw, th);

    for (i = 0; ok && i < n; i++) {
        OPJ_INT32 *p = tilec->data + (size_t)b[i].y0 * tw + b[i].x0;
        const OPJ_UINT32 w = b[i].x1 - b[i].x0, h = b[i].y1 - b[i].y0;
        OPJ_INT32 best = 0, pred;
        long long best_size = 0;

        if (cfg->is_predictor_fixed[i]) {
            best = cfg->fixed_predictor[i];
        } else {
            for (pred = 0; pred < OPJ_RDLS_NUM_PREDICTORS; pred++) {
                double e;
                long long size;
                opj_rdls_residuals(p, (ptrdiff_t)tw, w, h, pred, tmp);
                e = opj_rdls_block_entropy(tmp, (ptrdiff_t)w, w, h);
                if (e < 0.0) {
                    ok = OPJ_FALSE;
                    break;
                }
                size = (long long)e;
                if (pred == 0 || size < best_size) {
                    best = pred;
                    best_size = size;
                }
            }
        }
        if (!ok) {
            break;
        }
        opj_rdls_residuals(p, (ptrdiff_t)tw, w, h, best, tmp);
        {
            OPJ_UINT32 y;
            for (y = 0; y < h; y++) {
                memcpy(p + (size_t)y * tw, tmp + (size_t)y * w, (size_t)w * sizeof(OPJ_INT32));
            }
        }
        /* one line per level, the LL band at the beginning of the last one */
        if (i % 3 == 0 && i <= 3 * (nlev ? nlev - 1 : 0)) {
            fprintf(f, "\n");
        }
        fprintf(f, "%d\t", best);
    }
    fprintf(f, "\n\n9999\n");
    fclose(f);
    opj_free(tmp);
    return ok;
}

OPJ_BOOL opj_rdls_predictors_undo(const opj_rdls_config_t *cfg,
                                  opj_tcd_tilecomp_t *tilec, OPJ_UINT32 numres,
                                  OPJ_UINT32 stride,
                                  OPJ_UINT32 tileno, OPJ_UINT32 compno)
{
    const OPJ_UINT32 tw = (OPJ_UINT32)(tilec->x1 - tilec->x0);
    const OPJ_UINT32 th = (OPJ_UINT32)(tilec->y1 - tilec->y0);
    const OPJ_UINT32 nlev = tilec->numresolutions - 1U;
    opj_rdls_band_t b[OPJ_RDLS_NUM_FIXED];
    const OPJ_UINT32 n = opj_rdls_list_bands(tilec, b);
    int h_lev, h_lev_z, h_w, h_h, h_d, end = 0;
    char name[256];
    FILE *f;
    OPJ_UINT32 i;

    (void)cfg;
    opj_rdls_side_name(name, sizeof(name), tileno, compno);
    f = fopen(name, "rt");
    if (!f) {
        fprintf(stderr, RDLS_ERR "cannot open %s\n", name);
        return OPJ_FALSE;
    }
    if (fscanf(f, "Predictors for %d levels in X,Y and %d levels in Z of volume %d %d %d",
               &h_lev, &h_lev_z, &h_w, &h_h, &h_d) != 5 ||
            h_lev != (int)nlev || h_lev_z != 0 || h_w != (int)tw || h_h != (int)th ||
            h_d != 1) {
        fprintf(stderr, RDLS_ERR "%s does not match this tile-component\n", name);
        fclose(f);
        return OPJ_FALSE;
    }
    for (i = 0; i < n; i++) {
        int pred = -1;
        if (fscanf(f, "%d", &pred) != 1 || pred < 0 ||
                pred >= OPJ_RDLS_NUM_PREDICTORS) {
            fprintf(stderr, RDLS_ERR "%s: bad predictor list\n", name);
            fclose(f);
            return OPJ_FALSE;
        }
        if (b[i].res < numres) {
            opj_rdls_undo(tilec->data + (size_t)b[i].y0 * stride + b[i].x0,
                          (ptrdiff_t)stride, b[i].x1 - b[i].x0, b[i].y1 - b[i].y0, pred);
        }
    }
    if (fscanf(f, "%d", &end) != 1 || end != 9999) {
        fprintf(stderr, RDLS_ERR "%s: bad end of file\n", name);
        fclose(f);
        return OPJ_FALSE;
    }
    fclose(f);
    return OPJ_TRUE;
}
