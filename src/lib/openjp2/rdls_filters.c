/*
 * RDLS-SS-DWT for OpenJPEG: denoiser registry, built-in denoisers, external
 * (program based) denoisers and subband dumps.
 *
 * HOW TO ADD A DENOISING ALGORITHM
 *   1. write a function with the opj_rdls_denoise_fn signature (see rdls.h):
 *      it reads the strided view `in` and writes a denoised value of every
 *      sample to the dense array `out` (out[y * in->nx + x]);
 *      for neighbourhood filters opj_rdls_apply_window() does the looping;
 *   2. add one line to opj_rdls_denoisers[] below with a free tt number;
 *   3. rebuild, and use that number as the filter type (column 2 of
 *      transfParams) in the configuration file.
 * The function must be deterministic and depend only on the view and the step
 * context, because the decoder repeats it on the reconstructed samples.
 */

#include "opj_includes.h"
#include "rdls.h"

#include <stdio.h>
#include <stdlib.h>

#define RDLS_ERR "[RDLS] "

/* ------------------------------------------------------------------------ */
/* Window helper                                                            */
/* ------------------------------------------------------------------------ */

OPJ_BOOL opj_rdls_apply_window(const opj_rdls_view_t *in, OPJ_INT32 *out,
                               const opj_rdls_step_t *step,
                               opj_rdls_window_fn fn)
{
    const OPJ_INT32 prx = step->params[OPJ_RDLS_P_RX];
    const OPJ_INT32 pry = step->params[OPJ_RDLS_P_RY];
    OPJ_UINT32 rx, ry, x, y;
    OPJ_INT32 *win;

    if (prx < 0 || pry < 0) {
        fprintf(stderr, RDLS_ERR "negative window radius\n");
        return OPJ_FALSE;
    }
    if (in->nx == 0 || in->ny == 0) {
        return OPJ_TRUE;
    }
    /* a radius larger than the band is the same as the band size */
    rx = (OPJ_UINT32)prx < in->nx ? (OPJ_UINT32)prx : in->nx;
    ry = (OPJ_UINT32)pry < in->ny ? (OPJ_UINT32)pry : in->ny;
    win = (OPJ_INT32*)opj_malloc((size_t)(2U * rx + 1U) * (2U * ry + 1U) *
                                 sizeof(OPJ_INT32));
    if (!win) {
        return OPJ_FALSE;
    }
    for (y = 0; y < in->ny; y++) {
        const OPJ_UINT32 y0 = y > ry ? y - ry : 0;
        const OPJ_UINT32 y1 = (y + ry < in->ny) ? y + ry : in->ny - 1U;
        for (x = 0; x < in->nx; x++) {
            const OPJ_UINT32 x0 = x > rx ? x - rx : 0;
            const OPJ_UINT32 x1 = (x + rx < in->nx) ? x + rx : in->nx - 1U;
            OPJ_UINT32 count = 0, centre = 0, xx, yy;
            for (yy = y0; yy <= y1; yy++) {
                for (xx = x0; xx <= x1; xx++) {
                    if (xx == x && yy == y) {
                        centre = count;
                    }
                    win[count++] = in->p[(ptrdiff_t)yy * in->sy + (ptrdiff_t)xx * in->sx];
                }
            }
            out[(size_t)y * in->nx + x] = fn(win, count, centre, step);
        }
    }
    opj_free(win);
    return OPJ_TRUE;
}

/* ------------------------------------------------------------------------ */
/* Built-in denoisers (ported from RS_vol_ops.c)                            */
/* ------------------------------------------------------------------------ */

static int opj_rdls_cmp_int(const void *a, const void *b)
{
    const OPJ_INT32 x = *(const OPJ_INT32*)a, y = *(const OPJ_INT32*)b;
    return (x > y) - (x < y);
}

/* tt=1: weighted average, centre weight wc, neighbours wn, rounded */
static OPJ_INT32 opj_rdls_win_average(OPJ_INT32 *win, OPJ_UINT32 count,
                                      OPJ_UINT32 centre,
                                      const opj_rdls_step_t *step)
{
    const long long wc = step->params[OPJ_RDLS_P_WC];
    const long long wn = step->params[OPJ_RDLS_P_WN];
    long long sum = 0, weights = 0;
    OPJ_UINT32 k;

    for (k = 0; k < count; k++) {
        const long long w = (k == centre) ? wc : wn;
        sum += w * win[k];
        weights += w;
    }
    if (weights <= 0) {
        return win[centre];
    }
    sum += (sum < 0) ? -(weights >> 1) : (weights >> 1);
    return (OPJ_INT32)(sum / weights);
}

/* tt=2: median (upper median for an even count) */
static OPJ_INT32 opj_rdls_win_median(OPJ_INT32 *win, OPJ_UINT32 count,
                                     OPJ_UINT32 centre,
                                     const opj_rdls_step_t *step)
{
    (void)centre;
    (void)step;
    qsort(win, count, sizeof(OPJ_INT32), opj_rdls_cmp_int);
    return win[count >> 1];
}

/* tt=3: RCRS, the median if the sample is a strict extreme, else the sample */
static OPJ_INT32 opj_rdls_win_rcrs(OPJ_INT32 *win, OPJ_UINT32 count,
                                   OPJ_UINT32 centre,
                                   const opj_rdls_step_t *step)
{
    const OPJ_INT32 c = win[centre];
    (void)step;
    if (count < 2) {
        return c;
    }
    qsort(win, count, sizeof(OPJ_INT32), opj_rdls_cmp_int);
    if ((c == win[0] && c != win[1]) ||
            (c == win[count - 1] && c != win[count - 2])) {
        return win[count >> 1];
    }
    return c;
}

/* tt=4: RCRS2, the closest neighbour value if the sample is an extreme */
static OPJ_INT32 opj_rdls_win_rcrs2(OPJ_INT32 *win, OPJ_UINT32 count,
                                    OPJ_UINT32 centre,
                                    const opj_rdls_step_t *step)
{
    const OPJ_INT32 c = win[centre];
    (void)step;
    if (count < 2) {
        return c;
    }
    qsort(win, count, sizeof(OPJ_INT32), opj_rdls_cmp_int);
    if (c == win[0]) {
        return win[1];
    }
    if (c == win[count - 1]) {
        return win[count - 2];
    }
    return c;
}

/* tt=5: RCRS3, the closest different value, not crossing the median */
static OPJ_INT32 opj_rdls_win_rcrs3(OPJ_INT32 *win, OPJ_UINT32 count,
                                    OPJ_UINT32 centre,
                                    const opj_rdls_step_t *step)
{
    const OPJ_INT32 c = win[centre];
    OPJ_UINT32 i;
    (void)step;
    if (count < 4) {
        return c;
    }
    qsort(win, count, sizeof(OPJ_INT32), opj_rdls_cmp_int);
    if (c == win[0]) {
        const OPJ_UINT32 fstop = (count & 1U) ? count / 2U : count / 2U - 1U;
        i = 1;
        while (i < fstop && win[i] == win[0]) {
            i++;
        }
        return win[i];
    }
    if (c == win[count - 1]) {
        const OPJ_UINT32 bstop = count / 2U;
        i = count - 2U;
        while (i > bstop && win[i] == win[count - 1]) {
            i--;
        }
        return win[i];
    }
    return c;
}

static OPJ_BOOL opj_rdls_dn_average(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                    const opj_rdls_step_t *step)
{
    return opj_rdls_apply_window(in, out, step, opj_rdls_win_average);
}

static OPJ_BOOL opj_rdls_dn_median(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                   const opj_rdls_step_t *step)
{
    return opj_rdls_apply_window(in, out, step, opj_rdls_win_median);
}

static OPJ_BOOL opj_rdls_dn_rcrs(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                 const opj_rdls_step_t *step)
{
    return opj_rdls_apply_window(in, out, step, opj_rdls_win_rcrs);
}

static OPJ_BOOL opj_rdls_dn_rcrs2(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_apply_window(in, out, step, opj_rdls_win_rcrs2);
}

static OPJ_BOOL opj_rdls_dn_rcrs3(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_apply_window(in, out, step, opj_rdls_win_rcrs3);
}

/* tt=6: all samples replaced by zero */
static OPJ_BOOL opj_rdls_dn_zero(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                 const opj_rdls_step_t *step)
{
    (void)step;
    memset(out, 0, (size_t)in->nx * in->ny * sizeof(OPJ_INT32));
    return OPJ_TRUE;
}

/* ------------------------------------------------------------------------ */
/* Dumps                                                                    */
/* ------------------------------------------------------------------------ */

OPJ_BOOL opj_rdls_save_view(const opj_rdls_view_t *v, const char *raw_name,
                            const char *descr_name, const char *pgm_name,
                            const char *info)
{
    OPJ_UINT32 x, y;
    OPJ_INT32 mn = 0, mx = 0;
    FILE *f;

    if (v->nx && v->ny) {
        mn = mx = v->p[0];
    }
    for (y = 0; y < v->ny; y++) {
        for (x = 0; x < v->nx; x++) {
            const OPJ_INT32 s = v->p[(ptrdiff_t)y * v->sy + (ptrdiff_t)x * v->sx];
            if (s < mn) {
                mn = s;
            }
            if (s > mx) {
                mx = s;
            }
        }
    }
    if (raw_name) {
        f = fopen(raw_name, "wb");
        if (!f) {
            return OPJ_FALSE;
        }
        for (y = 0; y < v->ny; y++) {
            for (x = 0; x < v->nx; x++) {
                const OPJ_INT32 s = v->p[(ptrdiff_t)y * v->sy + (ptrdiff_t)x * v->sx];
                if (fwrite(&s, sizeof(s), 1, f) != 1) {
                    fclose(f);
                    return OPJ_FALSE;
                }
            }
        }
        fclose(f);
    }
    if (descr_name) {
        f = fopen(descr_name, "wt");
        if (!f) {
            return OPJ_FALSE;
        }
        fprintf(f, "%s\nwidth: %u, height: %u\nraw: %s (int32, row-major)\n"
                "min: %d, max: %d\n", info ? info : "", v->nx, v->ny,
                raw_name ? raw_name : "-", mn, mx);
        fclose(f);
    }
    if (pgm_name) {
        f = fopen(pgm_name, "wb");
        if (!f) {
            return OPJ_FALSE;
        }
        fprintf(f, "P5\n%u %u\n255\n", v->nx, v->ny);
        for (y = 0; y < v->ny; y++) {
            for (x = 0; x < v->nx; x++) {
                const OPJ_INT32 s = v->p[(ptrdiff_t)y * v->sy + (ptrdiff_t)x * v->sx];
                long long u = (mn != mx) ? (256LL * ((long long)s - mn)) / ((long long)mx - mn) :
                              0;
                if (u > 255) {
                    u = 255;
                }
                if (fputc((int)u, f) == EOF) {
                    fclose(f);
                    return OPJ_FALSE;
                }
            }
        }
        fclose(f);
    }
    return OPJ_TRUE;
}

/* ------------------------------------------------------------------------ */
/* External program denoisers, tt = 11..14 (opt-in)                         */
/* ------------------------------------------------------------------------ */

OPJ_BOOL opj_rdls_external_allowed(void)
{
    const char *v = getenv(OPJ_RDLS_ENV_ALLOW_EXTERNAL);
    return v != NULL && v[0] == '1' && v[1] == '\0';
}

/*
 * 11: save the band, run the program, load the result
 * 12: save only          13: load only
 * 14: load when encoding, save when decoding
 * params: [2] save description file, [3] save PGM, [4] load weight in percent
 * (100 = replace the samples by the loaded ones).
 * The program is run as: CMD raw descr width height 1 fwd level step_id 1
 */
static OPJ_BOOL opj_rdls_external(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step, OPJ_INT32 tt)
{
    const OPJ_INT32 save_descr = step->params[OPJ_RDLS_P_RX];
    const OPJ_INT32 save_pgm = step->params[OPJ_RDLS_P_RY];
    const OPJ_INT32 weight = step->params[OPJ_RDLS_P_RZ];
    const OPJ_BOOL fwd = step->forward;
    const OPJ_BOOL do_save = tt == 11 || tt == 12 || (tt == 14 && !fwd);
    const OPJ_BOOL do_run = tt == 11;
    const OPJ_BOOL do_load = tt == 11 || tt == 13 || (tt == 14 && fwd);
    const size_t n = (size_t)in->nx * in->ny;
    char base[96], raw[128], descr[128], pgm[128], cmd[640];
    const char *prog = getenv(OPJ_RDLS_ENV_EXTERNAL_CMD);
    OPJ_UINT32 x, y;

    if (!opj_rdls_external_allowed()) {
        fprintf(stderr, RDLS_ERR "external filters need " OPJ_RDLS_ENV_ALLOW_EXTERNAL
                "=1\n");
        return OPJ_FALSE;
    }
    if (!prog || !*prog) {
        prog = "./RS__denoise.sh";
    }
    for (y = 0; y < in->ny; y++) {
        for (x = 0; x < in->nx; x++) {
            out[(size_t)y * in->nx + x] =
                in->p[(ptrdiff_t)y * in->sy + (ptrdiff_t)x * in->sx];
        }
    }
    snprintf(base, sizeof(base), "l%d_s%02d_t%u_c%u", step->level, step->step_id,
             step->tileno, step->compno);
    snprintf(raw, sizeof(raw), "%s.raw", base);
    snprintf(descr, sizeof(descr), "%s.descr", base);
    snprintf(pgm, sizeof(pgm), "%s.PGM", base);

    if (do_save && !opj_rdls_save_view(in, raw, save_descr ? descr : NULL,
                                       save_pgm ? pgm : NULL, base)) {
        fprintf(stderr, RDLS_ERR "cannot save %s\n", raw);
        return OPJ_FALSE;
    }
    if (do_run) {
        snprintf(cmd, sizeof(cmd), "%s %s %s %u %u 1 %d %d %d 1", prog, raw, descr,
                 in->nx, in->ny, fwd ? 1 : 0, step->level, step->step_id);
        if (system(cmd) != 0) {
            fprintf(stderr, RDLS_ERR "external command failed: %s\n", cmd);
            return OPJ_FALSE;
        }
    }
    if (do_load) {
        FILE *f = fopen(raw, "rb");
        size_t i;
        if (!f) {
            fprintf(stderr, RDLS_ERR "cannot open %s\n", raw);
            return OPJ_FALSE;
        }
        for (i = 0; i < n; i++) {
            OPJ_INT32 s;
            if (fread(&s, sizeof(s), 1, f) != 1) {
                fclose(f);
                fprintf(stderr, RDLS_ERR "%s: too short\n", raw);
                return OPJ_FALSE;
            }
            out[i] = (OPJ_INT32)(((long long)weight * s +
                                  (long long)(100 - weight) * out[i]) / 100);
        }
        fclose(f);
    }
    return OPJ_TRUE;
}

static OPJ_BOOL opj_rdls_dn_ext11(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_external(in, out, step, 11);
}

static OPJ_BOOL opj_rdls_dn_ext12(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_external(in, out, step, 12);
}

static OPJ_BOOL opj_rdls_dn_ext13(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_external(in, out, step, 13);
}

static OPJ_BOOL opj_rdls_dn_ext14(const opj_rdls_view_t *in, OPJ_INT32 *out,
                                  const opj_rdls_step_t *step)
{
    return opj_rdls_external(in, out, step, 14);
}

/* ------------------------------------------------------------------------ */
/* Registry                                                                 */
/* ------------------------------------------------------------------------ */

static const opj_rdls_denoiser_t opj_rdls_denoisers[] = {
    /* tt  name       function             external */
    {  0, "none",    NULL,                 OPJ_FALSE },
    {  1, "average", opj_rdls_dn_average,  OPJ_FALSE },
    {  2, "median",  opj_rdls_dn_median,   OPJ_FALSE },
    {  3, "rcrs",    opj_rdls_dn_rcrs,     OPJ_FALSE },
    {  4, "rcrs2",   opj_rdls_dn_rcrs2,    OPJ_FALSE },
    {  5, "rcrs3",   opj_rdls_dn_rcrs3,    OPJ_FALSE },
    {  6, "zero",    opj_rdls_dn_zero,     OPJ_FALSE },
    { 11, "ext-run", opj_rdls_dn_ext11,    OPJ_TRUE  },
    { 12, "ext-save", opj_rdls_dn_ext12,   OPJ_TRUE  },
    { 13, "ext-load", opj_rdls_dn_ext13,   OPJ_TRUE  },
    { 14, "ext-swap", opj_rdls_dn_ext14,   OPJ_TRUE  },
    /* add new denoisers here (tt 100 and 101 are reserved for step skipping) */
    { -1, NULL,      NULL,                 OPJ_FALSE }
};

const opj_rdls_denoiser_t *opj_rdls_find_denoiser(OPJ_INT32 tt)
{
    const opj_rdls_denoiser_t *d;
    for (d = opj_rdls_denoisers; d->name; d++) {
        if (d->tt == tt) {
            return d;
        }
    }
    return NULL;
}
