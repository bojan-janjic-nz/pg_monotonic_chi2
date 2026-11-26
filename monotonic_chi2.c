/*
 * monotonic_chi2.c
 *
 * Monotonic Chi-Square Binning — PostgreSQL C Extension
 *
 * Architecture:
 *   Layer 1:  Pure C99 math core — no PostgreSQL types, no ereport().
 *             Portable to R, Python, Lambda, or any C99 environment.
 *   Layer 2:  PostgreSQL glue — array validation, type coercion,
 *             and function registration.
 *
 * Compile:  PGXS with -Wall -Wextra -Werror, linked against -lm.
 */

/* ======================================================================
 * LAYER 1 — Pure C99 Math Core
 * ====================================================================== */

#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdlib.h>
#include <float.h>
#include <math.h>
#include <string.h>

/* ---------- 2x2 Pearson chi-square helper ----------
 *
 * Given two adjacent bins (a,b) and (c,d):
 *   a = events in left bin,    c = events in right bin
 *   b = non-events in left,    d = non-events in right
 *
 * Cast counts to double before multiplying to avoid int64 overflow.
 */
static double
chi2_2x2(int64_t a, int64_t b, int64_t c, int64_t d)
{
    double ea;
    double eb;
    double ec;
    double ed;
    double n;
    double chi2;
    double row1, row2, col1, col2;
    double e11, e12, e21, e22;

    ea = (double) a;
    eb = (double) b;
    ec = (double) c;
    ed = (double) d;
    n  = ea + eb + ec + ed;

    if (n <= 0.0)
        return 0.0;

    chi2 = 0.0;

    row1 = ea + eb;
    row2 = ec + ed;
    col1 = ea + ec;
    col2 = eb + ed;

    e11 = row1 * col1 / n;
    e12 = row1 * col2 / n;
    e21 = row2 * col1 / n;
    e22 = row2 * col2 / n;

    if (e11 > 0.0) chi2 += (ea - e11) * (ea - e11) / e11;
    if (e12 > 0.0) chi2 += (eb - e12) * (eb - e12) / e12;
    if (e21 > 0.0) chi2 += (ec - e21) * (ec - e21) / e21;
    if (e22 > 0.0) chi2 += (ed - e22) * (ed - e22) / e22;

    return chi2;
}


/* ---------- Stage 1: Support Floor ----------
 *
 * Iteratively merge any bin with fewer than min_obs observations
 * into its adjacent neighbor yielding the smaller 2x2 chi-square.
 *
 * Modifies upper_bounds/events/non_events in-place and updates *n.
 * When merging, the surviving bin keeps the rightmost upper bound.
 */
static void
stage1_support_floor(
    double  *upper_bounds,
    int64_t *events,
    int64_t *non_events,
    int *n,
    double min_obs
)
{
    int i;
    int found;

    while (*n > 1)
    {
        found = -1;

        /* Scan from 0 for the first bin below min_obs */
        for (i = 0; i < *n; i++)
        {
            double total = (double) events[i] + (double) non_events[i];
            if (total < min_obs)
            {
                found = i;
                break;
            }
        }

        if (found < 0)
            break;  /* No undersized bin found — all bins meet min_obs */

        i = found;

        /* Found undersized bin — merge with adjacent neighbor having smaller chi2 */
        if (*n == 2)
        {
            /* Only one neighbor pair: merge into bin 0 */
            upper_bounds[0] = upper_bounds[1];
            events[0]  += events[1];
            non_events[0] += non_events[1];
            (*n)--;
        }
        else
        {
            double chi_left;
            double chi_right;

            chi_left  = HUGE_VAL;
            chi_right = HUGE_VAL;

            if (i > 0)
                chi_left = chi2_2x2(events[i - 1], non_events[i - 1],
                                     events[i], non_events[i]);
            if (i < *n - 1)
                chi_right = chi2_2x2(events[i], non_events[i],
                                      events[i + 1], non_events[i + 1]);

            if (chi_left <= chi_right)
            {
                /* Merge left: bin i into bin i-1, keep rightmost upper bound */
                upper_bounds[i - 1] = upper_bounds[i];
                events[i - 1]  += events[i];
                non_events[i - 1] += non_events[i];
            }
            else
            {
                /* Merge right: bin i into bin i+1 */
                events[i + 1]  += events[i];
                non_events[i + 1] += non_events[i];
            }
            memmove(&upper_bounds[i], &upper_bounds[i + 1],
                    (size_t) (*n - i - 1) * sizeof(double));
            memmove(&events[i], &events[i + 1],
                    (size_t) (*n - i - 1) * sizeof(int64_t));
            memmove(&non_events[i], &non_events[i + 1],
                    (size_t) (*n - i - 1) * sizeof(int64_t));
            (*n)--;
        }
        /* Loop restarts scan from 0 */
    }
}


/* ---------- Stage 2: Greedy Adjacent ChiMerge ----------
 *
 * Repeatedly merge the adjacent pair with the smallest 2x2 chi-square
 * until erfc(sqrt(max(0, min_chi2) * 0.5)) <= alpha
 * AND n_bins <= max_bins.
 *
 * p-value approximation uses erfc for 1 d.f. chi-square distribution.
 * Keeps upper_bounds synchronized with events/non_events.
 */
static void
stage2_chimerge(
    double  *upper_bounds,
    int64_t *events,
    int64_t *non_events,
    int *n,
    double alpha,
    int max_bins
)
{
    int i;
    double min_chi2;
    int    min_idx;
    double pval;
    double c;

    while (*n > 1)
    {
        min_chi2 = HUGE_VAL;
        min_idx  = -1;

        for (i = 0; i < *n - 1; i++)
        {
            c = chi2_2x2(events[i], non_events[i],
                         events[i + 1], non_events[i + 1]);
            if (c < min_chi2)
            {
                min_chi2 = c;
                min_idx  = i;
            }
        }

        pval = erfc(sqrt(fmax(0.0, min_chi2) * 0.5));

        /* Only stop when BOTH conditions hold: p-value is small enough
         * AND we are at or below max_bins */
        if (pval <= alpha && *n <= max_bins)
            break;

        /* If p-value is still significant, keep merging; if already at
         * max_bins but p > alpha, we also need to keep merging to reduce
         * further */
        upper_bounds[min_idx] = upper_bounds[min_idx + 1];
        events[min_idx]  += events[min_idx + 1];
        non_events[min_idx] += non_events[min_idx + 1];
        memmove(&upper_bounds[min_idx + 1], &upper_bounds[min_idx + 2],
                (size_t) (*n - min_idx - 2) * sizeof(double));
        memmove(&events[min_idx + 1], &events[min_idx + 2],
                (size_t) (*n - min_idx - 2) * sizeof(int64_t));
        memmove(&non_events[min_idx + 1], &non_events[min_idx + 2],
                (size_t) (*n - min_idx - 2) * sizeof(int64_t));
        (*n)--;
    }
}


/* ---------- Stage 3: Monotonicity via O(n) Stack PAVA ----------
 *
 * Lock trend direction using row-weighted covariance between bin index
 * and event rate, then pool violating adjacent blocks in a single
 * O(n) in-place stack pass (Pool Adjacent Violators Algorithm).
 *
 * Writes the final upper bounds into out_ubs (size n_bins) and returns
 * the number of surviving bins.
 */
static int
stage3_pava(
    const double  *upper_bounds,
    const int64_t *events,
    const int64_t *non_events,
    int            n_bins,
    double        *out_ubs
)
{
    double sum_w;
    double sum_wx;
    double sum_wy;
    double sum_wxy;
    double cov;
    bool   increasing;
    int64_t *stack_ev;
    int64_t *stack_nev;
    double  *stack_ub;
    int      sp;
    int      i;
    double   rate_prev;
    double   rate_curr;
    bool     ok;

    if (n_bins <= 1)
    {
        if (n_bins == 1)
            out_ubs[0] = upper_bounds[0];
        return n_bins;
    }

    sum_w   = 0.0;
    sum_wx  = 0.0;
    sum_wy  = 0.0;
    sum_wxy = 0.0;

    {
        double w;
        double x;
        double y;

        for (i = 0; i < n_bins; i++)
        {
            w = (double) events[i] + (double) non_events[i];
            x = (double) i;
            y = (double) events[i] / fmax(1.0, w);

            sum_w   += w;
            sum_wx  += w * x;
            sum_wy  += w * y;
            sum_wxy += w * x * y;
        }
    }

    cov = sum_w * sum_wxy - sum_wx * sum_wy;
    increasing = (cov >= 0.0);

    /* Heap-allocated stack (no VLAs under -Werror=vla) */
    stack_ev  = (int64_t *) malloc((size_t) n_bins * sizeof(int64_t));
    stack_nev = (int64_t *) malloc((size_t) n_bins * sizeof(int64_t));
    stack_ub  = (double  *) malloc((size_t) n_bins * sizeof(double));
    if (stack_ev == NULL || stack_nev == NULL || stack_ub == NULL)
    {
        free(stack_ev);
        free(stack_nev);
        free(stack_ub);
        return -1;
    }
    sp = 0;

    for (i = 0; i < n_bins; i++)
    {
        stack_ev[sp]  = events[i];
        stack_nev[sp] = non_events[i];
        stack_ub[sp]  = upper_bounds[i];
        sp++;

        while (sp >= 2)
        {
            rate_prev = (double) stack_ev[sp - 2] /
                        fmax(1.0, (double) stack_ev[sp - 2] +
                               (double) stack_nev[sp - 2]);
            rate_curr = (double) stack_ev[sp - 1] /
                        fmax(1.0, (double) stack_ev[sp - 1] +
                               (double) stack_nev[sp - 1]);

            /* Strict monotonicity: merge adjacent bins with identical rates too */
            ok = increasing ? (rate_prev < rate_curr)
                            : (rate_prev > rate_curr);
            if (ok)
                break;

            stack_ev[sp - 2]  += stack_ev[sp - 1];
            stack_nev[sp - 2] += stack_nev[sp - 1];
            stack_ub[sp - 2]  = stack_ub[sp - 1];
            sp--;
        }
    }

    for (i = 0; i < sp; i++)
        out_ubs[i] = stack_ub[i];

    free(stack_ev);
    free(stack_nev);
    free(stack_ub);

    return sp;
}


/* ---------- Right-inclusive binary search helper ----------
 *
 * Given n >= 0 strictly increasing interior cutpoints c[0 .. n-1],
 * returns the 1-based bin index using right-inclusive (prev, cut] intervals:
 *   - n == 0               -> 1
 *   - val <= c[0]          -> 1
 *   - c[k-1] < val <= c[k] -> k + 1
 *   - val > c[n-1]         -> n + 1
 */
static int
bsearch_right_inclusive_bin(double val, const double *cutpoints, int n)
{
    int lo = 0;
    int hi = n;

    while (lo < hi)
    {
        int mid = lo + (hi - lo) / 2;
        if (val <= cutpoints[mid])
            hi = mid;
        else
            lo = mid + 1;
    }

    return lo + 1;
}


/* ======================================================================
 * Public C99 API — entry points for the math core.
 *
 * Parameters:
 *   upper_bounds  — strictly increasing upper bounds for each original bin
 *   events        — event counts per bin
 *   non_events    — non-event counts per bin
 *   n             — number of original bins
 *   alpha         — significance level (0 < alpha < 1)
 *   max_bins      — maximum output bins (>= 1)
 *   min_pct       — minimum bin size as fraction of total rows
 *                   (0 <= min_pct < 0.5)
 *   monotonic     — if true, enforce global monotonicity via Stage 3 PAVA;
 *                   if false, return Stage 1 + Stage 2 ChiMerge cutpoints
 *   out_cutpoints — output array (caller-allocated, size n-1)
 *
 * Returns: number of interior cutpoints written to out_cutpoints.
 *          Returns 0 if collapsed to <= 1 bin.
 *          Returns -1 on memory allocation failure.
 * ====================================================================== */
static int
compute_monotonic_cutpoints(
    const double  *upper_bounds,
    const int64_t *events,
    const int64_t *non_events,
    int            n,
    double         alpha,
    int            max_bins,
    double         min_pct,
    bool           monotonic,
    double        *out_cutpoints
)
{
    int64_t *ev;
    int64_t *nev;
    double  *ub;
    double   total_rows;
    double   min_obs;
    int      nb;
    double  *final_ubs;
    int      final_bins;
    int      nc;
    int      i;

    if (n <= 1)
        return 0;

    ev  = (int64_t *) malloc((size_t) n * sizeof(int64_t));
    nev = (int64_t *) malloc((size_t) n * sizeof(int64_t));
    ub  = (double  *) malloc((size_t) n * sizeof(double));
    if (ev == NULL || nev == NULL || ub == NULL)
    {
        free(ev);
        free(nev);
        free(ub);
        return -1;
    }

    memcpy(ev, events, (size_t) n * sizeof(int64_t));
    memcpy(nev, non_events, (size_t) n * sizeof(int64_t));
    memcpy(ub, upper_bounds, (size_t) n * sizeof(double));

    total_rows = 0.0;
    for (i = 0; i < n; i++)
        total_rows += (double) ev[i] + (double) nev[i];

    min_obs = ceil(min_pct * total_rows);

    nb = n;
    stage1_support_floor(ub, ev, nev, &nb, min_obs);

    if (nb <= 1)
    {
        free(ev); free(nev); free(ub);
        return 0;
    }

    stage2_chimerge(ub, ev, nev, &nb, alpha, max_bins);

    if (nb <= 1)
    {
        free(ev); free(nev); free(ub);
        return 0;
    }

    if (!monotonic)
    {
        nc = nb - 1;
        for (i = 0; i < nc; i++)
            out_cutpoints[i] = ub[i];

        free(ev);
        free(nev);
        free(ub);
        return nc;
    }

    final_ubs = (double *) malloc((size_t) nb * sizeof(double));
    if (final_ubs == NULL)
    {
        free(ev);
        free(nev);
        free(ub);
        return -1;
    }

    final_bins = stage3_pava(ub, ev, nev, nb, final_ubs);

    free(ev); free(nev); free(ub);

    if (final_bins < 0)
    {
        free(final_ubs);
        return -1;
    }

    if (final_bins <= 1)
    {
        free(final_ubs);
        return 0;
    }

    nc = final_bins - 1;
    for (i = 0; i < nc; i++)
        out_cutpoints[i] = final_ubs[i];

    free(final_ubs);
    return nc;
}


/* ======================================================================
 * LAYER 2 — PostgreSQL Glue
 * ====================================================================== */

#include "postgres.h"
#include "fmgr.h"
#include "catalog/pg_type.h"
#include "utils/array.h"
#include "utils/builtins.h"
#include "utils/lsyscache.h"

PG_MODULE_MAGIC;

/* ---------- monotonic_chi2_cutpoints(float8[], int8[], int8[], float8, int4, float8, bool) ---------- */
PG_FUNCTION_INFO_V1(monotonic_chi2_cutpoints);

Datum
monotonic_chi2_cutpoints(PG_FUNCTION_ARGS)
{
    ArrayType  *arr_ub;
    ArrayType  *arr_ev;
    ArrayType  *arr_nev;
    double      alpha;
    int         max_bins;
    double      min_pct;
    bool        monotonic;
    int         n;
    double     *upper_bounds;
    int64_t    *events;
    int64_t    *non_events;
    double     *out_cutpoints;
    int         nc;
    ArrayType  *result;
    int         i;

    arr_ub    = PG_GETARG_ARRAYTYPE_P(0);
    arr_ev    = PG_GETARG_ARRAYTYPE_P(1);
    arr_nev   = PG_GETARG_ARRAYTYPE_P(2);
    alpha     = PG_GETARG_FLOAT8(3);
    max_bins  = PG_GETARG_INT32(4);
    min_pct   = PG_GETARG_FLOAT8(5);
    monotonic = PG_GETARG_BOOL(6);

    /* ---- Validate element types ---- */
    if (ARR_ELEMTYPE(arr_ub) != FLOAT8OID)
        ereport(ERROR,
                (errcode(ERRCODE_DATATYPE_MISMATCH),
                 errmsg("upper_bounds must be float8[]")));
    if (ARR_ELEMTYPE(arr_ev) != INT8OID)
        ereport(ERROR,
                (errcode(ERRCODE_DATATYPE_MISMATCH),
                 errmsg("events must be int8[]")));
    if (ARR_ELEMTYPE(arr_nev) != INT8OID)
        ereport(ERROR,
                (errcode(ERRCODE_DATATYPE_MISMATCH),
                 errmsg("non_events must be int8[]")));

    /* ---- Reject 0-D empty arrays explicitly ---- */
    if (ARR_NDIM(arr_ub) == 0 || ARR_NDIM(arr_ev) == 0 ||
        ARR_NDIM(arr_nev) == 0)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("arrays must contain at least one element")));

    /* ---- Validate array dimensions (1-D only) ---- */
    if (ARR_NDIM(arr_ub) != 1 || ARR_NDIM(arr_ev) != 1 ||
        ARR_NDIM(arr_nev) != 1)
        ereport(ERROR,
                (errcode(ERRCODE_ARRAY_SUBSCRIPT_ERROR),
                 errmsg("all input arrays must be one-dimensional")));

    /* ---- No NULL elements ---- */
    if (ARR_HASNULL(arr_ub) || ARR_HASNULL(arr_ev) || ARR_HASNULL(arr_nev))
        ereport(ERROR,
                (errcode(ERRCODE_NULL_VALUE_NOT_ALLOWED),
                 errmsg("input arrays must not contain NULL elements")));

    /* ---- Equal, non-empty lengths ---- */
    n = ArrayGetNItems(ARR_NDIM(arr_ub), ARR_DIMS(arr_ub));
    if (n != ArrayGetNItems(ARR_NDIM(arr_ev), ARR_DIMS(arr_ev)) ||
        n != ArrayGetNItems(ARR_NDIM(arr_nev), ARR_DIMS(arr_nev)))
        ereport(ERROR,
                (errcode(ERRCODE_ARRAY_SUBSCRIPT_ERROR),
                 errmsg("all input arrays must have the same length")));

    if (n < 1)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("arrays must contain at least one element")));

    /* ---- Parameter validation (negated forms also reject NaN) ---- */
    if (!(alpha > 0.0 && alpha < 1.0))
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("alpha must be in (0, 1)")));
    if (max_bins < 1)
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("max_bins must be >= 1")));
    if (!(min_pct >= 0.0 && min_pct < 0.5))
        ereport(ERROR,
                (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                 errmsg("min_pct must be in [0, 0.5)")));

    /* ---- Extract flat arrays using deconstruct_array ---- */
    {
        Datum    *ub_datums;
        Datum    *ev_datums;
        Datum    *nev_datums;
        int       ub_nc;
        int       ev_nc;
        int       nev_nc;
        int16     f8len;
        bool      f8byval;
        char      f8align;
        int16     i8len;
        bool      i8byval;
        char      i8align;

        get_typlenbyvalalign(FLOAT8OID, &f8len, &f8byval, &f8align);
        get_typlenbyvalalign(INT8OID, &i8len, &i8byval, &i8align);

        deconstruct_array(arr_ub, FLOAT8OID, (int) f8len, f8byval, f8align,
                          &ub_datums, NULL, &ub_nc);
        deconstruct_array(arr_ev, INT8OID, (int) i8len, i8byval, i8align,
                          &ev_datums, NULL, &ev_nc);
        deconstruct_array(arr_nev, INT8OID, (int) i8len, i8byval, i8align,
                          &nev_datums, NULL, &nev_nc);

        /* deconstruct_array returns the same length as ARR_DIMS[0] for 1-D */
        if (ub_nc != n || ev_nc != n || nev_nc != n)
            ereport(ERROR,
                    (errcode(ERRCODE_ARRAY_SUBSCRIPT_ERROR),
                     errmsg("array length mismatch during deconstruction")));

        upper_bounds = (double  *) palloc((size_t) n * sizeof(double));
        events       = (int64_t *) palloc((size_t) n * sizeof(int64_t));
        non_events   = (int64_t *) palloc((size_t) n * sizeof(int64_t));

        for (i = 0; i < n; i++)
        {
            upper_bounds[i] = DatumGetFloat8(ub_datums[i]);
            events[i]       = DatumGetInt64(ev_datums[i]);
            non_events[i]   = DatumGetInt64(nev_datums[i]);
        }
    }

    /* ---- Validate upper_bounds: finite, strictly increasing ---- */
    for (i = 0; i < n; i++)
    {
        if (!isfinite(upper_bounds[i]))
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                     errmsg("upper_bounds[%d] is not finite", i + 1)));
    }
    for (i = 1; i < n; i++)
    {
        if (upper_bounds[i] <= upper_bounds[i - 1])
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                     errmsg("upper_bounds must be strictly increasing")));
    }

    /* ---- Validate counts: non-negative ---- */
    for (i = 0; i < n; i++)
    {
        if (events[i] < 0 || non_events[i] < 0)
            ereport(ERROR,
                    (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                     errmsg("counts must be non-negative")));
    }

    /* ---- Call the pure C99 math core ---- */
    out_cutpoints = (double *) palloc(
        (size_t) (n > 1 ? n - 1 : 1) * sizeof(double));
    nc = compute_monotonic_cutpoints(
             upper_bounds, events, non_events,
             n, alpha, max_bins, min_pct, monotonic,
             out_cutpoints
         );

    if (nc < 0)
        ereport(ERROR,
                (errcode(ERRCODE_OUT_OF_MEMORY),
                 errmsg("out of memory in compute_monotonic_cutpoints")));

    /* ---- Build result array ---- */
    if (nc == 0)
    {
        result = construct_empty_array(FLOAT8OID);
    }
    else
    {
        Datum *datums;
        int   ndims;
        int   dims[1];

        datums = (Datum *) palloc((size_t) nc * sizeof(Datum));
        ndims  = 1;
        dims[0] = nc;

        for (i = 0; i < nc; i++)
            datums[i] = Float8GetDatum(out_cutpoints[i]);

        {
            int16   typlen;
            bool    typbyval;
            char    typalign;
            int     lbs[1];

            lbs[0] = 1;
            get_typlenbyvalalign(FLOAT8OID, &typlen, &typbyval, &typalign);
            result = construct_md_array(datums, NULL, ndims, dims, lbs,
                                         FLOAT8OID, (int) typlen,
                                         typbyval, typalign);
        }
        pfree(datums);
    }

    pfree(upper_bounds);
    pfree(events);
    pfree(non_events);
    pfree(out_cutpoints);

    PG_FREE_IF_COPY(arr_ub, 0);
    PG_FREE_IF_COPY(arr_ev, 1);
    PG_FREE_IF_COPY(arr_nev, 2);

    PG_RETURN_ARRAYTYPE_P(result);
}


/* ---------- monotonic_chi2_bin(float8, float8[]) -> int4 ----------
 *
 * Assigns val to a 1-based bin index using right-inclusive (prev, cut]
 * intervals matching monotonic_chi2_cutpoints():
 *   - val <= cutpoints[1] -> 1
 *   - cutpoints[k-1] < val <= cutpoints[k] -> k
 *   - val > cutpoints[n]  -> n + 1
 *   - empty '{}'          -> 1
 *   - isnan(val)          -> NULL
 */
PG_FUNCTION_INFO_V1(monotonic_chi2_bin);

Datum
monotonic_chi2_bin(PG_FUNCTION_ARGS)
{
    double        val;
    ArrayType    *arr_cp;
    int           ndim;
    int           nc;
    const double *cutpoints;
    int           bin;
    int           i;

    val    = PG_GETARG_FLOAT8(0);
    arr_cp = PG_GETARG_ARRAYTYPE_P(1);

    if (ARR_ELEMTYPE(arr_cp) != FLOAT8OID)
        ereport(ERROR,
                (errcode(ERRCODE_DATATYPE_MISMATCH),
                 errmsg("cutpoints must be float8[]")));

    ndim = ARR_NDIM(arr_cp);
    if (ndim > 1)
        ereport(ERROR,
                (errcode(ERRCODE_ARRAY_SUBSCRIPT_ERROR),
                 errmsg("cutpoints array must be one-dimensional")));

    if (ARR_HASNULL(arr_cp))
        ereport(ERROR,
                (errcode(ERRCODE_NULL_VALUE_NOT_ALLOWED),
                 errmsg("cutpoints array must not contain NULL elements")));

    nc = (ndim == 0) ? 0 : ArrayGetNItems(ndim, ARR_DIMS(arr_cp));
    if (nc > 0)
    {
        /* Safe direct pointer: ARR_HASNULL(arr_cp) was verified false above */
        cutpoints = (const double *) ((const char *) arr_cp +
                                      ARR_OVERHEAD_NONULLS(ndim));

        for (i = 0; i < nc; i++)
        {
            if (!isfinite(cutpoints[i]))
                ereport(ERROR,
                        (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                         errmsg("cutpoints[%d] is not finite", i + 1)));
        }
        for (i = 1; i < nc; i++)
        {
            if (cutpoints[i] <= cutpoints[i - 1])
                ereport(ERROR,
                        (errcode(ERRCODE_INVALID_PARAMETER_VALUE),
                         errmsg("cutpoints must be strictly increasing")));
        }
    }
    else
    {
        cutpoints = NULL;
    }

    if (isnan(val))
    {
        PG_FREE_IF_COPY(arr_cp, 1);
        PG_RETURN_NULL();
    }

    bin = bsearch_right_inclusive_bin(val, cutpoints, nc);

    PG_FREE_IF_COPY(arr_cp, 1);
    PG_RETURN_INT32(bin);
}
