# pg_monotonic_chi2 — Monotonic Chi-Square Binning for PostgreSQL

A PostgreSQL C99 extension that computes **statistically significant, optionally monotonic bins** for binary targets using a three-stage chi-square merging algorithm. Zero external dependencies beyond PostgreSQL backend headers and `-lm`.

---

## Algorithm Overview

The extension implements a **3-stage pipeline** that reduces a set of pre-binned observations into a small number of statistically significant bins:

### Stage 1 — Support Floor
Any bin with fewer than `ceil(min_pct × total_rows)` observations is iteratively merged into its adjacent neighbor that yields the **smallest 2×2 Pearson chi-square**. This prevents sparsely populated bins from dominating merge decisions.

### Stage 2 — Greedy Adjacent ChiMerge
Repeatedly merges the adjacent pair with the **smallest chi-square statistic** until:
- The p-value of the minimum chi-square satisfies `erfc(√(min_chi2 × 0.5)) ≤ alpha`, **and**
- The number of bins is `≤ max_bins`.

This ensures every remaining bin boundary is statistically significant at the chosen `alpha` level.

### Stage 3 — Monotonicity via O(n) Stack PAVA *(optional: `monotonic = true`)*
When `monotonic = true` (the default), locks the trend direction using **row-weighted covariance** between bin index and event rate, then enforces monotonicity in a single **O(n) in-place stack pass** (Pool Adjacent Violators Algorithm). Violating adjacent blocks are pooled until the event rate is monotonic (increasing or decreasing, depending on the detected trend). Pass `monotonic := false` to bypass Stage 3 and retain the unconstrained Stage 1 + Stage 2 ChiMerge bins for U-shaped or multi-peaked features.

---

## Quickstart

### Build & Install

```bash
make
sudo make install
```

### Load the Extension

```sql
CREATE EXTENSION IF NOT EXISTS monotonic_chi2;
```

### Scalar Function (Manual Pre-Bins)

```sql
SELECT monotonic_chi2_cutpoints(
    upper_bounds := ARRAY[10, 20, 30, 40, 50, 60]::float8[],
    events       := ARRAY[2, 18, 22, 70, 56, 100]::int8[],
    non_events   := ARRAY[18, 162, 178, 130, 144, 100]::int8[],
    alpha        := 0.20,
    max_bins     := 4,
    min_pct      := 0.05
);
-- Returns: {30, 50}  →  3 bins: (≤30], (30,50], (50,60]
-- With monotonic := false, returns: {30, 40, 50}
```

### Example: Credit Risk Binning (`age` vs. `default_payment_next_month`)

Using the public UCI Credit Card Clients dataset (`public.credit_card_clients`, `N = 30,000`), applicant `age` exhibits a classic U-shaped default curve (elevated risk at ages 21–25, lowest risk at 26–35, rising again at 36+):

```sql
-- 1. Non-monotonic ChiMerge (monotonic := false): preserves U-shaped age risk
SELECT *
FROM summarize_chi2_bins(
    'public.credit_card_clients'::regclass,
    'age',
    'default_payment_next_month',
    monotonic := false
);
```

| `bin_id` | `min_val` | `max_val` | `n_rows` | `events` | `non_events` | `event_rate` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 21 | 25 | 3,871 | 1,032 | 2,839 | 0.2666 |
| 2 | 26 | 35 | 12,938 | 2,565 | 10,373 | 0.1983 |
| 3 | 36 | 45 | 8,522 | 1,861 | 6,661 | 0.2184 |
| 4 | 46 | 79 | 4,669 | 1,178 | 3,491 | 0.2523 |

```sql
-- 2. Monotonic ChiMerge + PAVA (monotonic := true): enforces monotonic trend
SELECT *
FROM summarize_chi2_bins(
    'public.credit_card_clients'::regclass,
    'age',
    'default_payment_next_month',
    monotonic := true
);
```

| `bin_id` | `min_val` | `max_val` | `n_rows` | `events` | `non_events` | `event_rate` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 21 | 35 | 16,809 | 3,597 | 13,212 | 0.2140 |
| 2 | 36 | 45 | 8,522 | 1,861 | 6,661 | 0.2184 |
| 3 | 46 | 79 | 4,669 | 1,178 | 3,491 | 0.2523 |

### Fit Cutpoints & Assign Bins Directly

Use `fit_chi2_bins(...)` to return the interior cutpoint array (`{25, 35, 45}` for `monotonic := false`, `{35, 45}` for `monotonic := true`) and `monotonic_chi2_bin(val, cutpoints)` (rather than PostgreSQL's `width_bucket`, which uses right-exclusive `<` boundaries) so exact cutpoint values stay in their right-inclusive `(prev, cut]` bin:

```sql
WITH cuts AS (
    SELECT fit_chi2_bins(
        'public.credit_card_clients'::regclass,
        'age',
        'default_payment_next_month',
        monotonic := true
    ) AS cutpoints
)
SELECT
    monotonic_chi2_bin(age::float8, c.cutpoints) AS bin_id,
    COUNT(*) AS n_rows,
    ROUND(AVG(default_payment_next_month::numeric), 4) AS event_rate
FROM public.credit_card_clients, cuts c
GROUP BY bin_id
ORDER BY bin_id;
```

---

## API Reference

### `monotonic_chi2_cutpoints(upper_bounds float8[], events int8[], non_events int8[], alpha float8 DEFAULT 0.05, max_bins int4 DEFAULT 6, min_pct float8 DEFAULT 0.05, monotonic boolean DEFAULT true) → float8[]`

| Parameter     | Type      | Default | Description                                                    |
|---------------|-----------|---------|----------------------------------------------------------------|
| `upper_bounds`| `float8[]`| —       | Strictly increasing upper bounds for each bin                  |
| `events`      | `int8[]`  | —       | Event counts per bin                                           |
| `non_events`  | `int8[]`  | —       | Non-event counts per bin                                       |
| `alpha`       | `float8`  | 0.05    | Significance level (0 < alpha < 1)                             |
| `max_bins`    | `int4`    | 6       | Maximum output bins (≥ 1)                                      |
| `min_pct`     | `float8`  | 0.05    | Minimum bin size as fraction of total rows                     |
| `monotonic`   | `boolean` | `true`  | Enforce Stage 3 PAVA monotonicity (`false` = pure ChiMerge)    |

Returns an array of interior right-inclusive cutpoint values. Empty array if collapsed to ≤ 1 bin.

### `monotonic_chi2_bin(val float8, cutpoints float8[]) → int4`

Assigns `val` to a 1-based bin index using binary search with right-inclusive `(prev, cut]` semantics matching `monotonic_chi2_cutpoints`:
- `val <= cutpoints[1]` → `1`
- `cutpoints[k-1] < val <= cutpoints[k]` → `k`
- `val > cutpoints[n]` → `n + 1`
- `cutpoints = '{}'` → `1`
- `val` is `NULL` or `NaN` → `NULL`

### `fit_chi2_bins(table_name regclass, feature_col text, target_col text, target_threshold float8 DEFAULT NULL, n_prebins int4 DEFAULT 100, alpha float8 DEFAULT 0.05, max_bins int4 DEFAULT 6, min_pct float8 DEFAULT 0.05, monotonic boolean DEFAULT true) → float8[]`

Convenience function that:
1. Filters out `NULL` and non-finite (`NaN`, `±Infinity`) feature values and groups identical feature values so ties never split across `ntile(n_prebins)` buckets.
2. Converts `target_col` to binary events via `(target_col > target_threshold)` when `target_threshold` is provided, or directly from `{0, 1}` / `boolean` targets when `target_threshold IS NULL`.
3. Aggregates events and non-events ordered by quantile bin and delegates to `monotonic_chi2_cutpoints(...)` (returning `'{}'::float8[]` on empty inputs).

### `summarize_chi2_bins(table_name regclass, feature_col text, target_col text, target_threshold float8 DEFAULT NULL, n_prebins int4 DEFAULT 100, alpha float8 DEFAULT 0.05, max_bins int4 DEFAULT 6, min_pct float8 DEFAULT 0.05, cutpoints float8[] DEFAULT NULL, monotonic boolean DEFAULT true) → TABLE(bin_id int4, min_val float8, max_val float8, n_rows int8, events int8, non_events int8, event_rate numeric)`

Set-returning helper function that fits cutpoints once (or reuses supplied `cutpoints`) and returns per-bin summary statistics (`bin_id`, `min_val`, `max_val`, `n_rows`, `events`, `non_events`, `event_rate`). Missing or `NaN` feature values are grouped into `bin_id = 0`.

---

## Architecture & Portability

The code is deliberately split into **two clean layers**:

### Layer 1 — Pure C99 Math Core
Functions `compute_monotonic_cutpoints()`, `bsearch_right_inclusive_bin()`, `stage1_support_floor()`, `stage2_chimerge()`, and `stage3_pava()` use **only** standard C99 headers (`<stdint.h>`, `<stdbool.h>`, `<stddef.h>`, `<stdlib.h>`, `<float.h>`, `<math.h>`, `<string.h>`). No `postgres.h` types, no `ereport()` calls, no PostgreSQL memory allocators.

This means the math core can be:
- **Drop-in replaced** with a pure PL/pgSQL implementation without changing any downstream queries.
- **Ported to R** via `.Call()` or to **Python** via Cython/CFFI.
- **Deployed as a Lambda function** or embedded in any C99-compatible environment.

### Layer 2 — PostgreSQL Glue
The `monotonic_chi2_cutpoints()` and `monotonic_chi2_bin()` Datum functions handle array validation, type coercion, and result construction. They are the **only** code that touches PostgreSQL internals.

### Stable SQL Interface
Downstream queries call `monotonic_chi2_cutpoints(...)`, `monotonic_chi2_bin(...)`, `fit_chi2_bins(...)`, or `summarize_chi2_bins(...)` — all pure SQL functions with stable signatures. Swapping the C extension for a PL/pgSQL fallback (or an R/Python UDF) requires **zero changes** to application queries.

---

## Example Script

Run [`example.sql`](example.sql) against a database containing `public.credit_card_clients`:

```bash
psql -d retail_credit -f example.sql
```

---

## License

Same as PostgreSQL (PostgreSQL License).
