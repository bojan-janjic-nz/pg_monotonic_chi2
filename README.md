# pg_monotonic_chi2 — Monotonic Chi-Square Binning for PostgreSQL

A PostgreSQL C99 extension that computes **statistically significant, optionally monotonic bins** for binary targets using a three-stage chi-square merging algorithm. Zero external dependencies beyond PostgreSQL backend headers and `-lm`.

---

## How It Works

1. **Stage 1 — Support Floor:** Iteratively merges sparsely populated bins below `min_pct` into adjacent neighbors based on minimum 2×2 chi-square.
2. **Stage 2 — Greedy ChiMerge:** Repeatedly merges adjacent pairs with the smallest chi-square until bin significance (`alpha`) and `max_bins` constraints are satisfied.
3. **Stage 3 — Optional PAVA Monotonicity (`monotonic = true`):** Enforces monotonicity in $O(n)$ via Pool Adjacent Violators Algorithm (Pools violating adjacent blocks until event rate is monotonic). Pass `monotonic := false` to retain U-shaped or multi-peaked features.

---

## Install

```bash
make
sudo make install
```

```sql
CREATE EXTENSION IF NOT EXISTS monotonic_chi2;
```

---

## Quickstart & Examples

### Example: Credit Risk Binning (`age` vs. `default_payment_next_month`)

Using the public UCI Credit Card Clients dataset (`N = 30,000`), applicant `age` exhibits a classic U-shaped default curve:

```sql
-- 1. Non-monotonic ChiMerge (monotonic := false): preserves U-shaped age risk
SELECT *
FROM summarize_chi2_bins(
    'public.credit_card_clients'::regclass,
    'age',
    'default_payment_next_month',
    monotonic := false
);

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
| 1 | 21 | 25 | 3,871 | 1,032 | 2,839 | 0.2666 |
| 2 | 26 | 35 | 12,938 | 2,565 | 10,373 | 0.1983 |
| 3 | 36 | 45 | 8,522 | 1,861 | 6,661 | 0.2184 |
| 4 | 46 | 79 | 4,669 | 1,178 | 3,491 | 0.2523 |

When `monotonic := true`, PAVA pools bins 1 and 2 into a single monotonic bin `(21–35, event rate 0.2140)`.

### Scoring & Assignment (`fit_chi2_bins` + `monotonic_chi2_bin`)

```sql
WITH cuts AS (
    SELECT fit_chi2_bins('public.credit_card_clients'::regclass, 'age', 'default_payment_next_month', monotonic := true) AS cutpoints
)
SELECT monotonic_chi2_bin(age::float8, c.cutpoints) AS bin_id, COUNT(*) AS n_rows
FROM public.credit_card_clients, cuts c
GROUP BY bin_id ORDER BY bin_id;
```

---

## API Reference

| Function | Return Type | Description |
| :--- | :--- | :--- |
| `monotonic_chi2_cutpoints(upper_bounds, events, non_events, alpha, max_bins, min_pct, monotonic)` | `float8[]` | Core math function returning interior right-inclusive cutpoints. |
| `monotonic_chi2_bin(val, cutpoints)` | `int4` | Assigns `val` to a 1-based bin index using right-inclusive `(prev, cut]` semantics. |
| `fit_chi2_bins(table_name, feature_col, target_col, ...)` | `float8[]` | Fits cutpoints from database tables (handles quantiles, nulls, ties). |
| `summarize_chi2_bins(table_name, feature_col, target_col, ...)` | `TABLE` | Returns per-bin summary statistics (`bin_id`, `min_val`, `max_val`, `n_rows`, `events`, `non_events`, `event_rate`). |

---

## Architecture

- **Pure C99 Math Core:** Functions (`compute_monotonic_cutpoints`, `stage1_support_floor`, `stage2_chimerge`, `stage3_pava`) use standard C99 headers only (`<math.h>`, `<stdlib.h>`, etc.), making the math core portable to Python, R, or C99 environments.
- **PostgreSQL Glue:** Datum functions handle array validation and type conversion between SQL and C.

---

## Example Script

Run [`example.sql`](example.sql) (self-contained with synthetic credit data; requires no external dataset):

```bash
psql -d postgres -f example.sql
```

---

## License

PostgreSQL License.
