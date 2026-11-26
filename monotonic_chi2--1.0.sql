-- monotonic_chi2--1.0.sql
-- Monotonic Chi-Square Binning Extension for PostgreSQL

-- =====================================================================
-- Scalar C function: core binning algorithm
-- =====================================================================

CREATE FUNCTION monotonic_chi2_cutpoints(
    upper_bounds  float8[],
    events        int8[],
    non_events    int8[],
    alpha         float8  DEFAULT 0.05,
    max_bins      int4    DEFAULT 6,
    min_pct       float8  DEFAULT 0.05,
    monotonic     boolean DEFAULT true
)
RETURNS float8[]
LANGUAGE C
IMMUTABLE
STRICT
PARALLEL SAFE
AS '$libdir/monotonic_chi2', 'monotonic_chi2_cutpoints';


-- =====================================================================
-- Scalar C function: right-inclusive bin assignment
--
-- Matches monotonic_chi2_cutpoints() (prev, cut] upper-bound semantics:
--   val <= cutpoints[1]               -> 1
--   cutpoints[k-1] < val <= cutpoints[k] -> k
--   val > cutpoints[n]                -> n + 1
--   cutpoints = '{}'                  -> 1
--   val is NULL or NaN                -> NULL
-- =====================================================================

CREATE FUNCTION monotonic_chi2_bin(
    val        float8,
    cutpoints  float8[]
)
RETURNS int4
LANGUAGE C
IMMUTABLE
STRICT
PARALLEL SAFE
AS '$libdir/monotonic_chi2', 'monotonic_chi2_bin';


-- =====================================================================
-- Convenience PL/pgSQL function: fit directly from a table
--
-- Groups identical finite feature values first so ties never split
-- across ntile(n_prebins) buckets, aggregates events and non_events
-- ordered by q_bin, then delegates to monotonic_chi2_cutpoints().
-- Set monotonic := false to skip Stage 3 PAVA for U-shaped / bimodal features.
-- =====================================================================

CREATE FUNCTION fit_chi2_bins(
    table_name        regclass,
    feature_col       text,
    target_col        text,
    target_threshold  float8  DEFAULT NULL,
    n_prebins         int4    DEFAULT 100,
    alpha             float8  DEFAULT 0.05,
    max_bins          int4    DEFAULT 6,
    min_pct           float8  DEFAULT 0.05,
    monotonic         boolean DEFAULT true
)
RETURNS float8[]
LANGUAGE plpgsql
STABLE
PARALLEL SAFE
AS $$
DECLARE
    v_result         float8[];
    v_has_bad_target boolean;
    v_event_expr     text;
    v_ext_schema     text;
    v_cutpoints_fn   text;
BEGIN
    IF table_name IS NULL OR feature_col IS NULL OR target_col IS NULL THEN
        RAISE EXCEPTION 'table_name, feature_col, and target_col must not be NULL'
            USING ERRCODE = 'null_value_not_allowed';
    END IF;
    IF n_prebins IS NULL OR n_prebins < 1 THEN
        RAISE EXCEPTION 'n_prebins must be >= 1'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;
    IF alpha IS NULL OR NOT (alpha > 0.0 AND alpha < 1.0) THEN
        RAISE EXCEPTION 'alpha must be in (0, 1)'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;
    IF max_bins IS NULL OR max_bins < 1 THEN
        RAISE EXCEPTION 'max_bins must be >= 1'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;
    IF min_pct IS NULL OR NOT (min_pct >= 0.0 AND min_pct < 0.5) THEN
        RAISE EXCEPTION 'min_pct must be in [0, 0.5)'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;
    IF monotonic IS NULL THEN
        RAISE EXCEPTION 'monotonic must not be NULL'
            USING ERRCODE = 'null_value_not_allowed';
    END IF;
    IF target_threshold IS NOT NULL AND target_threshold = 'NaN'::float8 THEN
        RAISE EXCEPTION 'target_threshold must not be NaN'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;

    -- Resolve extension schema dynamically so relocatable = true works in any schema
    SELECT pg_catalog.quote_ident(n.nspname)
    INTO v_ext_schema
    FROM pg_catalog.pg_extension e
    JOIN pg_catalog.pg_namespace n ON n.oid = e.extnamespace
    WHERE e.extname = 'monotonic_chi2';

    v_cutpoints_fn := CASE
        WHEN v_ext_schema IS NOT NULL THEN v_ext_schema || '.monotonic_chi2_cutpoints'
        ELSE 'monotonic_chi2_cutpoints'
    END;

    -- If threshold is given, treat target > threshold as event; otherwise target is binary (0/1 or boolean)
    IF target_threshold IS NOT NULL THEN
        v_event_expr := pg_catalog.format(
            '(CASE WHEN %I > %L::float8 THEN 1::int4 ELSE 0::int4 END)',
            target_col, target_threshold
        );
    ELSE
        v_event_expr := pg_catalog.format('(%I::int4)', target_col);
    END IF;

    EXECUTE pg_catalog.format(
        $q$
        WITH distinct_vals AS (
            /* Step 1: group identical finite feature values so ties never split */
            SELECT
                %1$I::float8                    AS x,
                SUM((%2$s)::int8)               AS ev,
                SUM((1 - (%2$s))::int8)         AS nev,
                BOOL_OR((%2$s) NOT IN (0, 1))   AS bad_target
            FROM %3$s
            WHERE %1$I IS NOT NULL
              AND %4$I IS NOT NULL
              AND %1$I::float8 NOT IN ('NaN'::float8, 'Infinity'::float8, '-Infinity'::float8)
            GROUP BY %1$I::float8
        ),
        prebinned AS (
            /* Step 2: assign NTILE quantile buckets on distinct values */
            SELECT
                x,
                ev,
                nev,
                bad_target,
                NTILE(%5$L::int4) OVER (ORDER BY x) AS q_bin
            FROM distinct_vals
        ),
        aggregated AS (
            /* Step 3: aggregate BY q_bin so at most n_prebins buckets enter the C core */
            SELECT
                MAX(x)              AS upper_x,
                SUM(ev)::int8       AS ev,
                SUM(nev)::int8      AS nev,
                BOOL_OR(bad_target) AS bad_target
            FROM prebinned
            GROUP BY q_bin
            ORDER BY q_bin
        )
        SELECT
            COALESCE(
                CASE
                    WHEN COUNT(*) = 0 OR BOOL_OR(bad_target) THEN '{}'::float8[]
                    ELSE %6$s(
                        ARRAY_AGG(upper_x ORDER BY upper_x),
                        ARRAY_AGG(ev ORDER BY upper_x),
                        ARRAY_AGG(nev ORDER BY upper_x),
                        %7$L::float8, %8$L::int4, %9$L::float8, %10$L::boolean
                    )
                END,
                '{}'::float8[]
            ),
            COALESCE(BOOL_OR(bad_target), false)
        FROM aggregated
        $q$,
        feature_col,    -- %1$I: feature column identifier
        v_event_expr,   -- %2$s: binary 0/1 int4 event expression
        table_name,     -- %3$s: regclass (already safely schema-qualified/quoted)
        target_col,     -- %4$I: target column identifier
        n_prebins,      -- %5$L: NTILE bucket count
        v_cutpoints_fn, -- %6$s: schema-qualified monotonic_chi2_cutpoints
        alpha,          -- %7$L: significance level
        max_bins,       -- %8$L: max output bins
        min_pct,        -- %9$L: min support fraction
        monotonic       -- %10$L: enforce Stage 3 PAVA monotonicity
    ) INTO v_result, v_has_bad_target;

    IF v_has_bad_target THEN
        RAISE EXCEPTION 'target column % contains values outside {0, 1}; specify target_threshold for continuous targets',
            pg_catalog.quote_ident(target_col)
            USING ERRCODE = 'invalid_parameter_value';
    END IF;

    RETURN v_result;
END;
$$;


-- =====================================================================
-- Convenience PL/pgSQL set-returning function: fit (or reuse) cutpoints
-- and return per-bin summary statistics for a table
--
-- Missing/NaN feature values are grouped into bin_id = 0.
-- =====================================================================

CREATE FUNCTION summarize_chi2_bins(
    table_name        regclass,
    feature_col       text,
    target_col        text,
    target_threshold  float8   DEFAULT NULL,
    n_prebins         int4     DEFAULT 100,
    alpha             float8   DEFAULT 0.05,
    max_bins          int4     DEFAULT 6,
    min_pct           float8   DEFAULT 0.05,
    cutpoints         float8[] DEFAULT NULL,
    monotonic         boolean  DEFAULT true
)
RETURNS TABLE (
    bin_id      int4,
    min_val     float8,
    max_val     float8,
    n_rows      int8,
    events      int8,
    non_events  int8,
    event_rate  numeric
)
LANGUAGE plpgsql
STABLE
PARALLEL SAFE
AS $$
DECLARE
    v_cutpoints      float8[];
    v_has_bad_target boolean;
    v_event_expr     text;
    v_ext_schema     text;
    v_fit_fn         text;
    v_bin_fn         text;
BEGIN
    IF table_name IS NULL OR feature_col IS NULL OR target_col IS NULL THEN
        RAISE EXCEPTION 'table_name, feature_col, and target_col must not be NULL'
            USING ERRCODE = 'null_value_not_allowed';
    END IF;
    IF monotonic IS NULL THEN
        RAISE EXCEPTION 'monotonic must not be NULL'
            USING ERRCODE = 'null_value_not_allowed';
    END IF;
    IF target_threshold IS NOT NULL AND target_threshold = 'NaN'::float8 THEN
        RAISE EXCEPTION 'target_threshold must not be NaN'
            USING ERRCODE = 'invalid_parameter_value';
    END IF;

    -- Resolve extension schema dynamically so relocatable = true works in any schema
    SELECT pg_catalog.quote_ident(n.nspname)
    INTO v_ext_schema
    FROM pg_catalog.pg_extension e
    JOIN pg_catalog.pg_namespace n ON n.oid = e.extnamespace
    WHERE e.extname = 'monotonic_chi2';

    v_fit_fn := CASE
        WHEN v_ext_schema IS NOT NULL THEN v_ext_schema || '.fit_chi2_bins'
        ELSE 'fit_chi2_bins'
    END;
    v_bin_fn := CASE
        WHEN v_ext_schema IS NOT NULL THEN v_ext_schema || '.monotonic_chi2_bin'
        ELSE 'monotonic_chi2_bin'
    END;

    -- Fit cutpoints once unless pre-fitted cutpoints were supplied
    IF cutpoints IS NULL THEN
        EXECUTE pg_catalog.format(
            'SELECT %s($1, $2, $3, $4, $5, $6, $7, $8, $9)',
            v_fit_fn
        )
        INTO v_cutpoints
        USING table_name, feature_col, target_col,
              target_threshold, n_prebins, alpha, max_bins, min_pct, monotonic;
    ELSE
        -- Validate supplied cutpoints upfront via monotonic_chi2_bin
        EXECUTE pg_catalog.format('SELECT %s(0.0::float8, $1)', v_bin_fn)
            USING cutpoints;
        v_cutpoints := cutpoints;
    END IF;

    -- If threshold is given, treat target > threshold as event; otherwise target is binary (0/1 or boolean)
    IF target_threshold IS NOT NULL THEN
        v_event_expr := pg_catalog.format(
            '(CASE WHEN %I > %L::float8 THEN 1::int4 ELSE 0::int4 END)',
            target_col, target_threshold
        );
    ELSE
        EXECUTE pg_catalog.format(
            'SELECT EXISTS (SELECT 1 FROM %s WHERE %I IS NOT NULL AND (%I::int4) NOT IN (0, 1))',
            table_name, target_col, target_col
        ) INTO v_has_bad_target;

        IF v_has_bad_target THEN
            RAISE EXCEPTION 'target column % contains values outside {0, 1}; specify target_threshold for continuous targets',
                pg_catalog.quote_ident(target_col)
                USING ERRCODE = 'invalid_parameter_value';
        END IF;

        v_event_expr := pg_catalog.format('(%I::int4)', target_col);
    END IF;

    RETURN QUERY EXECUTE pg_catalog.format(
        $q$
        WITH binned AS (
            SELECT
                COALESCE(%5$s(%1$I::float8, $1), 0)::int4                       AS bin_id,
                CASE
                    WHEN %1$I::float8 = 'NaN'::float8 THEN NULL
                    ELSE %1$I::float8
                END                                                             AS val,
                %2$s                                                            AS event
            FROM %3$s
            WHERE %4$I IS NOT NULL
        )
        SELECT
            b.bin_id,
            MIN(b.val)::float8                  AS min_val,
            MAX(b.val)::float8                  AS max_val,
            COUNT(*)::int8                      AS n_rows,
            SUM(b.event)::int8                  AS events,
            (COUNT(*) - SUM(b.event))::int8     AS non_events,
            ROUND(AVG(b.event), 4)::numeric     AS event_rate
        FROM binned b
        GROUP BY b.bin_id
        ORDER BY b.bin_id
        $q$,
        feature_col,  -- %1$I: feature column identifier
        v_event_expr, -- %2$s: binary 0/1 int4 event expression
        table_name,   -- %3$s: regclass (already safely schema-qualified/quoted)
        target_col,   -- %4$I: target column identifier
        v_bin_fn      -- %5$s: schema-qualified monotonic_chi2_bin
    ) USING v_cutpoints;
END;
$$;

