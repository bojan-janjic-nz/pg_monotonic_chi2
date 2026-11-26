-- verify.sql
-- Verification tests for the monotonic_chi2 extension

-- =====================================================================
-- 1. Load the extension
-- =====================================================================

CREATE EXTENSION IF NOT EXISTS monotonic_chi2;


-- =====================================================================
-- 2. Hand-trace test: 6-bucket example
--
-- bounds     = {10, 20, 30, 40, 50, 60}
-- events     = {2, 18, 22, 70, 56, 100}
-- non_events = {18, 162, 178, 130, 144, 100}
-- alpha = 0.20, max_bins = 4, min_pct = 0.05
--
-- Expected cutpoints: {30, 50}
--   → 3 bins:  (<=30), (30,50], (50,60]
-- =====================================================================

SELECT monotonic_chi2_cutpoints(
    ARRAY[10, 20, 30, 40, 50, 60]::float8[],
    ARRAY[2, 18, 22, 70, 56, 100]::int8[],
    ARRAY[18, 162, 178, 130, 144, 100]::int8[],
    alpha    := 0.20,
    max_bins := 4,
    min_pct  := 0.05
) AS cutpoints;


-- =====================================================================
-- 3. Verify right-inclusive boundary semantics of monotonic_chi2_bin
--
-- Expected:
--   val = 30.0 -> bin 1  (<= 30)
--   val = 30.1 -> bin 2  (30, 50]
--   val = 50.0 -> bin 2  (30, 50]
--   val = 50.1 -> bin 3  (> 50)
--   empty '{}' -> bin 1
--   NaN        -> NULL
-- =====================================================================

SELECT
    monotonic_chi2_bin(30.0, ARRAY[30, 50]::float8[])         AS bin_at_30,
    monotonic_chi2_bin(30.1, ARRAY[30, 50]::float8[])         AS bin_above_30,
    monotonic_chi2_bin(50.0, ARRAY[30, 50]::float8[])         AS bin_at_50,
    monotonic_chi2_bin(50.1, ARRAY[30, 50]::float8[])         AS bin_above_50,
    monotonic_chi2_bin(10.0, '{}'::float8[])                  AS bin_empty_cuts,
    monotonic_chi2_bin('NaN'::float8, ARRAY[30, 50]::float8[]) AS bin_nan;


-- =====================================================================
-- 4. Real-data test: fit_chi2_bins on seoul_bike_data
--
-- Uses (bike_rentals > 1000)::int as the binary target
-- and temperature_c as the feature.
-- =====================================================================

SELECT fit_chi2_bins(
    'public.seoul_bike_data'::regclass,
    'temperature_c',
    'bike_rentals',
    target_threshold := 1000,
    n_prebins        := 100,
    alpha            := 0.05,
    max_bins         := 6,
    min_pct          := 0.05
) AS cuts;


-- =====================================================================
-- 5. Apply the cuts with monotonic_chi2_bin and inspect bin statistics
-- =====================================================================

WITH cuts AS (
    SELECT fit_chi2_bins(
        'public.seoul_bike_data'::regclass,
        'temperature_c',
        'bike_rentals',
        target_threshold := 1000,
        n_prebins        := 100,
        alpha            := 0.05,
        max_bins         := 6,
        min_pct          := 0.05
    ) AS cutpoints
),
binned AS (
    SELECT
        monotonic_chi2_bin(temperature_c::float8, c.cutpoints) AS bin_id,
        temperature_c,
        (bike_rentals > 1000)::int AS is_event
    FROM seoul_bike_data, cuts c
    WHERE temperature_c IS NOT NULL
      AND bike_rentals IS NOT NULL
)
SELECT
    bin_id,
    MIN(temperature_c) AS min_temp,
    MAX(temperature_c) AS max_temp,
    COUNT(*)           AS row_count,
    ROUND(AVG(is_event::float8)::numeric, 4) AS event_rate
FROM binned
GROUP BY bin_id
ORDER BY bin_id;


-- =====================================================================
-- 6. End-to-end bin summary helper: summarize_chi2_bins
-- =====================================================================

SELECT *
FROM summarize_chi2_bins(
    'public.seoul_bike_data'::regclass,
    'temperature_c',
    'bike_rentals',
    target_threshold := 1000
);


-- =====================================================================
-- 7. Non-monotonic ChiMerge (monotonic := false): skips Stage 3 PAVA
--
-- On the 6-bucket hand-trace example, Stage 2 produces 4 bins with rates
-- 10.5%, 35.0%, 28.0%, 50.0% -> cutpoints {30, 40, 50} (whereas
-- monotonic := true pools the 35% -> 28% reversal into {30, 50}).
-- =====================================================================

SELECT monotonic_chi2_cutpoints(
    ARRAY[10, 20, 30, 40, 50, 60]::float8[],
    ARRAY[2, 18, 22, 70, 56, 100]::int8[],
    ARRAY[18, 162, 178, 130, 144, 100]::int8[],
    alpha     := 0.20,
    max_bins  := 4,
    min_pct   := 0.05,
    monotonic := false
) AS non_monotonic_cutpoints;

SELECT *
FROM summarize_chi2_bins(
    'public.seoul_bike_data'::regclass,
    'hour',
    'bike_rentals',
    target_threshold := 1000,
    alpha            := 0.01,
    max_bins         := 6,
    monotonic        := false
);

