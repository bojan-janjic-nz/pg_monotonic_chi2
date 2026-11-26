-- example.sql — Self-contained monotonic vs. non-monotonic binning example
-- Dataset: Synthetic Credit Risk (N = 10,000 with U-shaped age default curve)

CREATE EXTENSION IF NOT EXISTS monotonic_chi2;

-- Generate self-contained synthetic credit dataset with U-shaped default risk across age (21–75)
DROP TABLE IF EXISTS synthetic_credit;
CREATE TEMP TABLE synthetic_credit AS
SELECT
    id,
    21 + (ABS(hashtextextended(id::text, 0)) % 55) AS age,
    CASE
        WHEN (ABS(hashtextextended((id * 37)::text, 0)) % 1000) / 1000.0 <
             CASE
                WHEN (21 + (ABS(hashtextextended(id::text, 0)) % 55)) BETWEEN 21 AND 25 THEN 0.27
                WHEN (21 + (ABS(hashtextextended(id::text, 0)) % 55)) BETWEEN 26 AND 35 THEN 0.19
                WHEN (21 + (ABS(hashtextextended(id::text, 0)) % 55)) BETWEEN 36 AND 45 THEN 0.22
                ELSE 0.26
             END
        THEN 1 ELSE 0
    END AS default_flag
FROM generate_series(1, 10000) AS id;

-- 1. Non-monotonic ChiMerge (monotonic := false): preserves U-shaped age risk
SELECT *
FROM summarize_chi2_bins(
    'pg_temp.synthetic_credit'::regclass,
    'age',
    'default_flag',
    monotonic := false
);

-- 2. Monotonic ChiMerge + PAVA (monotonic := true): enforces monotonic trend
SELECT *
FROM summarize_chi2_bins(
    'pg_temp.synthetic_credit'::regclass,
    'age',
    'default_flag',
    monotonic := true
);
