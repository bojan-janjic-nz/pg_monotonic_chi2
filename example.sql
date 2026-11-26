-- example.sql — Minimal monotonic vs. non-monotonic binning example
-- Dataset: UCI Credit Card Clients (`public.credit_card_clients`, N = 30,000)

CREATE EXTENSION IF NOT EXISTS monotonic_chi2;

-- 1. Non-monotonic ChiMerge (monotonic := false): preserves U-shaped age risk
SELECT *
FROM summarize_chi2_bins(
    'public.credit_card_clients'::regclass,
    'age',
    'default_payment_next_month',
    monotonic := false
);
/*
 bin_id | min_val | max_val | n_rows | events | non_events | event_rate
--------+---------+---------+--------+--------+------------+------------
      1 |      21 |      25 |   3871 |   1032 |       2839 |     0.2666
      2 |      26 |      35 |  12938 |   2565 |      10373 |     0.1983
      3 |      36 |      45 |   8522 |   1861 |       6661 |     0.2184
      4 |      46 |      79 |   4669 |   1178 |       3491 |     0.2523
(4 rows)
*/

-- 2. Monotonic ChiMerge + PAVA (monotonic := true): enforces monotonic trend
SELECT *
FROM summarize_chi2_bins(
    'public.credit_card_clients'::regclass,
    'age',
    'default_payment_next_month',
    monotonic := true
);
/*
 bin_id | min_val | max_val | n_rows | events | non_events | event_rate
--------+---------+---------+--------+--------+------------+------------
      1 |      21 |      35 |  16809 |   3597 |      13212 |     0.2140
      2 |      36 |      45 |   8522 |   1861 |       6661 |     0.2184
      3 |      46 |      79 |   4669 |   1178 |       3491 |     0.2523
(3 rows)
*/
