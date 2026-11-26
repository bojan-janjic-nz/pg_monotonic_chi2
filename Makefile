# pg_monotonic_chi2 — Monotonic Chi-Square Binning Extension
# Standard PGXS build; no external dependencies beyond PostgreSQL headers and -lm.

EXTENSION   = monotonic_chi2
DATA        = monotonic_chi2--1.0.sql
MODULES     = monotonic_chi2

PG_CPPFLAGS = -Wall -Wextra -Werror
SHLIB_LINK  = -lm

PG_CONFIG ?= pg_config
PGXS      := $(shell $(PG_CONFIG) --pgxs)
include $(PGXS)
