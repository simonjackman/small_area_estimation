# Audit hard-wired column references — new V_counts party ordering

## Context

Teal has moved to the **last (reference) column** of `V_counts` (column P = 7).
The P−1 = 6 free log-odds now correspond to the first six parties: IND, GRN, ON, LP, ALP, informal.
Scope is limited to `mcem_sa1.R` and `fit_rf_mstep.R`.

---

## Issues found

### mcem_sa1.R

**Issue 1 — Line 736: hard-wired column index for Teal**

```r
teal = Theta_k[, 6],   # ← was column 6; Teal is now column P
```

Fix: replace `6` with `P` (already in scope at that point).

---

**Issue 2 — Line 1426: hard-wired P−1 party name vector**

```r
log_odds_parties <- c("IND", "GRN", "ON", "LP", "ALP", "Teal")
```

Used at line 1488 to label the variance-component / venue-offset diagnostics plot.
With Teal as reference, position 6 in the log-odds is now informal, not Teal.

Fix:
```r
log_odds_parties <- colnames(V_counts)[seq_len(ncol(V_counts) - 1L)]
```

---

### fit_rf_mstep.R

**Issue 3 — Line 37: hard-wired `party_weights` default**

```r
party_weights = c(1, 2, 1, 3, 3, 3),
```

Position 6 was Teal (weight 3); it is now informal, which warrants a much lower weight.

Fix: change default to `NULL` → equal weights; add inside function body after `Pm1 <- ncol(logodds)`:

```r
party_weights = NULL,   # NULL → equal weights (rep(1, P-1))
```

```r
if (is.null(party_weights))
  party_weights <- rep(1L, Pm1)
```

---

## Summary

| File | Line | Change |
|---|---|---|
| `mcem_sa1.R` | 736 | `Theta_k[, 6]` → `Theta_k[, P]` |
| `mcem_sa1.R` | 1426 | hard-coded vector → `colnames(V_counts)[seq_len(ncol(V_counts) - 1L)]` |
| `fit_rf_mstep.R` | 37 + body | default `c(1,2,1,3,3,3)` → `NULL`; add `if (is.null) rep(1L, Pm1)` |
