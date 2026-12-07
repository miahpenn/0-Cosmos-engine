# W1 CMC lapse, fourth-order rows: static K-equation check (PL1)

No time step taken. Each stored f_ring A6 save is loaded; the lapse is solved once with the solver on main (three-point rows) and once with this branch's solver (the K right side's own fourth-order rows, DERIVATION-W1-lapse-operator-fourth-order-2026-12-05, Drive 1wnPwuaA3foSkUDA0jrYYb_0d2XfR1HXuW65QLEqxv4g, section 2). The K equation, primary_l2(K) + primary_l3_with_matter(K), is applied to each lapse and the projected kdot subtracted. Max |K_t - kdot| over cells 0..n-2 (the last cell is the alpha = 1 row). Target (PL1): new <= 1e-11.

Script: research/w1_fring_a6/lapse_operator_check.py. Old solver: engine/cmc_gauge.py at main 2489152 (sha256 dd540690574023f2). New solver sha256 197df056208aa4ad. Env: Py 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Xeon, glibc 2.39. Full record: check.json.

| save | file sha256 (first 12) | old max | old cell 0 | new max | new cell 0 | max abs(alpha new - old) |
|---|---|---|---|---|---|---|
| A1-t0.015 | 69da959874e1 | 1.79e-08 | +1.79e-08 | 6.13e-13 | -4.88e-13 | 1.20e-08 |
| A1-t0.8235 | 55606085fb89 | 4.72e-08 | -4.72e-08 | 6.41e-13 | -6.22e-14 | 2.74e-08 |
| A1-t1.6455 | d022294403f8 | 1.81e-08 | +1.80e-08 | 5.77e-13 | -2.53e-13 | 1.23e-08 |
| A1-t3.291 | b49c176ea4cb | 1.84e-08 | +1.82e-08 | 5.81e-13 | +5.90e-14 | 1.25e-08 |
| A2-t0.015 | 95ce5461cb79 | 1.79e-08 | +1.79e-08 | 4.65e-13 | -1.73e-13 | 1.20e-08 |
| A2-t0.8235 | 004587ff62ab | 4.72e-08 | -4.72e-08 | 5.65e-13 | -2.47e-13 | 2.74e-08 |
| A2-t1.6455 | ea193bb011f3 | 1.81e-08 | +1.80e-08 | 6.11e-13 | +9.48e-14 | 1.23e-08 |
| A2-t3.291 | 14f324ce10fe | 1.84e-08 | +1.82e-08 | 6.70e-13 | +6.27e-14 | 1.25e-08 |
| B1-t0.015 | 49024652cf66 | 2.46e-13 | -8.86e-14 | 5.27e-13 | -1.60e-13 | 4.92e-11 |
| B1-t0.8235 | 637f2a38ba83 | 2.02e-13 | +1.17e-13 | 6.35e-13 | +1.05e-13 | 5.01e-11 |
| B1-t1.6455 | fdd8452d5215 | 2.33e-13 | +2.33e-13 | 5.55e-13 | +3.82e-13 | 4.89e-11 |
| B1-t3.291 | ae5dad012572 | 2.38e-13 | +4.72e-14 | 6.09e-13 | +5.00e-13 | 5.03e-11 |
| B2-t0.015 | ba26fccd1cc4 | 3.16e-13 | +1.66e-13 | 6.06e-13 | -3.71e-13 | 4.98e-11 |
| B2-t0.8235 | 4fb26616d6dd | 2.48e-13 | -2.48e-13 | 5.52e-13 | -1.46e-13 | 4.85e-11 |
| B2-t1.6455 | 1b7f07f1e9de | 2.09e-13 | -4.50e-14 | 6.36e-13 | +2.70e-14 | 4.85e-11 |
| B2-t3.291 | 45024dca095a | 2.35e-13 | -8.53e-14 | 5.83e-13 | +8.17e-14 | 5.00e-11 |

Worst new: 6.70e-13. PL1: PASS. Scale max |Q alpha| is 6.0e-5 to 1.9e-4.

## Derived rows against the vendor's lap_alpha (rows 0..n-2)

- A1-t3.291: random vector max abs diff 9.1e-13 (2.1e-16 of max |lap_alpha|); solved lapse max abs diff 5.4e-13.
- B1-t3.291: random vector max abs diff 9.1e-13 (2.1e-16 of max |lap_alpha|); solved lapse max abs diff 5.1e-13.

## Centre rows, flat Laplacian on even polynomials

- r^2: rel err 3.0e-16 (row 0), 5.9e-16 (row 1).
- r^4: 2.6e-15, 9.9e-16.
- r^6: abs err 3.5e-04 at both rows (56 h^4), the expected first truncation term.

