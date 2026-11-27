# V2 Audit Amendment R1: Threshold of A3b-scale E (POST-RESULT AMENDMENT)

> **STATUS: POST-RESULT AMENDMENT, DISCLOSED.** The measured value that violated the original
> threshold was known when this amendment was written. This document is hashed and committed
> **before** `tests/test_quench.f90` is changed. It amends exactly one threshold of
> `docs/v2_audit_addendum.md` (which stays byte-identical, SHA-256
> `bdfe50f0f538e4296c2e7f93047d8b3348a886ca6ea665ab06f1bf02a643d515`). No other criterion changes.

## (a) The failure, kept on record

`A3b-scale E P=7.3: measured 2.035E-12 vs pre-registered 1.0e-12: FAILED`
(criterion A3b: `|E(P_w)/(P_w * E(1)) - 1.0| <= 1.0e-12`). P=0.5 and P=2.0 passed this check.

## (b) Evidence (re-measured independently by a probe outside the repository)

Parameters of `tests/test_quench.f90`: `yam_k = 23.26`, `yam_cp = 502.416`, `yam_rho = 8100`,
`yam_delta = 1e-3`, `h_fb = yam_hfb(6.0)`, Phi = 3, dx/l_fin = 0.04, C_f = 0.10, theta = 1,
`n = 1704`. Quantity: `s = E(7.3)/(7.3*E(1)) - 1` at the same step count in both runs.

| step k | double (real64) | quad (real128) |
| --- | --- | --- |
| 100 | +9.57012E-14 | -1.96830E-31 |
| 1000 | +8.23785E-13 | -2.15280E-30 |
| 2789 | +1.95688E-12 | -5.60667E-30 |
| 5578 | +2.99472E-12 | -8.78946E-30 |
| 8367 | +3.04290E-12 | -8.98389E-30 |
| 11156 (stop) | +2.03526E-12 | -5.97847E-30 |

- Half-travel case (domain `x_seed + 12 l_dry`, stop at `x_seed + 6 l_dry`, `n = 1184`, stop step `k = 5927`):
  double +2.49178E-12, quad -5.12557E-30.
- `switch_diffs = 0` (no wet/dry switching differences between P=1 and P=7.3 runs) and identical stop
  step `k = 11156` in both precisions.
- Drop from real64 to real128: about 18 orders of magnitude (3e-12 -> 9e-30).
- Ratio (value at full stop step)/(value at half steps) = 2.03526/2.99472 = 0.680, identical in both
  precisions (-5.97847/-8.78946 = 0.680).
- Maximum of |s| over the trajectory: 3.04290E-12 over the recorded steps above; 3.15259E-12 when
  evaluated at every step (double); 9.29415E-30 at every step (quad).

## (c) Explanation (supported by (b); NOT a proof)

The residual does not grow linearly with the number of steps: it rises, peaks near k = 8000 and
declines. The error accumulates mainly in the dry region, which shrinks as the front advances.
The quad-precision run shows the effect is rounding noise (it vanishes with precision, with no
change in the wet/dry switching history), not a perimeter-scaling defect.

## (d) New threshold

`A3b-scale E`: `|E(P_w)/(P_w*E(1)) - 1| <= 1.0e-10` (was `1.0e-12`). Justification:
1. It equals the threshold already pre-registered in `docs/v2_audit_addendum.md` for the sibling
   check `A3b-scale Qloss` (same rounding-level family).
2. The trajectory maximum (3.15E-12) is about 33 times below it.
3. The check only has to separate rounding noise from O(1) errors; the perimeter mutations give
   relative errors of 0.5 to 1.0 (to be re-measured against the new threshold).

## (e) Alternatives considered and not used

- `4 * N_steps * eps`: invalid as a general bound, because `|E|/(k*eps)` exceeded 4 at early steps in
  both precisions.
- `1e-10` adopted "without evidence": rejected; the threshold is adopted only together with (b).
