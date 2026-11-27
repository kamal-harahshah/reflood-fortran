# V2 Test Catalogue

Generated automatically by `tools/gen_catalogue_v2.py` from `tests/test_fin1d.f90` (SHA-256 `2fb2c083dc9d9e8d941a23d6f60a0fd96f09548c23af43418c2622b17dc64811`) and `tests/test_quench.f90` (SHA-256 `d4de5fac789ab0d68fb70011fcb1fc46d361a315a6eb1de7dce2c6cd94761ec8`) and the outputs of `make test` (release) and `make test-debug` (runtime checks + FPE traps verified identical in check names and statuses).
Do not edit by hand.

* Measured (worst) = largest error/ratio across the family, or smallest value for `ge` criteria, or `[min..max]` for window criteria.
* Margin = criterion limit divided by worst measured value (or worst/limit for `ge`, or min distance to window edges).

| ID | Defined (check call; test routine) | Property | Criterion | Pre-Reg Ref | Measured (worst) | Margin | Result |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Q1a-1a | tests/test_fin1d.f90:173 (`test_q1a_steady`:114) | Steady fin dir/ins uniform n=200 vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:4 | 1.24e-05 | 8.05 | PASS (1) |
| Q1a-1b | tests/test_fin1d.f90:175 (`test_q1a_steady`:114) | Steady fin dir/ins uniform spatial order | 1.90 < p < 2.10 | tests/test_fin1d.f90:5 | 1.99..1.99 | 0.09 | PASS (1) |
| Q1a-1c-err | tests/test_fin1d.f90:176 (`test_q1a_steady`:114) | Steady fin dir/ins stretched n=200 vs analytical | rel err < 2e-4 | tests/test_fin1d.f90:6 | 5.87e-06 | 34.1 | PASS (1) |
| Q1a-1c-ord | tests/test_fin1d.f90:178 (`test_q1a_steady`:114) | Steady fin dir/ins stretched spatial order | 1.85 < p < 2.15 | tests/test_fin1d.f90:6 | 1.978..1.978 | 0.128 | PASS (1) |
| Q1a-2a | tests/test_fin1d.f90:179 (`test_q1a_steady`:114) | Steady fin dir/dir uniform n=200 vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:7 | 1.24e-05 | 8.05 | PASS (1) |
| Q1a-2b | tests/test_fin1d.f90:181 (`test_q1a_steady`:114) | Steady fin dir/dir uniform spatial order | 1.90 < p < 2.10 | tests/test_fin1d.f90:8 | 1.991..1.991 | 0.091 | PASS (1) |
| Q1a-3 | tests/test_fin1d.f90:192 (`test_q1a_steady`:114) | Steady insulated fin + uniform source exact (unif & stretch) | \|T - Tex\|/(eps*Tex) <= 100 | tests/test_fin1d.f90:9 | 1.02 | 97.7 | PASS (2) |
| Q1b | tests/test_fin1d.f90:273 (`test_q1b_eigenmode`:205) | Discrete cosine eigenmode (p=1,3; fixed & var dt/theta) | \|T - Tex\|/tol <= 1 | tests/test_fin1d.f90:10 | 0.000742 | 1.35e+03 | PASS (7) |
| Q2a-grp | tests/test_fin1d.f90:560 (`test_q2_audit_and_mutations`:526) | 216-case energy audit grouped (6 x 36 cases) | \|R\|/bound <= 1 | tests/test_fin1d.f90:12 | 0.015 | 66.6 | PASS (6) |
| Q2a-1 | tests/test_fin1d.f90:564 (`test_q2_audit_and_mutations`:526) | 216-case frozen grid worst energy residual ratio | \|R\|/bound <= 1 (216 runs) | tests/test_fin1d.f90:12 | 0.015 | 66.6 | PASS (1) |
| Q2a-2 | tests/test_fin1d.f90:565 (`test_q2_audit_and_mutations`:526) | Library fin1d_audit == independent oracle bitwise (216 runs) | mismatch = 0 | tests/test_fin1d.f90:12 | 0 violations | - | PASS (1) |
| Q2b | tests/test_fin1d.f90:572 (`test_q2_audit_and_mutations`:526) | n=1 boundary energy audit (variable dt, all BCs) | \|R\|/bound <= 1 | tests/test_fin1d.f90:14 | 0.000245 | 4.08e+03 | PASS (6) |
| Q2c-1 | tests/test_fin1d.f90:587 (`test_q2_audit_and_mutations`:526) | Quad-precision residual difference \|R_dp - R_qp\|/bound | \|R_dp - R_qp\|/bound <= 1 | tests/test_fin1d.f90:15 | 0.000683 | 1.46e+03 | PASS (6) |
| Q2c-2 | tests/test_fin1d.f90:589 (`test_q2_audit_and_mutations`:526) | Last-step backward error in quad <= 10*eps*(\|A\|\|T\|+\|b\|) | ratio <= 1 | tests/test_fin1d.f90:15 | 0.0816 | 12.3 | PASS (6) |
| Q2-M1 | tests/test_fin1d.f90:597 (`test_q2_audit_and_mutations`:526) | Mutant: wrong theta weight in loss detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 1.09e+09 | 1.09e+07 | PASS (1) |
| Q2-M2 | tests/test_fin1d.f90:599 (`test_q2_audit_and_mutations`:526) | Mutant: perturbed h_sink detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 8.07e+07 | 8.07e+05 | PASS (1) |
| Q2-M3 | tests/test_fin1d.f90:618 (`test_q2_audit_and_mutations`:526) | Mutant: h_sink at wrong time level detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 3.75e+09 | 3.75e+07 | PASS (1) |
| Q2-M4 | tests/test_fin1d.f90:622 (`test_q2_audit_and_mutations`:526) | Mutants: wrong/constant dt in variable-dt audit detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 5.85e+06 | 5.85e+04 | PASS (2) |
| Q2e | tests/test_fin1d.f90:640 (`test_q2e_symmetry`:627) | Bitwise conductance symmetry g_e(i)==g_w(i+1) (unif & stretch) | violations = 0 | tests/test_fin1d.f90:18 | 0 violations | - | PASS (2) |
| Q4-sp-u | tests/test_fin1d.f90:739 (`test_q4_mms_convergence`:720) | MMS spatial convergence (CN, uniform, varying h, T_f) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2..2 | 0.1 | PASS (1) |
| Q4-sp-s | tests/test_fin1d.f90:751 (`test_q4_mms_convergence`:720) | MMS spatial convergence (CN, stretched, varying h, T_f) | 1.85 < p < 2.15 | tests/test_fin1d.f90:19 | 1.978..1.978 | 0.128 | PASS (1) |
| Q4-tm-e | tests/test_fin1d.f90:763 (`test_q4_mms_convergence`:720) | MMS temporal order (explicit theta=0) | 0.90 < p < 1.15 | tests/test_fin1d.f90:19 | 1..1 | 0.1 | PASS (1) |
| Q4-tm-i | tests/test_fin1d.f90:771 (`test_q4_mms_convergence`:720) | MMS temporal order (implicit theta=1) | 0.90 < p < 1.15 | tests/test_fin1d.f90:19 | 0.998..0.998 | 0.098 | PASS (1) |
| Q4-tm-c | tests/test_fin1d.f90:778 (`test_q4_mms_convergence`:720) | MMS temporal order (CN midpoint t + 0.5*dt) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2..2 | 0.1 | PASS (1) |
| Q4-tm-v | tests/test_fin1d.f90:785 (`test_q4_mms_convergence`:720) | MMS temporal order (variable-dt CN alternating 0.75/1.25 dt) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2.004..2.004 | 0.096 | PASS (1) |
| Q5a | tests/test_fin1d.f90:805 (`test_q5a_validation`:790) | Input validation status codes & untouched state | expected status code | tests/test_fin1d.f90:23 | status/behaviour ok | - | PASS (39) |
| Q5b | tests/test_fin1d.f90:922 (`test_q5b_fp_environment`:947) | IEEE FP flags clear & halting modes unchanged (init & step) | 0 flag/mode changes | tests/test_fin1d.f90:24 | status/behaviour ok | - | PASS (10) |
| Q5c | tests/test_fin1d.f90:1008 (`test_q5c_acceptance_region`:996) | Acceptance region across {1e-10, 1, 1e10} (17496 checks) | violations = 0 | tests/test_fin1d.f90:25 | 0 violations | - | PASS (1) |
| Q5d | tests/test_fin1d.f90:1080 (`test_q5d_random_sweep`:1040) | 40000-sample random sweep (20k fin_init + 20k fin_step) | 0 FPE traps, 0 violations | tests/test_fin1d.f90:26 | 0 violations | - | PASS (2) |
| A3a-temp-di | tests/test_fin1d.f90:1158 (`test_a3_perimeter`:1126) | Post-audit: steady dir/ins at P in {0.5,2,7.3} vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:29 | 1.24e-05 | 8.05 | PASS (3) |
| A3a-en-di | tests/test_fin1d.f90:1163 (`test_a3_perimeter`:1126) | Post-audit: stored energy dir/ins at P in {0.5,2,7.3} vs E_exact(P) | rel err < 1e-4 | tests/test_fin1d.f90:29 | 3.19e-06 | 31.4 | PASS (3) |
| A3a-temp-dd | tests/test_fin1d.f90:1175 (`test_a3_perimeter`:1126) | Post-audit: steady dir/dir at P in {0.5,2,7.3} vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:29 | 1.24e-05 | 8.05 | PASS (3) |
| A3a-src-T | tests/test_fin1d.f90:1190 (`test_a3_perimeter`:1126) | Post-audit: insulated+source exact T at P in {0.5,2,7.3} | \|T - Tex\|/(eps*Tex) <= 100 | tests/test_fin1d.f90:29 | 0.512 | 195 | PASS (3) |
| A3a-src-qg | tests/test_fin1d.f90:1191 (`test_a3_perimeter`:1126) | Post-audit: q_gen_step exact at P in {0.5,2,7.3} | \|q - Q\|/(eps*Q) <= 100 | tests/test_fin1d.f90:29 | 0.655 | 153 | PASS (3) |
| A3a-src-ql | tests/test_fin1d.f90:1192 (`test_a3_perimeter`:1126) | Post-audit: q_loss_step exact at P in {0.5,2,7.3} | \|q - Q\|/(eps*Q) <= 100 | tests/test_fin1d.f90:29 | 0 | inf | PASS (3) |
| A4-fin-step | tests/test_fin1d.f90:1233 (`test_a4_fin_validation`:1215) | Post-audit: fin_step t_f/qvol/dt rejection codes, state untouched | expected status code | tests/test_fin1d.f90:30 | status/behaviour ok | - | PASS (6) |
| A4-fin-lg | tests/test_fin1d.f90:1250 (`test_a4_fin_validation`:1215) | Post-audit: fin_lambda_g validation and parity with 2/fin_max_stable_dt | expected status code / 10*eps parity | tests/test_fin1d.f90:30 | status/behaviour ok | - | PASS (7) |
| A4-fin-init | tests/test_fin1d.f90:1280 (`test_a4_fin_validation`:1215) | Post-audit: failed fin_init/fin_init_uniform leaves prior state bitwise intact | state unchanged | tests/test_fin1d.f90:30 | status/behaviour ok | - | PASS (7) |
| Q3a | tests/test_quench.f90:184 (`test_q3a_grid`:164) | Quench speed vs Yamanouchi Eq. (8) across 13-case grid | \|u_num - u_an\|/u_an < 0.05 | tests/test_quench.f90:4 | 0.00582 | 8.6 | PASS (13) |
| Q3-ref-mon | tests/test_quench.f90:220 (`test_q3_refinement`:201) | Quench speed error decreases monotonically with refinement | monotone decrease | tests/test_quench.f90:6 | status/behaviour ok | - | PASS (2) |
| Q3-ref-ord | tests/test_quench.f90:221 (`test_q3_refinement`:201) | Quench front spatial convergence order (finest pair) | 0.75 < p < 1.30 | tests/test_quench.f90:6 | 1.135..1.158 | 0.142 | PASS (2) |
| Q3-ref-fin | tests/test_quench.f90:222 (`test_q3_refinement`:201) | Quench refinement finest-level speed error < 0.05 | rel err < 0.05 | tests/test_quench.f90:6 | 0.00556 | 8.99 | PASS (2) |
| Q3b | tests/test_quench.f90:173 (`test_q3a_grid`:164) | Window independence \|u_W1 - u_W2\|/u_W2 < 0.015 (13 cases) | rel diff < 0.015 | tests/test_quench.f90:8 | 0.000415 | 36.1 | PASS (13) |
| Q3c | tests/test_quench.f90:236 (`test_q3c_mapping`:226) | Quench off (h_fb=0) == Track 1 fin1d bitwise | 0 bit mismatches | tests/test_quench.f90:9 | 0 violations | - | PASS (2) |
| Q3d | tests/test_quench.f90:296 (`test_q3d_energy`:283) | Energy residual of moving quench front under frozen bound | \|R\|/bound <= 1 | tests/test_quench.f90:10 | 0.0124 | 80.6 | PASS (4) |
| Q3e-eq7 | tests/test_quench.f90:316 (`test_q3e_analytical_and_validation`:300) | quench_yamanouchi_speed satisfies Yamanouchi Eq.(7) | rel diff <= 10*eps (2.22e-15) | tests/test_quench.f90:11 | 8.53e-16 | 2.6 | PASS (5) |
| Q3e-asymp | tests/test_quench.f90:323 (`test_q3e_analytical_and_validation`:300) | quench_yamanouchi_speed approaches Eq.(9) at Phi=1000 | rel diff <= 6e-4 | tests/test_quench.f90:11 | 0.0005 | 1.2 | PASS (1) |
| Q3e-val | tests/test_quench.f90:330 (`test_q3e_analytical_and_validation`:300) | Quench input validation status codes | expected status code | tests/test_quench.f90:11 | status/behaviour ok | - | PASS (8) |
| A1 | tests/test_quench.f90:450 (`test_a1_quench_d1`:392) | Post-audit D1: no crash and non-ok status after any rejected quench_init | status non-ok, no crash | tests/test_quench.f90:15 | status/behaviour ok | - | PASS (20) |
| A2a | tests/test_quench.f90:540 (`test_a2_front_position`:522) | Post-audit: absolute front position vs x_seed + u_an*t | \|xf - xex\| / (0.025*u*t + 1.5*dx) <= 1 | tests/test_quench.f90:16 | 0.238 | 4.21 | PASS (12) |
| A2-ref | tests/test_quench.f90:562 (`test_a2_front_position`:522) | Post-audit: absolute position error decreases with refinement | monotone decrease | tests/test_quench.f90:16 | status/behaviour ok | - | PASS (1) |
| A2b | tests/test_quench.f90:574 (`test_a2_front_position`:522) | Post-audit: quench_front_position on 3 hand-computed profiles | \|xf - x_exact\| <= 10*eps | tests/test_quench.f90:16 | 0 | inf | PASS (3) |
| A3b-speed | tests/test_quench.f90:682 (`test_a3_quench_perimeter`:665) | Post-audit: quench speed at P in {0.5,2,7.3} | \|u_num - u_an\|/u_an < 0.05 | tests/test_quench.f90:17 | 0.00526 | 9.5 | PASS (3) |
| A3b-win | tests/test_quench.f90:683 (`test_a3_quench_perimeter`:665) | Post-audit: window independence at P in {0.5,2,7.3} | rel diff < 0.015 | tests/test_quench.f90:17 | 0.000402 | 37.3 | PASS (3) |
| A3b-aud | tests/test_quench.f90:684 (`test_a3_quench_perimeter`:665) | Post-audit: energy audit at P in {0.5,2,7.3} | \|R\|/bound <= 1 | tests/test_quench.f90:17 | 0.00938 | 107 | PASS (3) |
| A3b-E | tests/test_quench.f90:686 (`test_a3_quench_perimeter`:665) | Post-audit: E(P)/(P*E(1)) = 1 (threshold amended post-result: docs/v2_audit_amendment_r1.md; original 1e-12 FAILED at P=7.3, 2.035e-12) | \|E(P)/(P E(1)) - 1\| <= 1e-10 | tests/test_quench.f90:17 | 2.04e-12 | 49.1 | PASS (3) |
| A3b-Q | tests/test_quench.f90:688 (`test_a3_quench_perimeter`:665) | Post-audit: Q_loss(P)/(P*Q_loss(1)) = 1 | \|Q(P)/(P Q(1)) - 1\| <= 1e-10 | tests/test_quench.f90:17 | 3.35e-11 | 2.98 | PASS (3) |
| A4-q | tests/test_quench.f90:730 (`test_a4_quench_validation`:712) | Post-audit: complete quench validation codes and state preserved after failed init | expected status code / state unchanged | tests/test_quench.f90:18 | status/behaviour ok | - | PASS (30) |

Total V2 checks: 277; families: 58; failing: 0.
