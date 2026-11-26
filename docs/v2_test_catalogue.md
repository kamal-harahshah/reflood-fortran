# V2 Test Catalogue

Generated automatically by `tools/gen_catalogue_v2.py` from `tests/test_fin1d.f90` (SHA-256 `060eee0871ab2aee8921777104c4f3e153f725e82e773b4d9720d23bbc00ff5e`) and `tests/test_quench.f90` (SHA-256 `01327f1a2f14ea052c20f24f98ec62f99cc2e7212ec7fcc92610bdd24a8569d4`) and the outputs of `make test` (release) and `make test-debug` (runtime checks + FPE traps verified identical in check names and statuses).
Do not edit by hand.

* Measured (worst) = largest error/ratio across the family, or smallest value for `ge` criteria, or `[min..max]` for window criteria.
* Margin = criterion limit divided by worst measured value (or worst/limit for `ge`, or min distance to window edges).

| ID | Defined (check call; test routine) | Property | Criterion | Pre-Reg Ref | Measured (worst) | Margin | Result |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Q1a-1a | tests/test_fin1d.f90:167 (`test_q1a_steady`:108) | Steady fin dir/ins uniform n=200 vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:4 | 1.24e-05 | 8.05 | PASS (1) |
| Q1a-1b | tests/test_fin1d.f90:169 (`test_q1a_steady`:108) | Steady fin dir/ins uniform spatial order | 1.90 < p < 2.10 | tests/test_fin1d.f90:5 | 1.99..1.99 | 0.09 | PASS (1) |
| Q1a-1c-err | tests/test_fin1d.f90:170 (`test_q1a_steady`:108) | Steady fin dir/ins stretched n=200 vs analytical | rel err < 2e-4 | tests/test_fin1d.f90:6 | 5.87e-06 | 34.1 | PASS (1) |
| Q1a-1c-ord | tests/test_fin1d.f90:172 (`test_q1a_steady`:108) | Steady fin dir/ins stretched spatial order | 1.85 < p < 2.15 | tests/test_fin1d.f90:6 | 1.978..1.978 | 0.128 | PASS (1) |
| Q1a-2a | tests/test_fin1d.f90:173 (`test_q1a_steady`:108) | Steady fin dir/dir uniform n=200 vs analytical | rel err < 1e-4 | tests/test_fin1d.f90:7 | 1.24e-05 | 8.05 | PASS (1) |
| Q1a-2b | tests/test_fin1d.f90:175 (`test_q1a_steady`:108) | Steady fin dir/dir uniform spatial order | 1.90 < p < 2.10 | tests/test_fin1d.f90:8 | 1.991..1.991 | 0.091 | PASS (1) |
| Q1a-3 | tests/test_fin1d.f90:186 (`test_q1a_steady`:108) | Steady insulated fin + uniform source exact (unif & stretch) | \|T - Tex\|/(eps*Tex) <= 100 | tests/test_fin1d.f90:9 | 1.02 | 97.7 | PASS (2) |
| Q1b | tests/test_fin1d.f90:267 (`test_q1b_eigenmode`:199) | Discrete cosine eigenmode (p=1,3; fixed & var dt/theta) | \|T - Tex\|/tol <= 1 | tests/test_fin1d.f90:10 | 0.000742 | 1.35e+03 | PASS (7) |
| Q2a-grp | tests/test_fin1d.f90:554 (`test_q2_audit_and_mutations`:520) | 216-case energy audit grouped (6 x 36 cases) | \|R\|/bound <= 1 | tests/test_fin1d.f90:12 | 0.015 | 66.6 | PASS (6) |
| Q2a-1 | tests/test_fin1d.f90:558 (`test_q2_audit_and_mutations`:520) | 216-case frozen grid worst energy residual ratio | \|R\|/bound <= 1 (216 runs) | tests/test_fin1d.f90:12 | 0.015 | 66.6 | PASS (1) |
| Q2a-2 | tests/test_fin1d.f90:559 (`test_q2_audit_and_mutations`:520) | Library fin1d_audit == independent oracle bitwise (216 runs) | mismatch = 0 | tests/test_fin1d.f90:12 | 0 violations | - | PASS (1) |
| Q2b | tests/test_fin1d.f90:566 (`test_q2_audit_and_mutations`:520) | n=1 boundary energy audit (variable dt, all BCs) | \|R\|/bound <= 1 | tests/test_fin1d.f90:14 | 0.000245 | 4.08e+03 | PASS (6) |
| Q2c-1 | tests/test_fin1d.f90:581 (`test_q2_audit_and_mutations`:520) | Quad-precision residual difference \|R_dp - R_qp\|/bound | \|R_dp - R_qp\|/bound <= 1 | tests/test_fin1d.f90:15 | 0.000683 | 1.46e+03 | PASS (6) |
| Q2c-2 | tests/test_fin1d.f90:583 (`test_q2_audit_and_mutations`:520) | Last-step backward error in quad <= 10*eps*(\|A\|\|T\|+\|b\|) | ratio <= 1 | tests/test_fin1d.f90:15 | 0.0816 | 12.3 | PASS (6) |
| Q2-M1 | tests/test_fin1d.f90:591 (`test_q2_audit_and_mutations`:520) | Mutant: wrong theta weight in loss detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 1.09e+09 | 1.09e+07 | PASS (1) |
| Q2-M2 | tests/test_fin1d.f90:593 (`test_q2_audit_and_mutations`:520) | Mutant: perturbed h_sink detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 8.07e+07 | 8.07e+05 | PASS (1) |
| Q2-M3 | tests/test_fin1d.f90:612 (`test_q2_audit_and_mutations`:520) | Mutant: h_sink at wrong time level detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 3.75e+09 | 3.75e+07 | PASS (1) |
| Q2-M4 | tests/test_fin1d.f90:616 (`test_q2_audit_and_mutations`:520) | Mutants: wrong/constant dt in variable-dt audit detected | \|R\|/bound >= 100 | tests/test_fin1d.f90:16 | 5.85e+06 | 5.85e+04 | PASS (2) |
| Q2e | tests/test_fin1d.f90:634 (`test_q2e_symmetry`:621) | Bitwise conductance symmetry g_e(i)==g_w(i+1) (unif & stretch) | violations = 0 | tests/test_fin1d.f90:18 | 0 violations | - | PASS (2) |
| Q4-sp-u | tests/test_fin1d.f90:733 (`test_q4_mms_convergence`:714) | MMS spatial convergence (CN, uniform, varying h, T_f) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2..2 | 0.1 | PASS (1) |
| Q4-sp-s | tests/test_fin1d.f90:745 (`test_q4_mms_convergence`:714) | MMS spatial convergence (CN, stretched, varying h, T_f) | 1.85 < p < 2.15 | tests/test_fin1d.f90:19 | 1.978..1.978 | 0.128 | PASS (1) |
| Q4-tm-e | tests/test_fin1d.f90:757 (`test_q4_mms_convergence`:714) | MMS temporal order (explicit theta=0) | 0.90 < p < 1.15 | tests/test_fin1d.f90:19 | 1..1 | 0.1 | PASS (1) |
| Q4-tm-i | tests/test_fin1d.f90:765 (`test_q4_mms_convergence`:714) | MMS temporal order (implicit theta=1) | 0.90 < p < 1.15 | tests/test_fin1d.f90:19 | 0.998..0.998 | 0.098 | PASS (1) |
| Q4-tm-c | tests/test_fin1d.f90:772 (`test_q4_mms_convergence`:714) | MMS temporal order (CN midpoint t + 0.5*dt) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2..2 | 0.1 | PASS (1) |
| Q4-tm-v | tests/test_fin1d.f90:779 (`test_q4_mms_convergence`:714) | MMS temporal order (variable-dt CN alternating 0.75/1.25 dt) | 1.90 < p < 2.10 | tests/test_fin1d.f90:19 | 2.004..2.004 | 0.096 | PASS (1) |
| Q5a | tests/test_fin1d.f90:799 (`test_q5a_validation`:784) | Input validation status codes & untouched state | expected status code | tests/test_fin1d.f90:23 | status/behaviour ok | - | PASS (39) |
| Q5b | tests/test_fin1d.f90:916 (`test_q5b_fp_environment`:941) | IEEE FP flags clear & halting modes unchanged (init & step) | 0 flag/mode changes | tests/test_fin1d.f90:24 | status/behaviour ok | - | PASS (10) |
| Q5c | tests/test_fin1d.f90:1002 (`test_q5c_acceptance_region`:990) | Acceptance region across {1e-10, 1, 1e10} (17496 checks) | violations = 0 | tests/test_fin1d.f90:25 | 0 violations | - | PASS (1) |
| Q5d | tests/test_fin1d.f90:1074 (`test_q5d_random_sweep`:1034) | 40000-sample random sweep (20k fin_init + 20k fin_step) | 0 FPE traps, 0 violations | tests/test_fin1d.f90:26 | 0 violations | - | PASS (2) |
| Q3a | tests/test_quench.f90:172 (`test_q3a_grid`:152) | Quench speed vs Yamanouchi Eq. (8) across 13-case grid | \|u_num - u_an\|/u_an < 0.05 | tests/test_quench.f90:4 | 0.00582 | 8.6 | PASS (13) |
| Q3-ref-mon | tests/test_quench.f90:208 (`test_q3_refinement`:189) | Quench speed error decreases monotonically with refinement | monotone decrease | tests/test_quench.f90:6 | status/behaviour ok | - | PASS (2) |
| Q3-ref-ord | tests/test_quench.f90:209 (`test_q3_refinement`:189) | Quench front spatial convergence order (finest pair) | 0.75 < p < 1.30 | tests/test_quench.f90:6 | 1.135..1.158 | 0.142 | PASS (2) |
| Q3-ref-fin | tests/test_quench.f90:210 (`test_q3_refinement`:189) | Quench refinement finest-level speed error < 0.05 | rel err < 0.05 | tests/test_quench.f90:6 | 0.00556 | 8.99 | PASS (2) |
| Q3b | tests/test_quench.f90:161 (`test_q3a_grid`:152) | Window independence \|u_W1 - u_W2\|/u_W2 < 0.015 (13 cases) | rel diff < 0.015 | tests/test_quench.f90:8 | 0.000415 | 36.1 | PASS (13) |
| Q3c | tests/test_quench.f90:224 (`test_q3c_mapping`:214) | Quench off (h_fb=0) == Track 1 fin1d bitwise | 0 bit mismatches | tests/test_quench.f90:9 | 0 violations | - | PASS (2) |
| Q3d | tests/test_quench.f90:284 (`test_q3d_energy`:271) | Energy residual of moving quench front under frozen bound | \|R\|/bound <= 1 | tests/test_quench.f90:10 | 0.0124 | 80.6 | PASS (4) |
| Q3e-eq7 | tests/test_quench.f90:304 (`test_q3e_analytical_and_validation`:288) | quench_yamanouchi_speed satisfies Yamanouchi Eq.(7) | rel diff <= 10*eps (2.22e-15) | tests/test_quench.f90:11 | 8.53e-16 | 2.6 | PASS (5) |
| Q3e-asymp | tests/test_quench.f90:311 (`test_q3e_analytical_and_validation`:288) | quench_yamanouchi_speed approaches Eq.(9) at Phi=1000 | rel diff <= 6e-4 | tests/test_quench.f90:11 | 0.0005 | 1.2 | PASS (1) |
| Q3e-val | tests/test_quench.f90:318 (`test_q3e_analytical_and_validation`:288) | Quench input validation status codes | expected status code | tests/test_quench.f90:11 | status/behaviour ok | - | PASS (8) |

Total V2 checks: 158; families: 39; failing: 0.
