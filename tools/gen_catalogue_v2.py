#!/usr/bin/env python3
"""Generate docs/v2_test_catalogue.md from V2 test sources and outputs.

usage:
  gen_catalogue_v2.py FIN_SRC FIN_REL FIN_DBG OUT_MD [QUENCH_SRC QUENCH_REL QUENCH_DBG]

* file:line of every test is looked up in the source (line containing fragment / criterion marker);
* handles Fortran es11.3 3-digit exponents without 'E' (e.g. 1.798+308);
* FAILS if any [PASS]/[FAIL] line is unclaimed, if any family matches nothing,
  or if release and debug runs differ in check names or statuses.
"""
import hashlib
import re
import sys


def parse_float(s):
    m = re.match(r'^([-+]?[0-9.]+)([+-][0-9]+)$', s)
    if m:
        return float(m.group(1) + 'e' + m.group(2))
    return float(s)


def parse_checks(path):
    checks = []
    rx = re.compile(r'^\[(PASS|FAIL)\] (.*?) : +([-+0-9.Ee]+)$')
    for line in open(path, 'r', encoding='utf-8').read().splitlines():
        m = rx.match(line)
        if m:
            checks.append([m.group(2), parse_float(m.group(3)), m.group(1), False])
    return checks


def load_suite(src_path, rel_path, dbg_path):
    src = open(src_path, 'r', encoding='utf-8').read().splitlines()
    src_sha = hashlib.sha256(open(src_path, 'rb').read()).hexdigest()
    rel = parse_checks(rel_path)
    dbg = parse_checks(dbg_path)
    sig = lambda cs: sorted((c[0], c[2]) for c in cs)
    if sig(rel) != sig(dbg):
        sys.exit(f'release and debug runs differ in {src_path}')
    return src, src_sha, rel


def find_line(src, fragment, region):
    contains = next(i for i, l in enumerate(src) if l.strip() == 'contains')
    rng = range(contains + 1, len(src)) if region == 'code' else range(0, contains)
    for i in rng:
        if fragment in src[i]:
            return i + 1
    sys.exit(f'fragment not found ({region}): {fragment}')


def sub_line(src, name):
    i = next((i for i, l in enumerate(src) if re.match(r'^\s*subroutine ' + name + r'\b', l)), None)
    if i is None:
        sys.exit(f'subroutine not found: {name}')
    return i + 1


def collect_families(src, rel, fname, specs):
    out = []
    for sp in specs:
        id_, subr, frag, deriv, prop, crit, rx, mode, thr, fmt, zero_detail, absval = sp
        items = [c for c in rel if re.search(rx, c[0]) and not c[3]]
        if not items:
            sys.exit(f'family matches nothing: {id_} (regex: {rx})')
        for c in items:
            c[3] = True
        vals = [0.0 if zero_detail else (abs(c[1]) if absval else c[1]) for c in items]
        st = 'PASS' if all(c[2] == 'PASS' for c in items) else 'FAIL'
        n = len(vals)
        if mode == 'le':
            w = max(vals)
            meas = fmt.format(w)
            marg = fmt.format(thr / w) if w > 0 else 'inf'
        elif mode == 'ge':
            w = min(vals)
            meas = fmt.format(w)
            marg = fmt.format(w / thr)
        elif mode == 'win':
            meas = '{:.4g}..{:.4g}'.format(min(vals), max(vals))
            lo, hi = thr
            w_lo = min(vals) - lo
            w_hi = hi - max(vals)
            marg = fmt.format(min(w_lo, w_hi)) if (hi > lo) else '-'
        elif mode == 'zero':
            meas = '0 violations' if not zero_detail else 'status/behaviour ok'
            marg = '-'
        else:
            sys.exit(f'unknown mode: {mode}')
        fline = find_line(src, frag, 'code')
        sline = sub_line(src, subr)
        dline = find_line(src, deriv, 'head') if deriv else None
        dref = f'{fname}:{dline}' if dline else f'{fname}:{fline}'
        out.append((id_, f'{fname}:{fline} (`{subr}`:{sline})', prop, crit, dref, meas, marg, f'{st} ({n})'))
    unclaimed = [c[0] for c in rel if not c[3]]
    if unclaimed:
        sys.exit(f'unclaimed lines in {fname}:\n' + '\n'.join(unclaimed))
    return out


FIN_SPECS = [
    ('Q1a-1a', 'test_q1a_steady', "Q1a-1a steady", 'Q1a-1a :', 'Steady fin dir/ins uniform n=200 vs analytical', 'rel err < 1e-4', r'^Q1a-1a ', 'le', 1e-4, '{:.3g}', False, False),
    ('Q1a-1b', 'test_q1a_steady', "Q1a-1b steady", 'Q1a-1b :', 'Steady fin dir/ins uniform spatial order', '1.90 < p < 2.10', r'^Q1a-1b ', 'win', (1.90, 2.10), '{:.3g}', False, False),
    ('Q1a-1c-err', 'test_q1a_steady', "Q1a-1c-err steady", 'Q1a-1c :', 'Steady fin dir/ins stretched n=200 vs analytical', 'rel err < 2e-4', r'^Q1a-1c-err ', 'le', 2e-4, '{:.3g}', False, False),
    ('Q1a-1c-ord', 'test_q1a_steady', "Q1a-1c-ord steady", 'Q1a-1c :', 'Steady fin dir/ins stretched spatial order', '1.85 < p < 2.15', r'^Q1a-1c-ord ', 'win', (1.85, 2.15), '{:.3g}', False, False),
    ('Q1a-2a', 'test_q1a_steady', "Q1a-2a steady", 'Q1a-2a :', 'Steady fin dir/dir uniform n=200 vs analytical', 'rel err < 1e-4', r'^Q1a-2a ', 'le', 1e-4, '{:.3g}', False, False),
    ('Q1a-2b', 'test_q1a_steady', "Q1a-2b steady", 'Q1a-2b :', 'Steady fin dir/dir uniform spatial order', '1.90 < p < 2.10', r'^Q1a-2b ', 'win', (1.90, 2.10), '{:.3g}', False, False),
    ('Q1a-3', 'test_q1a_steady', "Q1a-3 uniform", 'Q1a-3  :', 'Steady insulated fin + uniform source exact (unif & stretch)', '|T - Tex|/(eps*Tex) <= 100', r'^Q1a-3 ', 'le', 100.0, '{:.3g}', False, False),
    ('Q1b', 'test_q1b_eigenmode', "Q1b var-dt/var-theta", 'Q1b    :', 'Discrete cosine eigenmode (p=1,3; fixed & var dt/theta)', '|T - Tex|/tol <= 1', r'^Q1b ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2a-grp', 'test_q2_audit_and_mutations', "Q2a ', merge", 'Q2a    :', '216-case energy audit grouped (6 x 36 cases)', '|R|/bound <= 1', r'^Q2a ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2a-1', 'test_q2_audit_and_mutations', "Q2a-1 all 216", 'Q2a    :', '216-case frozen grid worst energy residual ratio', '|R|/bound <= 1 (216 runs)', r'^Q2a-1 ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2a-2', 'test_q2_audit_and_mutations', "Q2a-2 fin1d_audit", 'Q2a    :', 'Library fin1d_audit == independent oracle bitwise (216 runs)', 'mismatch = 0', r'^Q2a-2 ', 'zero', None, '{:.3g}', False, False),
    ('Q2b', 'test_q2_audit_and_mutations', "Q2b n=1 bc=", 'Q2b    :', 'n=1 boundary energy audit (variable dt, all BCs)', '|R|/bound <= 1', r'^Q2b ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2c-1', 'test_q2_audit_and_mutations', "Q2c-1 quad residual", 'Q2c    :', 'Quad-precision residual difference |R_dp - R_qp|/bound', '|R_dp - R_qp|/bound <= 1', r'^Q2c-1 ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2c-2', 'test_q2_audit_and_mutations', "Q2c-2 quad last-step", 'Q2c    :', 'Last-step backward error in quad <= 10*eps*(|A||T|+|b|)', 'ratio <= 1', r'^Q2c-2 ', 'le', 1.0, '{:.3g}', False, False),
    ('Q2-M1', 'test_q2_audit_and_mutations', "Q2-M1 wrong theta", 'Q2d    :', 'Mutant: wrong theta weight in loss detected', '|R|/bound >= 100', r'^Q2-M1 ', 'ge', 100.0, '{:.3g}', False, False),
    ('Q2-M2', 'test_q2_audit_and_mutations', "Q2-M2 perturbed h_sink", 'Q2d    :', 'Mutant: perturbed h_sink detected', '|R|/bound >= 100', r'^Q2-M2 ', 'ge', 100.0, '{:.3g}', False, False),
    ('Q2-M3', 'test_q2_audit_and_mutations', "Q2-M3 sink at wrong", 'Q2d    :', 'Mutant: h_sink at wrong time level detected', '|R|/bound >= 100', r'^Q2-M3 ', 'ge', 100.0, '{:.3g}', False, False),
    ('Q2-M4', 'test_q2_audit_and_mutations', "Q2-M4a perturbed dt", 'Q2d    :', 'Mutants: wrong/constant dt in variable-dt audit detected', '|R|/bound >= 100', r'^Q2-M4', 'ge', 100.0, '{:.3g}', False, False),
    ('Q2e', 'test_q2e_symmetry', "Q2e uniform", 'Q2e    :', 'Bitwise conductance symmetry g_e(i)==g_w(i+1) (unif & stretch)', 'violations = 0', r'^Q2e ', 'zero', None, '{:.3g}', False, False),
    ('Q4-sp-u', 'test_q4_mms_convergence', "Q4-space-unif", 'Q4     :', 'MMS spatial convergence (CN, uniform, varying h, T_f)', '1.90 < p < 2.10', r'^Q4-space-unif ', 'win', (1.90, 2.10), '{:.3g}', False, False),
    ('Q4-sp-s', 'test_q4_mms_convergence', "Q4-space-stretch", 'Q4     :', 'MMS spatial convergence (CN, stretched, varying h, T_f)', '1.85 < p < 2.15', r'^Q4-space-stretch ', 'win', (1.85, 2.15), '{:.3g}', False, False),
    ('Q4-tm-e', 'test_q4_mms_convergence', "Q4-time-exp", 'Q4     :', 'MMS temporal order (explicit theta=0)', '0.90 < p < 1.15', r'^Q4-time-exp ', 'win', (0.90, 1.15), '{:.3g}', False, False),
    ('Q4-tm-i', 'test_q4_mms_convergence', "Q4-time-imp", 'Q4     :', 'MMS temporal order (implicit theta=1)', '0.90 < p < 1.15', r'^Q4-time-imp ', 'win', (0.90, 1.15), '{:.3g}', False, False),
    ('Q4-tm-c', 'test_q4_mms_convergence', "Q4-time-cn", 'Q4     :', 'MMS temporal order (CN midpoint t + 0.5*dt)', '1.90 < p < 2.10', r'^Q4-time-cn ', 'win', (1.90, 2.10), '{:.3g}', False, False),
    ('Q4-tm-v', 'test_q4_mms_convergence', "Q4-time-var", 'Q4     :', 'MMS temporal order (variable-dt CN alternating 0.75/1.25 dt)', '1.90 < p < 2.10', r'^Q4-time-var ', 'win', (1.90, 2.10), '{:.3g}', False, False),
    ('Q5a', 'test_q5a_validation', "Q5a fin_init n=0", 'Q5a    :', 'Input validation status codes & untouched state', 'expected status code', r'^Q5a ', 'zero', None, '{:.3g}', True, False),
    ('Q5b', 'test_q5b_fp_environment', "Q5b-init ", 'Q5b    :', 'IEEE FP flags clear & halting modes unchanged (init & step)', '0 flag/mode changes', r'^Q5b-', 'zero', None, '{:.3g}', True, False),
    ('Q5c', 'test_q5c_acceptance_region', "Q5c acceptance region", 'Q5c    :', 'Acceptance region across {1e-10, 1, 1e10} (17496 checks)', 'violations = 0', r'^Q5c ', 'zero', None, '{:.3g}', False, False),
    ('Q5d', 'test_q5d_random_sweep', "Q5d-init 20000", 'Q5d    :', '40000-sample random sweep (20k fin_init + 20k fin_step)', '0 FPE traps, 0 violations', r'^Q5d-', 'zero', None, '{:.3g}', False, False),
    # --- POST-AUDIT (docs/v2_audit_addendum.md; added after independent audit, NOT pre-registered) ---
    ('A3a-temp-di', 'test_a3_perimeter', "A3a-temp dir/ins", 'A3a :', 'Post-audit: steady dir/ins at P in {0.5,2,7.3} vs analytical', 'rel err < 1e-4', r'^A3a-temp dir/ins ', 'le', 1e-4, '{:.3g}', False, False),
    ('A3a-en-di', 'test_a3_perimeter', "A3a-en dir/ins", 'A3a :', 'Post-audit: stored energy dir/ins at P in {0.5,2,7.3} vs E_exact(P)', 'rel err < 1e-4', r'^A3a-en ', 'le', 1e-4, '{:.3g}', False, False),
    ('A3a-temp-dd', 'test_a3_perimeter', "A3a-temp dir/dir", 'A3a :', 'Post-audit: steady dir/dir at P in {0.5,2,7.3} vs analytical', 'rel err < 1e-4', r'^A3a-temp dir/dir ', 'le', 1e-4, '{:.3g}', False, False),
    ('A3a-src-T', 'test_a3_perimeter', "A3a-src T", 'A3a :', 'Post-audit: insulated+source exact T at P in {0.5,2,7.3}', '|T - Tex|/(eps*Tex) <= 100', r'^A3a-src T ', 'le', 100.0, '{:.3g}', False, False),
    ('A3a-src-qg', 'test_a3_perimeter', "A3a-src q_gen", 'A3a :', 'Post-audit: q_gen_step exact at P in {0.5,2,7.3}', '|q - Q|/(eps*Q) <= 100', r'^A3a-src q_gen ', 'le', 100.0, '{:.3g}', False, False),
    ('A3a-src-ql', 'test_a3_perimeter', "A3a-src q_loss", 'A3a :', 'Post-audit: q_loss_step exact at P in {0.5,2,7.3}', '|q - Q|/(eps*Q) <= 100', r'^A3a-src q_loss ', 'le', 100.0, '{:.3g}', False, False),
    ('A4-fin-step', 'test_a4_fin_validation', "A4 fin_step t_f=+Inf", 'A4  :', 'Post-audit: fin_step t_f/qvol/dt rejection codes, state untouched', 'expected status code', r'^A4 fin_step ', 'zero', None, '{:.3g}', True, False),
    ('A4-fin-lg', 'test_a4_fin_validation', "A4 fin_lambda_g uninit", 'A4  :', 'Post-audit: fin_lambda_g validation and parity with 2/fin_max_stable_dt', 'expected status code / 10*eps parity', r'^A4 fin_lambda_g ', 'zero', None, '{:.3g}', True, False),
    ('A4-fin-init', 'test_a4_fin_validation', "A4 fin_init failed (n=0)", 'A4  :', 'Post-audit: failed fin_init/fin_init_uniform leaves prior state bitwise intact', 'state unchanged', r'^A4 fin_init', 'zero', None, '{:.3g}', True, False),
]


QUENCH_SPECS = [
    ('Q3a', 'test_q3a_grid', "Q3a ", 'Q3a    :', 'Quench speed vs Yamanouchi Eq. (8) across 13-case grid', '|u_num - u_an|/u_an < 0.05', r'^Q3a ', 'le', 0.05, '{:.3g}', False, False),
    ('Q3-ref-mon', 'test_q3_refinement', "Q3-ref monotone", 'Q3-ref :', 'Quench speed error decreases monotonically with refinement', 'monotone decrease', r'^Q3-ref monotone', 'zero', None, '{:.3g}', True, False),
    ('Q3-ref-ord', 'test_q3_refinement', "Q3-ref order", 'Q3-ref :', 'Quench front spatial convergence order (finest pair)', '0.75 < p < 1.30', r'^Q3-ref order', 'win', (0.75, 1.30), '{:.3g}', False, False),
    ('Q3-ref-fin', 'test_q3_refinement', "Q3-ref finest", 'Q3-ref :', 'Quench refinement finest-level speed error < 0.05', 'rel err < 0.05', r'^Q3-ref finest', 'le', 0.05, '{:.3g}', False, False),
    ('Q3b', 'test_q3a_grid', "Q3b ", 'Q3b    :', 'Window independence |u_W1 - u_W2|/u_W2 < 0.015 (13 cases)', 'rel diff < 0.015', r'^Q3b ', 'le', 0.015, '{:.3g}', False, False),
    ('Q3c', 'test_q3c_mapping', "Q3c mapping", 'Q3c    :', 'Quench off (h_fb=0) == Track 1 fin1d bitwise', '0 bit mismatches', r'^Q3c ', 'zero', None, '{:.3g}', False, False),
    ('Q3d', 'test_q3d_energy', "Q3d quench energy", 'Q3d    :', 'Energy residual of moving quench front under frozen bound', '|R|/bound <= 1', r'^Q3d ', 'le', 1.0, '{:.3g}', False, False),
    ('Q3e-eq7', 'test_q3e_analytical_and_validation', "Q3e Eq.(7)", 'Q3e    :', 'quench_yamanouchi_speed satisfies Yamanouchi Eq.(7)', 'rel diff <= 10*eps (2.22e-15)', r'^Q3e Eq', 'le', 2.220446049250313e-15, '{:.3g}', False, False),
    ('Q3e-asymp', 'test_q3e_analytical_and_validation', "Q3e asymptote", 'Q3e    :', 'quench_yamanouchi_speed approaches Eq.(9) at Phi=1000', 'rel diff <= 6e-4', r'^Q3e asymp', 'le', 6.0e-4, '{:.3g}', False, False),
    ('Q3e-val', 'test_q3e_analytical_and_validation', "Q3e quench_init", 'Q3e    :', 'Quench input validation status codes', 'expected status code', r'^Q3e (quench_init|quench_step)', 'zero', None, '{:.3g}', True, False),
    # --- POST-AUDIT (docs/v2_audit_addendum.md; added after independent audit, NOT pre-registered) ---
    ('A1', 'test_a1_quench_d1', "A1 uninit quench_step", 'A1  :', 'Post-audit D1: no crash and non-ok status after any rejected quench_init', 'status non-ok, no crash', r'^A1 ', 'zero', None, '{:.3g}', True, False),
    ('A2a', 'test_a2_front_position', "A2a ", 'A2  :', 'Post-audit: absolute front position vs x_seed + u_an*t', '|xf - xex| / (0.025*u*t + 1.5*dx) <= 1', r'^A2a ', 'le', 1.0, '{:.3g}', False, False),
    ('A2-ref', 'test_a2_front_position', "A2-ref monotone", 'A2  :', 'Post-audit: absolute position error decreases with refinement', 'monotone decrease', r'^A2-ref ', 'zero', None, '{:.3g}', True, False),
    ('A2b', 'test_a2_front_position', "A2b uniform interp", 'A2  :', 'Post-audit: quench_front_position on 3 hand-computed profiles', '|xf - x_exact| <= 10*eps', r'^A2b ', 'le', 1.0, '{:.3g}', False, False),
    ('A3b-speed', 'test_a3_quench_perimeter', "A3b-speed", 'A3b :', 'Post-audit: quench speed at P in {0.5,2,7.3}', '|u_num - u_an|/u_an < 0.05', r'^A3b-speed ', 'le', 0.05, '{:.3g}', False, False),
    ('A3b-win', 'test_a3_quench_perimeter', "A3b-win", 'A3b :', 'Post-audit: window independence at P in {0.5,2,7.3}', 'rel diff < 0.015', r'^A3b-win ', 'le', 0.015, '{:.3g}', False, False),
    ('A3b-aud', 'test_a3_quench_perimeter', "A3b-aud", 'A3b :', 'Post-audit: energy audit at P in {0.5,2,7.3}', '|R|/bound <= 1', r'^A3b-aud ', 'le', 1.0, '{:.3g}', False, False),
    ('A3b-E', 'test_a3_quench_perimeter', "A3b-scale E", 'A3b :', 'Post-audit: E(P)/(P*E(1)) = 1 (threshold amended post-result: docs/v2_audit_amendment_r1.md; original 1e-12 FAILED at P=7.3, 2.035e-12)', '|E(P)/(P E(1)) - 1| <= 1e-10', r'^A3b-scale E ', 'le', 1e-10, '{:.3g}', False, False),
    ('A3b-Q', 'test_a3_quench_perimeter', "A3b-scale Qloss", 'A3b :', 'Post-audit: Q_loss(P)/(P*Q_loss(1)) = 1', '|Q(P)/(P Q(1)) - 1| <= 1e-10', r'^A3b-scale Qloss ', 'le', 1e-10, '{:.3g}', False, False),
    ('A4-q', 'test_a4_quench_validation', "A4 qinit t_sat=+Inf", 'A4  :', 'Post-audit: complete quench validation codes and state preserved after failed init', 'expected status code / state unchanged', r'^A4 q', 'zero', None, '{:.3g}', True, False),
]


def main():
    args = sys.argv[1:]
    if len(args) not in (4, 7):
        sys.exit('usage: gen_catalogue_v2.py FIN_SRC FIN_REL FIN_DBG OUT_MD [QUENCH_SRC QUENCH_REL QUENCH_DBG]')

    fin_src_path, fin_rel_path, fin_dbg_path, out_path = args[:4]
    fin_src, fin_sha, fin_rel = load_suite(fin_src_path, fin_rel_path, fin_dbg_path)
    rows = collect_families(fin_src, fin_rel, 'tests/test_fin1d.f90', FIN_SPECS)
    total_checks = len(fin_rel)
    total_fail = sum(1 for c in fin_rel if c[2] == 'FAIL')
    header_sources = f'`tests/test_fin1d.f90` (SHA-256 `{fin_sha}`)'

    if len(args) == 7:
        q_src_path, q_rel_path, q_dbg_path = args[4:7]
        q_src, q_sha, q_rel = load_suite(q_src_path, q_rel_path, q_dbg_path)
        rows.extend(collect_families(q_src, q_rel, 'tests/test_quench.f90', QUENCH_SPECS))
        total_checks += len(q_rel)
        total_fail += sum(1 for c in q_rel if c[2] == 'FAIL')
        header_sources += f' and `tests/test_quench.f90` (SHA-256 `{q_sha}`)'

    hdr = f"""# V2 Test Catalogue

Generated automatically by `tools/gen_catalogue_v2.py` from {header_sources} and the outputs of `make test` (release) and `make test-debug` (runtime checks + FPE traps verified identical in check names and statuses).
Do not edit by hand.

* Measured (worst) = largest error/ratio across the family, or smallest value for `ge` criteria, or `[min..max]` for window criteria.
* Margin = criterion limit divided by worst measured value (or worst/limit for `ge`, or min distance to window edges).

| ID | Defined (check call; test routine) | Property | Criterion | Pre-Reg Ref | Measured (worst) | Margin | Result |
| --- | --- | --- | --- | --- | --- | --- | --- |
"""
    esc = lambda t: t.replace('|', '\\|')
    body = '\n'.join('| ' + ' | '.join(esc(x) for x in r) + ' |' for r in rows)
    ftr = f"\n\nTotal V2 checks: {total_checks}; families: {len(rows)}; failing: {total_fail}.\n"
    with open(out_path, 'w', encoding='utf-8', newline='\n') as f:
        f.write(hdr + body + ftr)
    print(f'wrote {out_path}: {len(rows)} families, {total_checks} checks, {total_fail} failing')


if __name__ == '__main__':
    main()
