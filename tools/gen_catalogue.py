#!/usr/bin/env python3
"""Generate docs/test_catalogue.md from the test source and the test output.

usage: gen_catalogue.py TEST_SOURCE RELEASE_OUTPUT DEBUG_OUTPUT OUT_MD

* file:line of every test is looked up in the source (first line containing a fragment of the check
  name / the derivation marker), so it follows the code;
* measured value and margin come from the printed detail of the check in the release run;
* the script FAILS if a [PASS]/[FAIL] output line is not claimed by exactly one family, or if a family
  matches nothing, or if release and debug runs differ in their set of check names / statuses.
"""
import hashlib
import re
import sys

src_path, rel_path, dbg_path, out_path = sys.argv[1:5]
src = open(src_path).read().splitlines()
src_sha = hashlib.sha256(open(src_path, 'rb').read()).hexdigest()
TEST_FILE = 'tests/test_conduction.f90'
CONTAINS = next(i for i, l in enumerate(src) if l.strip() == 'contains')


def parse(path):
    checks, rows = [], []
    for l in open(path).read().splitlines():
        m = re.match(r'^\[(PASS|FAIL)\] (.*?) : +([-+0-9.Ee]+)$', l)
        if m:
            checks.append([m.group(2), float(m.group(3)), m.group(1), False])
        m = re.match(r'^\s+(E1a|E1b|E1c|E2a|E2b|E4 mutant|E6 n=1)\s+([\d.]+)\s+(slab|cyl)\s+(\d+)\s+(\d+)\s+'
                     r'(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(PASS|FAIL)', l)
        if m:
            rows.append([m.group(1) + ' ' + m.group(3) + ' th=' + m.group(2), float(m.group(10)), m.group(11), False])
    return checks, rows


checks, rows = parse(rel_path)
dchecks, drows = parse(dbg_path)
sig = lambda cs: sorted((c[0], c[2]) for c in cs)
if sig(checks) != sig(dchecks) or sig(rows) != sig(drows):
    sys.exit('release and debug runs differ in their check names/statuses')


def find(fragment, region):
    """1-based line of the first source line containing `fragment`; region 'code' (after contains) or 'head'."""
    rng = range(CONTAINS + 1, len(src)) if region == 'code' else range(0, CONTAINS)
    for i in rng:
        if fragment in src[i]:
            return i + 1
    sys.exit('fragment not found in source: ' + fragment)


def sub_line(name):
    i = next((i for i, l in enumerate(src) if re.match(r'^\s*subroutine ' + name + r'\b', l)), None)
    if i is None:
        sys.exit('subroutine not found: ' + name)
    return i + 1


def fam(rx, rowfam=False):
    pool = rows if rowfam else checks
    return [c for c in pool if re.search(rx, c[0]) and not c[3]]


out = []


def add(id_, subr, frag, deriv, prop, crit, rx, mode, thr=None, fmt='{:.3g}', rowtype=None, zero_detail=False, absval=False):
    if rowtype is not None:
        items = [c for c in rows if rowtype(c[0]) and not c[3]]
    else:
        items = fam(rx)
    if not items:
        sys.exit('family matches nothing: ' + id_)
    for c in items:
        c[3] = True
    vals = [0.0 if zero_detail else (abs(c[1]) if absval else c[1]) for c in items]
    st = 'PASS' if all(c[2] == 'PASS' for c in items) else 'FAIL'
    n = len(vals)
    if mode == 'frac':
        w = max(vals); meas = fmt.format(w); marg = fmt.format(1 / w) if w > 0 else 'inf'
    elif mode == 'ge':
        w = min(vals); meas = fmt.format(w); marg = fmt.format(w / thr)
    elif mode == 'le':
        w = max(vals); meas = fmt.format(w); marg = fmt.format(thr / w) if w > 0 else 'inf'
    elif mode == 'zero':
        meas = '0 violations' if not zero_detail else 'status codes as expected'; marg = '-'
    elif mode == 'win':
        meas = '{:.4g}..{:.4g}'.format(min(vals), max(vals)); marg = '-'
    elif mode == 'min':
        meas = 'min ' + fmt.format(min(vals)); marg = '-'
    elif mode == 'raw':
        meas = fmt.format(max(vals)) + ' (limit not printed)'; marg = '-'
    elif mode == 'iters':
        meas = '{:d}..{:d} iterations'.format(int(min(vals)), int(max(vals))); marg = '-'
    else:
        sys.exit('bad mode')
    fline = find(frag, 'code')
    sline = sub_line(subr)
    dline = find(deriv, 'head') if deriv else None
    d = f'{TEST_FILE}:{dline}' if dline else f'{TEST_FILE}:{fline} (criterion inline at the check)'
    out.append((id_, f'{TEST_FILE}:{fline} (`{subr}`:{sline})', prop, crit, d, meas, marg, f'{st} ({n})'))


F = lambda rx: rx
add('V1-a', 'test_slab_vs_analytic', "slab transient vs series (Bi=1", None, 'Transient slab vs analytical series, Bi=1',
    'max error < 1e-5', r'Bi=1, Fo', 'le', 1e-5)
add('V1-b', 'test_slab_vs_analytic', "slab transient vs series (Bi=10", None, 'Transient slab vs analytical series, Bi=10',
    'max error < 1e-4', r'Bi=10, Fo', 'le', 1e-4)
add('V1-c', 'test_cylinder_steady', "cylinder steady with source", None, 'Steady cylinder with source vs closed form',
    'relative error < 1e-4', r'cylinder steady', 'le', 1e-4)
add('V1-d', 'test_spatial_order', "spatial order (finest pair)", None, 'Spatial order (Crank-Nicolson)', '1.8 < p < 2.3',
    r'^spatial order \(finest', 'win', (1.8, 2.3))
add('V1-e', 'test_temporal_order', "'temporal order '", None, 'Temporal order explicit / implicit / CN',
    '0.9 < p < 1.2 (explicit, implicit); 1.8 < p < 2.3 (CN)', r'^temporal order', 'win', (0, 0))
add('V1-f', 'test_explicit_stability', "explicit dt limit equals", None, 'Explicit stability limit = 0.5 dr^2/alpha',
    '|relative difference| < 1e-9', r'explicit dt limit', 'le', 1e-9, absval=True)
add('V1-g', 'test_explicit_stability', "stays bounded", None, 'Explicit run at 0.9 dt_max stays bounded', 'max|T| < 1',
    r'stays bounded', 'le', 1.0)
add('V1-h', 'test_explicit_stability', "blows up", None, 'Explicit run at 1.1 dt_max blows up', 'max|T| > 1e3',
    r'blows up', 'ge', 1e3)
add('E1/E2/E6', 'test_energy_audit', 'subroutine audit_run', 'Frozen bound (derived in step1d.md',
    'Energy residual under the frozen bound (E1a, E1b, E1c, E2a, E2b, n = 1)', '|R|/bound <= 1', None, 'le', 1.0,
    rowtype=lambda n: not n.startswith('E4'))
add('E4', 'test_energy_audit', 'subroutine audit_run', 'Mutation test E4', 'Mutant: wrong theta weight in the loss is detected',
    '|R|/bound >= 100', None, 'ge', 100.0, rowtype=lambda n: n.startswith('E4'))
add('E5', 'test_energy_audit', 'E5 module == oracle bitwise', 'Module-vs-oracle (test E5)',
    'Library audit module == independent oracle, bitwise (28 runs)', 'mismatching cases = 0', r'^E5', 'zero')
add('K1', 'test_kahan', 'Kahan 1e6 x 0.1', 'Kahan unit', 'Kahan sum 1e6 x 0.1 vs quad reference', '|err| <= eps*ref',
    r'^Kahan', 'le', 1.0)
add('K2', 'test_kahan', 'plain sum is >= 100 eps off', 'Kahan unit', 'Plain sum is >= 100 eps off (test discriminates)',
    '>= 100 eps', r'plain sum', 'ge', 100.0)
add('K3', 'test_kahan', 'ksum equals the kadd loop', 'Kahan unit', 'Library ksum == kadd loop == oracle, bitwise',
    'bitwise equal', r'bitwise$', 'zero')
add('E3a', 'test_steady_direct', "E3a steady balance", 'E3a (direct steady solution)', 'Direct steady balance g_b (T_n - t_inf) = P',
    '|flux - P| <= 10 n eps S_ss', r'^E3a steady', 'le', 1.0)
add('F2', 'test_steady_direct', "E3a mutant", 'F2 mutations', 'Mutants (a) g_e(50)*(1+1e-6), (c) qvol*(1+1e-6) are detected',
    '|flux - P| >= 10 x E3a bound', r'^E3a mutant', 'ge', 10.0)
add('E3b-F1a', 'test_steady_march', "E3b F1a last-step", 'F1a (backward error', 'Backward error of the last implicit step (quad residual)',
    '<= 10 eps ((|A||T|) + |b|)', r'F1a', 'le', 1.0)
add('E3b-F1b', 'test_steady_march', "E3b F1b contraction", 'F1b (contraction)', 'Contraction of successive differences',
    '||dT_N|| <= r1^(N-1) ||dT_1||', r'F1b contraction', 'le', 1.0)
add('E3b-nv', 'test_steady_march', "E3b F1b is not vacuous", 'Non-vacuity', 'F1b is not vacuous', 'bound >= 1e3 eps ||T||',
    r'not vacuous', 'ge', 1e3)
add('E3b-aud', 'test_steady_march', "E3b audited step", 'Afterwards one more AUDITED step', 'Audited step at the steady state',
    '|R|/bound <= 1', r'^E3b audited', 'le', 1.0)
add('P8-5a', 'test_steady_march', "P8-5a lambda_min converged", 'P8-5  lambda_min', 'lambda_min (E3b) converged',
    'relative change <= 1e-13 within 20000 iterations', r'^P8-5a', 'iters')
add('P8-5b', 'test_steady_march', "P8-5b lambda_min plateau", 'P8-5  lambda_min', 'lambda_min plateau (200 further iterations)',
    'change <= 1e-13 relative', r'^P8-5b', 'le', 1e-13)
add('R1', 'test_input_validation', "'rod_init ' // label", 'INPUT VALIDATION (Phase 3)',
    'Rejection of invalid rod_init / rod_step / rod_max_stable_dt inputs (every path and boundary)',
    'expected status code; state untouched', r'^(rod_init|rod_step|rod_max_stable_dt)', 'zero', zero_detail=True)
add('R2', 'test_io_validation', "'t_end/dt = 500 accepted'", 'INPUT VALIDATION (Phase 3)',
    'Rejection of invalid run parameters (io)', 'expected status code', r'^(t_end|dt [<=]|nsteps|output_every)', 'zero',
    zero_detail=True)
add('P8-1', 'env_case', "'P8-1 ' // label", 'P8-1  rod_init must not change', 'rod_init leaves flags and halting modes unchanged; overflow inputs rejected',
    'status as expected, flags clear, halting modes unchanged', r'^P8-1 ', 'zero', zero_detail=True)
add('P8-2', 'test_init_range', "P8-2 acceptance region", 'P8-2  acceptance region', 'No realistic input is rejected by the magnitude pre-check',
    '1296 combinations accepted, derived quantities sane', r'^P8-2', 'zero')
add('P8-3', 'test_init_range', "P8-3 exception sweep", 'P8-3  exception sweep', 'No FP exception, accepted rods are sane (40000 random sets)',
    'violations = 0', r'^P8-3', 'zero')
add('P8-6', 'test_init_range', "P8-6 no accepted rod", 'P8-6  (added after', 'No conductance underflowed to 0 in an accepted rod',
    'violations = 0', r'^P8-6', 'zero')
add('I1', 'test_insulated_uniform', "' max|T-Texact|/tol'", '!   I1  uniform T', 'h = 0, uniform T, no source: T unchanged, loss = 0',
    'max|T - T0| <= N 20 eps T0 (2 + theta L)', r'^I1 ', 'frac')
add('I2a', 'test_insulated_relax', "I2 relaxation to the mean", '!   I2  non-uniform', 'h = 0, non-uniform T relaxes to the mean',
    'error <= decay + rounding', r'^I2 relaxation', 'frac')
add('I2b', 'test_insulated_relax', "I2 energy conserved", '!   I2  non-uniform', 'h = 0: energy under the frozen bound', '|R|/bound <= 1',
    r'^I2 energy', 'le', 1.0)
add('I3', 'test_insulated_uniform', "' max|T-Texact|/tol'", '!   I3  uniform T with source', 'h = 0, uniform source: T = T0 + qvol t/(rho cp)',
    '<= (N 20 (3 + theta L) + 4) eps Tmax', r'^I3 ', 'frac')
add('I4', 'test_insulated_relax', "' max|dT - qt/(rho cp)|/tol'", '!   I4  non-uniform', 'Linearity: (with source) - (without) = qvol t/(rho cp)',
    '<= 2 (N 20 (3 + theta L) + 4) eps Tmax', r'^I4 ', 'frac')
add('I5i', 'test_insulated_slab_mode', "I5(i) ", '!   I5  insulated slab', 'Insulated slab eigenmode: numerical = Tm + A g^N v',
    '<= (N 20 (2 + theta L) + 2N + 10) eps T', r'^I5\(i\)', 'frac')
add('I5t', 'test_insulated_slab_mode', "I5 temporal order", '!   I5  insulated slab', 'Temporal order against exp(-lambda_d t): explicit, implicit, CN',
    '[0.9,1.2], [0.9,1.2], [1.8,2.3]', r'^I5 temporal', 'win', (0, 0))
add('I5s', 'test_insulated_slab_mode', "I5(ii) spatial order", '!   I5  insulated slab', 'Spatial order against the continuous solution',
    '1.9 < p < 2.1', r'^I5\(ii\)', 'win', (1.9, 2.1))
add('I6r', 'test_insulated_cylinder_mode', "I6 first positive root", '!   I6  insulated cylinder', 'First root of J1 by bisection',
    '|zeta - 3.8317059702| < 1e-9', r'^I6 first', 'le', 1e-9)
add('I6s', 'test_insulated_cylinder_mode', "I6 spatial order", '!   I6  insulated cylinder', 'Insulated cylinder J0 mode: spatial order',
    '1.8 < p < 2.3', r'^I6 spatial', 'win', (1.8, 2.3))
add('B7a', 'test_surface_temperature', "B7 h = 0: ts == T_n", '!   B7  surface temperature', 'h = 0: ts == T_n bitwise, no NaN', 'bitwise',
    r'^B7 h = 0', 'zero')
add('B7b', 'test_surface_temperature', "B7 h = 1e12", '!   B7  surface temperature', 'Large h: ts -> t_inf', '<= 2|dT|/beta + 4 eps',
    r'^B7 h = 1e12', 'raw')
add('B7c', 'test_surface_temperature', "B7 flux balance", '!   B7  surface temperature', 'Surface flux balance u (Tn - Tinf) = h (ts - Tinf)',
    '<= 1e-14 relative', r'^B7 flux', 'le', 1e-14)
add('B8a', 'test_surface_temperature', "B8 old vs new g_b", '!   B8  old u', 'Old vs new g_b (h > 0)', '|g_new/g_old - 1| <= 1e-14',
    r'^B8 old vs new g_b', 'le', 1e-14)
add('B8b', 'test_surface_temperature', "B8 old vs new ts", '!   B8  old u', 'Old vs new ts (h > 0)', '<= 1e-14 relative',
    r'^B8 old vs new ts', 'le', 1e-14)
add('H1', 'test_small_h', "small h: D(1e-8)", 'Small h: D(h)', 'Continuity h -> 0 (linear in h)', 'deviation of D/h <= 1%',
    r'^small h', 'le', 0.01)
add('S1', 'test_stability_eigen', "S1 all 2x4x5", '!   S1  for both', 'd_max <= lambda <= lambda_G <= 2 lambda', 'violations = 0',
    r'^S1', 'zero')
add('S2', 'test_stability_eigen', "S2 decays at 0.98", '!   S2  sharp threshold', 'Sharp stability threshold at 0.98 / 1.02 dt*',
    'failing cases = 0 of 64', r'^S2', 'zero')
add('S3a', 'test_monotone', "'S3a '", '!   S3  monotonicity', 'Step matrix >= -20 eps at dt <= dt_m', 'min entry >= -4.4e-15',
    r'^S3a', 'min')
add('S3b', 'test_monotone', "S3b Crank-Nicolson", '!   S3  monotonicity', 'CN at 10 dt_m has a negative entry (known behaviour)',
    '|min entry| > 1e-2 (entry < -1e-2)', r'^S3b', 'ge', 1e-2, absval=True)
add('S3c', 'test_monotone', "S3c theta = 1", '!   S3  monotonicity', 'Backward Euler at 1000 dt_m(0): no negative entry',
    'min entry >= -4.4e-15', r'^S3c', 'min')
add('S3d', 'test_monotone', "rod_max_monotone_dt(theta = 1)", '!   S3  monotonicity', 'rod_max_monotone_dt: huge at theta = 1; dt_m(0.5) = 2 dt_m(0)',
    'as stated', r'^rod_max_monotone_dt', 'zero', zero_detail=True)
add('S4', 'test_symmetry', "S4 g_e(i) == g_w(i+1)", '!   S4  symmetry', 'g_e(i) == g_w(i+1) bitwise', 'violations = 0', r'^S4', 'zero')

unclaimed = [c[0] for c in checks if not c[3]] + [c[0] for c in rows if not c[3]]
if unclaimed:
    sys.exit('unclaimed output lines:\n' + '\n'.join(unclaimed))

hdr = f"""# Test catalogue

Generated by `reflood-fortran_reports/tools/gen_catalogue.py` from `{TEST_FILE}` (SHA-256 `{src_sha}`) and the
output of `make test` (release); `make test-debug` was checked to give the same set of checks and statuses.
Do not edit by hand: regenerate after any change of the tests. File:line values are looked up in the source by
the script, measured values and margins are taken from the printed detail of the run.

* Measured = worst case over the cases of the family (largest error or ratio; smallest for "ge" criteria).
* Margin = criterion limit divided by the measured worst case (x); `-` where the criterion is a count,
  a window or a bitwise equality.
* The criteria are written in the test source before the first run of each test; a criterion is never changed
  after a result has been seen (see the header comment of the test file and `LEARNING_LOG.md`).
* For E1/E2/E4/E6 the "defined" line is the audit harness `audit_run`; the checks themselves are the rows of the
  energy table printed by `test_energy_audit`.
* "(n)" in the Result column is the number of printed checks (or energy-table rows) in the family.

| ID | Defined (check call; test routine) | Property | Criterion | Derivation | Measured (worst) | Margin | Result |
|---|---|---|---|---|---|---|---|
"""
esc = lambda t: t.replace('|', '\\|')
body = '\n'.join('| ' + ' | '.join(esc(x) for x in r) + ' |' for r in out)
tot = len(checks) + len(rows)
nf = sum(1 for c in checks + rows if c[2] == 'FAIL')
ftr = f"\n\nTotal: {len(checks)} `[PASS]/[FAIL]` lines + {len(rows)} energy-table rows = {tot} checks; failing: {nf}.\n"
open(out_path, 'w').write(hdr + body + ftr)
print(f'wrote {out_path}: {len(out)} families, {tot} checks, {nf} failing')
