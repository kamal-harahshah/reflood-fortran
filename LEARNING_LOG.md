# Learning Log

## 2026-11-24 — Session 1: environment and skeleton

**Implemented by Claude (AI-assisted):** environment check; git repository
initialised (no commits yet); directory layout; `src/kinds.f90` (real64 `dp`);
`src/main.f90` (hello world + machine epsilon); `Makefile` (release/debug/clean);
README, docs/model.md, this log.

**Problems:** `make` defaults `FC` to `f77`; fixed by overriding when `FC` is not user-set.

**Owner's review/learning:** pending — owner has not yet reviewed this session's work.

**Next:** V1 — 1D transient conduction (explicit/implicit) with analytical verification.

## 2026-11-24 — Session 1 (cont.): V1 implementation

**Implemented by Claude (AI-assisted):** `src/conduction.f90` (finite-volume
slab/cylinder, theta scheme, Thomas solver, stability limit, energy balance),
`src/analytical.f90` (Carslaw-Jaeger slab series, steady cylinder solution),
`src/io.f90` (namelist input, CSV), `src/main.f90` driver, `tests/test_conduction.f90`,
cases `cases/v1_*.in`, `scripts/plot_v1.py`, Makefile `test` target, docs.

**Problems and fixes:**
- Steady-state tests first failed (1e-8) because the run was too short (about
  17 slowest-mode e-foldings); the same mistake made the first cylinder plot
  non-steady. Fixed by running longer. Not a code bug.
- Energy-balance tolerance first set at 1e-12; observed 1e-12..6e-12 from
  round-off amplification (stored-energy change is small next to total energy).
  Tolerance set to 1e-10.

**Owner's review/learning:** pending — not yet reviewed.

**Next:** owner review of V1; then V2 (quench front). Before coding V2, the
Yamanouchi (1968) formula and assumptions must be checked in the paper itself.
