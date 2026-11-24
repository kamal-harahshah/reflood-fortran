# Learning Log

## 2026-11-24 — Session 1: environment and skeleton

**Implemented by Claude (AI-assisted):** environment check; git repository
initialised (no commits yet); directory layout; `src/kinds.f90` (real64 `dp`);
`src/main.f90` (hello world + machine epsilon); `Makefile` (release/debug/clean);
README, docs/model.md, this log.

**Problems:** `make` defaults `FC` to `f77`; fixed by overriding when `FC` is not user-set.

**Owner's review/learning:** pending — owner has not yet reviewed this session's work.

**Next:** V1 — 1D transient conduction (explicit/implicit) with analytical verification.
