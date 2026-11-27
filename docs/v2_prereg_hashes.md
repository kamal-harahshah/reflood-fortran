# V2 Pre-Registration and Post-Audit Addendum Hashes

The first four documents are the **frozen V2 pre-registration documents** (committed before any V2 implementation code existed; see `reflood-fortran_reports/v2_prereg.md`).
The fifth document (`docs/v2_audit_addendum.md`) is the **post-audit addendum** (committed and hashed before any audit fix or post-audit test exists).

| Phase / Classification | Document | SHA-256 | Freeze Commit |
| --- | --- | --- | --- |
| Frozen pre-reg (Track 1 (T1-A)) | `docs/v2_numerical_design.md` | `a68bd7300e7819c2fb3971a942ab9ccb444d5a81cfa80107ed23723664872637` | `175b64e` |
| Frozen pre-reg (Track 1 (T1-A)) | `docs/v2_criteria_track1.md` | `1bd71687f72f2372bb8f763d95c6802aab207e9fd70ea57e18165cf66f0b5c42` | `175b64e` |
| Frozen pre-reg (Track 2 (T2-A)) | `docs/v2_model.md` | `c323eef7116aec4662386c17dad4366b3b55e2cda73ad0fc136ba26332feb8d1` | `7d25a9e` |
| Frozen pre-reg (Track 2 (T2-A)) | `docs/v2_criteria_track2.md` | `e969dd68e3f7bfa205cda2c862754635100a8863f0ec3dee8bf7877edb84ae85` | `7d25a9e` |
| Post-audit addendum (POST-AUDIT) | `docs/v2_audit_addendum.md` | `bdfe50f0f538e4296c2e7f93047d8b3348a886ca6ea665ab06f1bf02a643d515` | `this addendum commit` (after `a64fab3`, before any audit fix/test) |
| Post-result amendment R1 (POST-RESULT, disclosed) | `docs/v2_audit_amendment_r1.md` | `60c16f7df75b0b560f987594717cdaf8854bb024a0aa89c2db40c1e68939b8fb` | `this amendment commit` (committed before the A3b-scale E threshold change in `tests/test_quench.f90`) |
