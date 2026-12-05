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

## Note on the pre-publication history rewrite and SHA concordance

Before publication the repository history was rewritten once to remove personal metadata (author e-mail addresses and commit-message trailers) from the commit objects. File contents and the order of commits were preserved, but every commit hash changed. The freeze-commit and fix-commit SHAs quoted in this file and in `LEARNING_LOG.md`, `docs/v2_errata.md` and `docs/v2_audit_addendum.md` are therefore the **pre-rewrite** SHAs and no longer resolve on GitHub. Those frozen documents were deliberately **not** edited, because their own SHA-256 hashes are recorded above. The table below maps each pre-rewrite SHA to the corresponding current commit (matched by commit message and position in the history; `a64fab3` is identified as the last commit before the audit addendum).

| Pre-rewrite SHA | Current SHA | Commit message (current history) |
| --- | --- | --- |
| `175b64e` | `a32dc14` | V2 track 1 phase A: numerical design and pre-registered criteria |
| `7d25a9e` | `159be7c` | V2 track 2 phase A: Yamanouchi (1968) model extraction and pre-registered criteria |
| `a64fab3` | `8d574ff` | V2 track 2 phase E: final V2 documentation updates |
| `604b474` | `6d65ef2` | V2 audit fix D1: prevent partial allocation in quench_init and guard quench_step |
| `b8b9e8f` | `25519ee` | V2 audit: fix state destruction in fin_init and NaN FPE in quench validation |
| `303dab4` | `4e609d0` | V2 audit amendment R1: post-result threshold change for A3b-scale E (1e-12 -> 1e-10), disclosed |

## Note on `docs/v2_model.md`

The SHA-256 recorded above for `docs/v2_model.md` (`c323eef7116aec4662386c17dad4366b3b55e2cda73ad0fc136ba26332feb8d1`) does **not** match the file as it now stands (`8aa9eadf99bb015b32fcb30153732b2a9a759df46445499aa531f9b7670c013d`). According to the author, the only change is the removal of a local filesystem path during the history rewrite described above; no equations, parameters or acceptance criteria were changed. The other five recorded hashes match their files exactly.

The header of this file refers to `reflood-fortran_reports/v2_prereg.md`; that external report is not part of this repository.
