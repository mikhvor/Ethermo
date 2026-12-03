# Fix Cycle Task: C6-01-dev-app

**Cycle:** C6  
**Assignee:** dev-app  
**Source gate:** review, RG-001; additional confirmed numerical defect  
**Status:** TODO

## Problems and root causes

RG-001 HIGH: `src/dos_report.cpp` renders `GridResult` points without `thermodynamic_data`, despite `src/command.cpp` serializing source kind, optional revision/SHA and standard pressure. This violates `00-overview.md` provenance requirements. Real pre-fix reproduction from project root: `& 'build/c6-grid-check/out/Release/c6_grid_check.exe'; $LASTEXITCODE` outputs `JSON SHA=1 report SHA=0`, exit 1. Harness source/CMake are in `build/c6-grid-check/`; rebuild it against the current `build/Release/ethermo_core.lib` before post-fix use. Confidence 10/10 (execution and source).

Additional HIGH: `src/dos_parser.cpp` `formula_atoms` uses `a[k]+=n` without detecting a lost nonzero addend. `<Noion> P=0.1,T=300,(100%C1e300C1);` is accepted, produces carbon basis and reaches solver (exit 3 with CO2 candidate), whereas an unrepresentable nonzero contribution must be rejected before solver. Normal and reversed input orders must both be checked. Confidence 10/10. Do not invent a physical accuracy requirement: this is representability of declared input, not a benchmark.

User instruction about the prior GUI event remains in force: do not investigate it or treat it as a new failure. Preserve its historical evidence and distinguish user attribution from independent findings.

## Ownership

`src/dos_report.cpp`, `src/dos_parser.cpp`, `tests/dos_tests.cpp`, `tests/phase_grid_tests.cpp`, `tests/dos_cli_test.py`, and `docs/user/dos-input.md` only if behavior clarification is needed. You are not alone; preserve others' changes, C4 sandbox ownership, all existing tests and uncommitted plan artifacts. No solver or thermodynamic data changes; do not change legacy CLI JSON/stdout/stderr for supported inputs. Do not parse your own JSON to construct a report or solve again.

## Acceptance criteria

- [ ] Default readable grid report prints source kind, standard pressure in Pa, and optional revision and upstream SHA from the actual typed `GridResult.thermodynamic_data`. For caller-supplied data, distinguish absent revision/SHA as unknown; never fabricate NASA provenance. Preserve all grid point statuses/errors and previous warnings. Regression compares every field against typed provenance and existing JSON for real NASA-pinned and copied/caller-supplied datasets, including absent optionals and actual pressure. The pre-fix harness must fail on old code and pass after rebuild against fixed core.
- [ ] `formula_atoms` rejects any strictly positive repeated elemental contribution that is lost on finite addition (including when larger value arrives second); retain overflow checks. All valid representable repeated formulas such as `C1C1`, `CH3CH3`, and single tiny but representable coefficients must remain supported. Verify the last case at `formula_atoms` boundary: subsequent DOS/fuel molar conversion can independently reject an unrepresentable result. No silent loss, no clamping; DOS/CLI errors retain position and exit 2 before solver; fuel request rejects deterministically. Cover `C1e300C1` and `C1C1e300`, overflow, normal repeated formulas, and paths through public parser and fuel APIs. Test no solver call on rejected input via existing injection seam if applicable, or an equivalent explicit test that input fails before execute/solve.
- [ ] Tests use C4's safe per-run sandbox and must not overwrite/delete unowned files. Promote both pre-fix reproductions into permanent meaningful tests; show negative control on old implementation fails the intended assertions, not a harness/build accident. Preserve legacy JSON on supported inputs with explicit comparison or existing golden coverage. User-facing syntax/diagnostic change documented if required.
- [ ] Run `cmd.exe /c tools\build.cmd`, targeted DOS/grid tests, rebuilt grid harness and the CLI formula reproduction, then full `cmd.exe /c tools\test.cmd` exit 0. Notify Plan Executor before GUI activity. No mathematical/physical validation claim beyond measured checks.

## Verification

Report exact command lines, exit codes, old/new harness outputs, tested fields and numerical inputs, `git diff --check`, and commit hash. Full Verification Gate and independent Review Gate must run again after C6.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership/invariants, exact validation and exits, limitations, confidence ≥7/10, commit hash. Commit only task-owned paths explicitly; never plan files, amend or bypass hooks. Do not touch the user's prior GUI event.
