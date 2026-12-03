# Fix Cycle Task: C7-01-dev-app

**Cycle:** C7  
**Assignee:** dev-app  
**Source gate:** review (user-authorized preliminary review exception)  
**Status:** TODO

## Problems and root causes

PRE-001 HIGH: `AnalysisSnapshot` text reports skip the input material list and provenance although the typed `request.mass.components` and JSON contain them, and skip entered species/element inputs, although `CommandSnapshot::input_args` and series JSON `request.input_entries` retain their kind, quantities and units. `command_report` dispatches directly to `points(a->result.points)` (`src/dos_report.cpp`) without printing request data. Root cause confidence 10/10: source inspection and real pre-fix reproduction.

From project root, after configuring/building `build/c7-series-check` against `build/Release/ethermo_core.lib`, `& 'build/c7-series-check/out/Release/c7_series_check.exe'; $LASTEXITCODE` prints `JSON input source=1 report input source=0`, exit 1. Harness source/CMake are in that build directory; retain a permanent regression in project tests. Compare typed snapshot, JSON and human report: never parse JSON to construct a report or execute solver again.

PRE-002 MEDIUM: `points()` prints only `Точка N = value`, omitting the varying quantity and unit (temperature K, TP/HP pressure Pa), despite `series_request->axis` and JSON `axis`/`axis_unit` retaining them. Binary-map x is dimensionless, not a series pressure or temperature. Confidence 10/10, direct source and typed values.

User approval is the exact answer «разрешаю» to «Разрешаете исправить её до завершения формального гейта C6?». It authorizes this fix before formal closure of C6 and an extra cycle. This is a preliminary review, not a recorded formal Review Gate. Existing failure evidence remains intact; do not claim C6 or any gate passed, and do not investigate/repeat the prior GUI focus event.

## Ownership

`src/dos_report.cpp`, `tests/dos_tests.cpp`, and only if needed `tests/dos_cli_test.py`, `tests/series_tests.cpp`, `docs/user/dos-input.md`. Preserve others' work and previously committed C6 fixes. You are not alone in the codebase. No solver, numerical methods, database, JSON serialization, GUI layout, or documented DOS grammar changes. Keep upstream access to all pre-existing modes. Never overwrite/delete unowned temp files; use established safe sandbox.

## Acceptance criteria

- [ ] For an actual series, human-readable `command_report` preserves each input mass material's component, mass kg, phase, source (including explicit unknowns), mixture/user enthalpy state and applicable formula as the existing single report does; use the actual typed `AnalysisSnapshot.request.mass`, and support more than one component. Preserve warnings and any existing available metadata; imported thermodynamic catalogs are not supported for series, so do not invent that scenario or provenance.
- [ ] For actual `--element` and `--species` inputs, retain original input kind, name, amount and correct mol unit, alongside `--mass` entries in kg, distinguish user-provided unverified values; read actual `snapshot.input_args` or a pre-existing typed representation, never claim a derived element balance was the original entry. Scan arguments according to their known arity, including standalone flags `--use-user-enthalpies` and `--assume-additive-acid`, rather than treating every argument as a pair; never reinterpret an option value as a flag. If arguments are incomplete state this explicitly. If original input is unavailable, state that explicitly instead of inventing it. Preserve ordering, duplicates where accepted, candidates, non-mass-only inputs, status and all warnings.
- [ ] Label series values with actual quantity and units: `SeriesAxis::tp_temperature` T/K; `tp_pressure` and `hp_pressure` P/Pa. Label dimensionless binary-map x correctly; do not mislabel grid, DOS or other modes. Preserve successful/partial/failed points and errors, HP diagnostics, numerical values, SI or mass basis and no fabricated property values.
- [ ] Add independent automated regression using `execute_command` and typed snapshot, comparing the report with source JSON for real NASA-backed TP mass+species+element inputs and multiple material inputs; test all three axes and units, non-mass input, unavailable metadata, partial point failures, HP series, binary map and unchanged old single/grid report. Preserve existing CLI JSON byte-for-byte; compare supported representative outputs before/after or use existing golden tests. Assert errors/metadata from snapshots, avoid matching hardcoded unrelated source strings only. Promote the pre-fix harness failure into permanent tests and show negative control on unchanged `d979200` implementation fails intended assertions, then current implementation passes; rebuild the separate harness against the fixed core and show exit 0.
- [ ] `cmd.exe /c tools\build.cmd`, targeted DOS/series checks and non-GUI numerical suite pass. Do not start GUI tests because user requests no repeat of prior GUI focus event; do not claim full suite or formal per-task verification PASS without actual evidence. Report honest limitations to Plan Executor.

## Verification

Report exact command lines, codes, negative control/fixed results, types/values/units/unknown metadata covered, JSON comparison and `git diff --check`; commit task-owned paths explicitly. Full formal verification remains the executor's responsibility and cannot be inferred from these targeted tests.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership/invariants, exact validation and exits, limitations, confidence ≥7/10, commit hash. Do not stage plan files, amend or bypass hooks. Preserve the user's prior GUI instruction.
