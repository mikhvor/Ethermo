# Fix Cycle Task: C3-01-dev-app

**Cycle:** C3  
**Task File:** C3-01-dev-app.md  
**Assignee:** dev-app  
**Priority:** HIGH  
**Status:** TODO

## Problem and root cause

The readable advanced TP/HP report omits imported NASA9 provenance and mass-input component metadata even though the typed snapshot and pre-existing CLI JSON retain them. `src/dos_report.cpp` renders `SingleSnapshot` without inspecting `snap.imported_catalog` or `request.mass.components`. Reproduction from the project root: `build\provenance-cycle-check\out\Release\provenance_check.exe` exits 1 and prints `JSON contains SHA=1 report contains SHA=0 report contains source=0`. The fixture `build\bridge-check\import.txt` is synthetic, not scientific reference data. Confidence 10/10 from the real execution and source inspection.

`src/gui.cpp` assigns `fuel_json=out.text`, which contains the solver output but not the entered fuel/oxidizer formulas, individual masses and enthalpies, candidate list or complete input required to reproduce the GUI calculation. The readable report includes those inputs. Also `command_report` maps each HP-series point only through `tp_result`, omitting its target enthalpy, enthalpy residual and warnings. Confidence 9/10 from direct source inspection.

These are reproducibility/provenance defects in requirements `00-overview.md` §§ Goal, Contract and Scope; they are independent of the earlier intermittent `native dialog did not close` GUI-test failure, whose root cause is still unknown. Do not claim that this cycle fixes it. Baseline CLI JSON must remain byte-for-byte unchanged.

## Ownership and scope

One `dev-app` owns `src/dos_report.cpp`, `src/gui.cpp`, `tests/dos_tests.cpp`, `tests/gui_tests.cpp`, and `docs/user/guide.md` / `docs/user/dos-input.md` if needed to document the new GUI-only JSON field. Shared files are edited sequentially by this task only. Do not alter solvers, numerical tolerances, material data, legacy CLI JSON, unrelated GUI tests or the plan artifacts. Preserve others' work and explicitly stage only owned files. Use the existing typed snapshot as source of truth; do not parse your own JSON to recover result data or solve twice.

## Acceptance criteria

- [ ] Readable single TP and HP reports with `imported_catalog` identify imported records, exact SHA-256, source, licence, reference state, temperature intervals and user-supplied/unverified status. Label entries as imported records and separately identify whether each is among the selected candidates; do not imply every imported record was used. Print unknowns as unknown, without claiming physical verification. Without an import, do not invent provenance or change calculations. Test both TP and HP with a synthetic import including one selected and one unselected record, compare every field against the actual typed snapshot / CLI JSON and ensure SHA is the actual snapshot SHA.
- [ ] For any single TP/HP mass-input request, readable report displays each provided input component's name, mass in kg, phase, source, elemental formula / mixture indicator and whether user enthalpy was used, from `MassResult`; preserve warnings. Test multi-component and existing no-mass mode; do not assign unknown data.
- [ ] Each successful HP series point in the readable report retains its status and shows actual target enthalpy and enthalpy residual (J, proper extensive basis) plus that point's `HPResult` warnings. A failed node shows its index, error status and original diagnostic, and may show a request target only if explicitly labelled as input; it must not fabricate a residual or result warnings. TP series must not acquire fabricated HP values. Test successful and partial series.
- [ ] GUI fuel JSON retains all existing top-level HP keys and values and adds one documented GUI-only `fuel_input` object with exact schema: `{"fuel":{"formula":string,"mass_kg":number,"enthalpy_kJ_kg":number},"oxidizer":{"formula":string,"mass_kg":number,"enthalpy_kJ_kg":number},"pressure_MPa":number,"Tmin_K":number,"Tmax_K":number,"candidates":[string,...],"warnings":[string,...]}`. Warnings must state that source, phase, temperature and reference of the entered enthalpies are unknown. Use valid JSON escaping, finite numbers and locale-independent serialization; report a deterministic error rather than emitting malformed JSON if serialization is impossible. Do not change any existing CLI output byte-for-byte. GUI E2E must parse saved JSON and compare every key/type/input and representative HP fields to GUI inputs and solver output; also test text/JSON switching, Unicode export and error handling. Do not claim that physical enthalpies are verified.
- [ ] Promote the ignored reproduction into permanent tests and show the old implementation fails them; after the fix the reproduction and regression tests pass. Document GUI-only JSON input fields if the user-facing guide describes export. Retain all previous tests.
- [ ] `cmd.exe /c tools\build.cmd`, targeted DOS/report regressions, and `cmd.exe /c tools\test.cmd` exit 0. Notify Plan Executor before any GUI test so the user can be informed; don't manipulate the desktop silently. Other DPI and actual disk-full remain unverified unless directly tested.

## Verification

`build\provenance-cycle-check\out\Release\provenance_check.exe` (old implementation exit 1; rebuild against changed core before expecting exit 0); targeted CTest names from the existing suite; `cmd.exe /c tools\build.cmd`; `cmd.exe /c tools\test.cmd`; `git diff --check`. Report exact commands and exits. Full Verification Gate and independent Review Gate run again after this cycle; do not close either here.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership/invariants, exact validation commands/exit codes, known limitations, confidence ≥7/10, commit hash. Commit only task-owned files by explicit paths; do not commit plan files, use `--amend` or bypass hooks. If the intermittent dialog failure recurs, report its exact stage and observed state; do not invent its cause.
