# Fix Cycle Task: C2-01-dev-app

**Cycle:** C2  
**Assignee:** dev-app  
**Priority:** HIGH  
**Status:** TODO

## Problem

The planned fuel-pair form must run an HP calculation with the entered formulas, masses and enthalpies. The GUI E2E fuel scenario in `tests/gui_tests.cpp` fails with `Invalid HP enthalpy provenance`, so the form cannot produce a result. The currently uncommitted GUI work belongs to task 03 and must remain intact.

## Root Cause

`fuel_request` in `src/dos_parser.cpp:201` assigns `user_formula_enthalpy_unverified`, while the HP solver validates the provenance against `user_direct` and `user_table_unverified` in `src/hp.cpp:64`. The unsupported tag is therefore rejected before solving. Confidence 10/10 from the caller and validator and the reproduced GUI error. The GUI's required unverified-reference warnings must remain truthful.

## Scope of Fix

Own `src/dos_parser.cpp` and `tests/hp_tests.cpp` only. Repair the boundary contract without falsely representing user-supplied values as verified or changing existing CLI JSON behavior. Prefer an already supported, semantically correct provenance where appropriate; if a new public provenance is necessary, first report the broader affected contract to Plan Executor. Do not edit `src/gui.cpp`, `tests/gui_tests.cpp`, `CMakeLists.txt`, plan state or anyone else's uncommitted files.

## Acceptance Criteria

- [ ] A real `fuel_request` H2/O2 pair reaches `solve_hp` and yields an HP result for a reproducible in-range fixture; compare elemental balance, `H = (m_f h_f + m_o h_o) * 1000` J, output provenance and warnings with independently computed values. Do not claim physical validation of unverified enthalpies.
- [ ] An automated non-GUI regression exercises the actual `fuel_request` → `execute_single` / `solve_hp` boundary, not just request construction; detects the old unsupported tag; covers failure warning retention and normal legacy HP inputs.
- [ ] Existing scientific warnings about unspecified user enthalpy source, temperature, phase and reference remain visible in the typed result and report; no warning is suppressed and no provenance is fabricated.
- [ ] Existing HP, CLI and DOS behavior stays compatible. Run targeted regression, `cmd.exe /c tools\build.cmd` and `cmd.exe /c tools\test.cmd` with exact exit codes. Coordinate any GUI E2E with Plan Executor first; don't manipulate desktop without notice.
- [ ] Plan Executor resumes task 03 with preserved files, repeats its full GUI test including the fuel pair, and does not infer a verified physical rate or prediction from this fix.

## Verification

`cmd.exe /c tools\build.cmd`; targeted HP test executable / CTest; `cmd.exe /c tools\test.cmd`; `git diff --check`. Provide exact commands and expected/observed results, including the formerly failing GUI scenario after task 03 resumes.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership/invariants, exact validation commands and exit codes, limitations, confidence ≥7/10, commit hash. Commit only task-owned files by explicit path. Do not stage plan files or bypass hooks. The task 03 GUI diff and tests are owned by another agent; preserve them unchanged.
