# Fix Cycle Task: C8-01-dev-app

**Cycle:** C8  
**Assignee:** dev-app  
**Priority:** HIGH  
**Source gate:** review (user-authorized preliminary review exception)  
**Status:** TODO

## Problem and root cause

The DOS report and DOS JSON omit provenance of the thermodynamic dataset, contrary to `00-overview.md`'s requirement to retain selected data provenance. `DosResult` in `src/dos_report.hpp` does not carry it, and `execute_dos` in `src/dos_report.cpp` receives the original species vector but never records its identity. Successful point snapshots contain only a copy of the data; on failed points even that copy is absent. Confidence 9/10: independently inspected and reproduced; see `evidence/dos-provenance-finding.md`.

Reproduce on the current example (temporary `build/dos-example.txt` exists in this checkout; permanent tests must use their own safe fixture):

```powershell
$c8Text = & .\build\Release\ethermo.exe --dos-file .\build\dos-example.txt --dos-output
if ($LASTEXITCODE -ne 0) { exit 2 }
$c8JsonText = & .\build\Release\ethermo.exe --dos-file .\build\dos-example.txt
if ($LASTEXITCODE -ne 0) { exit 2 }
$c8Json = $c8JsonText | ConvertFrom-Json
if ((($c8Text -join "`n") -notmatch 'NASA9_pinned') -or -not $c8Json.thermodynamic_data) { Write-Output 'missing DOS provenance'; exit 1 }
exit 0
```

Before fix prints `missing DOS provenance`, exit 1. User's exact authorization «делай все это» refers to their approval of C8 and further justified cycles above limit before currently open gates. Preliminary review is not a formal gate; do not claim otherwise. Preserve honest existing gate statuses and all existing user changes.

## Ownership

`src/dos_report.hpp`, `src/dos_report.cpp`, `tests/dos_tests.cpp`, `tests/dos_cli_test.py`, `docs/user/dos-input.md`; minimal shared helper extraction from `src/phase_grid.*` only if needed without altering existing API behavior. Do not edit numerical solvers, species data, GUI, legacy JSON, or unrelated files. You are not alone; do not revert others' work. Do not write plan files or audit records.

## Blast-radius evidence

`rg -n 'DosResult|execute_dos|dos_json|dos_report|kind.*dos_job' src tests docs scripts e2e` identifies `src/cli.cpp` and `src/gui.cpp` as shared API callers: they continue to consume the same functions, with DOS JSON gaining the documented required additive field and nullable revision/SHA. `tests/dos_tests.cpp`, `tests/dos_cli_test.py` and `tests/gui_tests.cpp` consume outputs; tests cover additive JSON and the existing GUI check remains valid. `tests/hp_tests.cpp` and `tests/phase_grid_tests.cpp` include the header and are rebuilt. `docs/user/dos-input.md` documents the field; no `scripts` or `e2e` consumer matched the search. Regular CLI JSON is out of scope and remains unchanged.

## Acceptance criteria

- [ ] Before species-vector copying and point execution, capture structured provenance in `DosResult`, including actual data kind, optional pinned revision/SHA and model standard pressure; only the original `nasa_species()` singleton may be labeled NASA9 pinned, consistent with `src/phase_grid.cpp`, while copies and caller-supplied/synthetic data remain caller_supplied with unknown optional fields. Never infer a source from species names; label standard pressure as the model's standard, distinct from input pressure and from provenance of caller data.
- [ ] Human report and documented `thermodynamic_data` DOS JSON field expose actual typed metadata for successful, partial and fully failed series. Preserve all points, their errors, statuses, existing warnings, units and exit codes. Do not re-solve or parse own JSON for display. Regular non-DOS legacy CLI JSON/stdout/stderr stays unchanged for supported inputs.
- [ ] Permanent meaningful tests cover singleton, copy, synthetic data, successes/partial/all failed via existing solver seam where appropriate; compare each typed provenance field, both renderings and standard pressure vs working pressure; assert null/unknown rather than invented revision or hash. Preserve current solver-call count guarantees. Establish a negative control against pre-fix code and a fixed-code pass; test existing legacy CLI JSON unchanged. Use project-safe temp sandbox and documented DOS JSON extension.
- [ ] Run `cmd.exe /c tools\build.cmd`, targeted DOS numerical/CLI tests, the repro above and available non-GUI suite. User authorized final GUI check for Plan Executor; do not investigate any previous GUI event. Report exact commands/exits, test case coverage, warnings, `git diff --check`, and task-owned commit hash.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership/invariants, exact validation and exits, limitations, confidence ≥7/10, commit hash. Do not stage plan files, amend or bypass hooks. Full formal verification and independent gates remain Plan Executor's responsibility.
