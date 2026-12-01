# Fix Cycle Task: C1-01-dev-app

**Cycle:** C1  
**Task File:** C1-01-dev-app.md  
**Assignee:** dev-app  
**Priority:** MEDIUM  
**Status:** TODO

## Problem

- **Finding ID:** C1-PROVENANCE-01; affected acceptance criterion: overview § JSON / sources, one entry per actually used record.
- **Symptom:** for H2O=1 mol + O2=1 mol at 300 K in strict mode both properties are `unavailable`, yet `sources` contains O2 records.
- **Failing command:** `cmd.exe /c tools\test.cmd` — exit 1; `core_numerical`: `unavailable properties have unused source records`. The existing uncommitted `tests/core_tests.cpp` regression is owned by the active 04-test-writer task; preserve it unmodified.

## Root Cause

`src/transport.cpp` adds records to the result in `evaluate` before knowing which properties can be computed. The later unavailable decisions leave attempted but unused records in `sources`. Reproduced by the test and traced through `evaluate` and the success branches. Confidence: 9/10.

## Scope of Fix

- **Owned files:** `src/transport.cpp`, and `src/transport.hpp` only if a contract comment needs correction. Do not edit the test writer's files, interface, data, or model formulas. Do not stage or commit the test writer's uncommitted changes.
- Preserve the independent property statuses, diagnostic reasons, policy, warnings and exact numerical calculations; do not make a failed property appear available or suppress errors.
- `sources` is the de-duplicated union of records actually used in at least one successful returned property. A pure C-only gas may yield conductivity and its C record without viscosity; for a mixture, include V, C and pair records only when required by a successful property. If neither property succeeds, `sources` is empty. Failed-only attempted records must not masquerade as sources of a result.
- Coordinate the saved failing regression with Plan Executor; let test-writer commit and extend its own tests in task 04. Explicitly report how partial success and synthetic fallback interact with provenance.

## Acceptance Criteria

- [ ] Reproduced failing H2O/O2 300 K case passes, both properties remain unavailable with reasons and no sources.
- [ ] Successful viscosity-only, conductivity-only pure gas, both successful, mixture partial-failure and pair estimate cases show exactly the records used by successful properties, without duplicates or invented data.
- [ ] Existing numeric output, warnings, strict/estimate semantics and TP/HP contracts remain unchanged.
- [ ] Build and full test command pass; standalone task review follows.

## Verification Commands

```powershell
cmd.exe /c tools\test.cmd
cmd.exe /c tools\build.cmd
```

Lint and typecheck: N/A, not configured. Include a focused synthetic verification for partial-success cases; retain command/output and report exit codes.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop` and `$systematic-debugging`: give Pre-Brief, confirm the cause and preserve the failing test, inspect owned diff, run the commands and focused cases, report exit codes, unverified limits, confidence and own product commit in `## ✅ Self-Check Report`. Do not commit unrelated work or the other agent's test.
