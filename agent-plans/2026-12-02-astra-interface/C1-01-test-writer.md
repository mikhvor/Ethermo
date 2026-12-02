# Fix Cycle Task: C1-01-test-writer

**Cycle:** C1  
**Task File:** C1-01-test-writer.md  
**Assignee:** test-writer  
**Priority:** HIGH  
**Status:** TODO

## Problem

Task 02 full test execution intermittently fails `gui_cli_e2e` with `keyboard focus did not reach expected control`. Instrumented HEAD reproduction: `build/gui-diagnosis/focused-head-5.log` reports `[DIAG activate] ok=0`, target control 1030 with `actual=0` and another foreground window. `cmd.exe /c tools\test.cmd` is the required failing suite. A separate `verify-task` failure reported `native save status missing`; its cause is unknown and must not be claimed fixed by this cycle.

## Root Cause

`tests/tx_grid_gui.inc` calls `SetForegroundWindow(win)` and ignores failure before using posted mouse/keyboard events and awaiting focus. The instrumented run shows Windows refused activation while another application held foreground; subsequent expected focus was absent. Confidence 9/10 for that reproduced focus failure only. `tests/tx_grid_capture.hpp` gives the same generic status error for distinct save stages, preventing identification of the separate failure.

## Scope of Fix

Own only `tests/tx_grid_gui.inc`, `tests/tx_grid_capture.hpp`, and, if strictly needed for the test process foreground handshake, `tests/gui_tests.cpp`. Do not change production code or other tests. Ensure activation/focus handoff is explicitly checked and robust for the normal interactive Windows test environment; if foreground cannot legitimately be obtained, fail with actionable observed details rather than fake success, suppressing checks, forced desktop/security changes, or unbounded retry. Preserve real keyboard and native dialog coverage and all assertions. Add stage and expected/actual status diagnostics for each native save wait, preserving failure behavior.

## Acceptance Criteria

- [ ] Reproduced focus scenario addressed with evidence for successful activation and actual keyboard focus, or explicit environment failure when activation is denied; no unverified assumption that save failure shares this cause.
- [ ] Diagnostics distinguish each native save stage and include expected and actual status; existing file and overwrite checks still execute.
- [ ] Normal real-GUI keyboard, save, overwrite, failure and cancellation paths remain covered; no test skipped or converted to unconditional success.
- [ ] `cmd.exe /c tools\test.cmd` and `cmd.exe /c tools\build.cmd` exit 0. Repeat focused GUI test in same environment and record exact commands and foreground conditions.
- [ ] Plan Executor repeats task 02 `verify-task`; if save failure recurs, investigate its own cause instead of attributing it to focus.

## Verification Commands

`cmd.exe /c tools\test.cmd`; `cmd.exe /c tools\build.cmd`; targeted GUI E2E command using the project's CTest executable, with exact exit code and activation context; `git diff --check`.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief, ownership and invariants, validation commands/exit codes, end-user observable checks, known limitations, confidence ≥7/10, commit hash. Commit only task-owned test files by explicit path; do not commit plan artifacts, revert others, disable tests, or bypass hooks. Report evidence for the original focus failure and separately report the unknown save failure.
