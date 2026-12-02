# Fix Cycle Task: C5-01-test-writer

**Cycle:** C5  
**Assignee:** test-writer  
**Priority:** HIGH  
**Status:** TODO

## Problem and confirmed root cause

Independent Task Review of C1 reports `NEEDS_FIX` (confidence 9/10): C1's acceptance criterion requires each native-save wait to identify its stage and expected/actual state. `tests/tx_grid_capture.hpp:59–62` instead raises the same `native dialog did not close` for multiple different confirm, save and cancel waits; `tests/tx_grid_gui.inc:116,123,125` illustrates distinct call sites. Several associated `PostMessageW` calls ignore failure and a null HWND can enqueue to the current thread instead of a target window. This diagnostic deficiency is directly established by source and the C1 criterion (confidence 10/10). It is a distinct defect from the old timeout's **unknown** root cause.

The prepared isolated patch `build/diagnostics-patch/gui-diagnostics.patch`, SHA-256 `3aa15583116b2454f59c8cdef218afa10de7bcab646b7abe87d677563146bf71`, is reviewable input, not a substitute for this task's acceptance criteria. `git apply --check` succeeded; isolated `build/diagnostics-patch/control-v3.log` shows real GUI/CLI PASS; `build/diagnostics-patch/fault-v3/fault.log` shows an intentional `PostMessageW(VK_RETURN)` failure at locked target with stage, expected/actual, Win32 error and HWND state. These logs reproduce a possible mechanism, not the cause of the historical incident. The proof of C1 failure is code/AC inspection; do not claim a previously unknown cause or that injection restores the old evidence.

Reproducible current-source contract in ignored `build/c5-repro`: from project root run `& .\build\c5-repro\run-current.ps1; $LASTEXITCODE`. It automatically extracts the current old or new implementation, builds an off-screen non-activating visible-window test, and checks that timeout reports stage, expected and actual. On the unmodified source it exits 1 with `native dialog did not close` and `FAIL: timeout lacks stage/expected/actual`; the isolated candidate passed the same scenario. Repeat this exact command after implementation and require exit 0. Keep the helper and candidate patch available until verification; if the final implementation changes the adapter signature, update only the adapter, retaining the window scenario and assertions. This temporary repro does not replace the required permanent CTest.

## Ownership and scope

Own only `tests/tx_grid_capture.hpp`, `tests/tx_grid_gui.inc`, `tests/gui_tests.cpp`, `tests/catalog_gui.inc`, `tests/CMakeLists.txt`, and new `tests/gui_diagnostics.hpp`, `tests/gui_diagnostics_tests.cpp` as needed. Do not edit product code, numerical models, version, or release artifacts. Other agents share the workspace; preserve their changes and do not commit plan files. Retain the C4-owned temporary sandbox semantics; never delete diagnostic directories or unverified files.

## Acceptance criteria

- [ ] Preserve every real GUI E2E keyboard, native load/save, first-save, overwrite, locked-target, cancellation and GUI/CLI comparison assertion; do not skip, fake success, suppress errors or relax numerical assertions.
- [ ] Distinguish each native open/close stage (including confirm vs save and cancel, grid/DOS/fuel/catalog) and report stage plus expected and observed window state on timeout. For null HWND report source/stage, expected/actual and that `PostMessageW` was not attempted; for a rejected non-null call capture `GetLastError` immediately and report it with source/stage. A queued message is not proof of processing; Windows foreground denial remains an explicit bounded failure.
- [ ] Register a permanent Windows CTest verifying null HWND, invalid non-null HWND, and timeout on a real visible test window; assert stage and expected/actual information. Verify sensible already-closed behavior and cleanup. Tests use C4's safe per-invocation sandbox and must not overwrite/delete unowned files.
- [ ] Negative controls: in an isolated copy disable each of null rejection, PostMessage failure detection and timeout detection separately; each mutation builds, fails the intended assertion by name/message, and is reverted without altering the working tree. A targeted real GUI fault-injection for rejected VK_RETURN identifies the locked-target stage and Win32 status; a file:line stage is acceptable only if its location is checked against the corresponding locked-target source call and recorded. Unmodified real GUI test passes and retains detailed evidence. Synthetic injection does not prove the historical cause.
- [ ] Build and full CTest including GUI pass; record exact commands, exit codes, foreground conditions and limitations. Notify Plan Executor before GUI activity. No benchmark or physical-model claims.
- [ ] Preserve the prior distinct `native dialog did not close` historical failure as root-cause unknown. This test-diagnostic fix does **not** by itself justify Verification Gate PASS. Only QA can classify fresh full evidence and the unresolved historical failure under the Flaky Test Protocol.

## Verification

Run `git apply --check` before considering the prepared patch; inspect it for completeness, and do not rely solely on its historical logs. Run targeted registered CTest `gui_diagnostics`, targeted real `gui_cli_e2e`, the three buildable negative controls in isolated copies, `cmd.exe /c tools\build.cmd`, `cmd.exe /c tools\test.cmd`, and `git diff --check`; report exit codes and exact test/negative-control assertions. No network/dependency install. Task owner commits only own test files by explicit path; no amend or hook bypass. QA remains independent.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`: Pre-Brief with scope/invariants, exact checks and exit codes, runtime GUI evidence, mutation assertions, safety of temporary paths, limits and confidence ≥7/10, commit hash. Do not write or commit plan artifacts.
