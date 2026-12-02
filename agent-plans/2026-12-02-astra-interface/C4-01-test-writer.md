# Fix Cycle Task: C4-01-test-writer

**Cycle:** C4  
**Assignee:** test-writer  
**Priority:** BLOCKER  
**Status:** TODO

## Problem and root cause

`tests/dos_tests.cpp:179–180,198` opens the fixed `%TEMP%\ethermo_c3_import_fixture.txt` with truncation, then unconditionally removes it. `tests/catalog_tests.cpp:52` does the same with a second fixed Unicode filename. PID-based paths in `tests/catalog_tests.cpp:51,54–55,69`, `tests/catalog_gui.inc:48–50,63–64,90`, `tests/gui_tests.cpp:84–88,144–148,194` and `tests/tx_grid_gui.inc:104–105,110,124,144–151` also truncate or remove names without exclusive ownership; PID reuse does not prove a path belongs to the test. A pre-existing user file can be destroyed and parallel test runs can conflict. This is directly established by source; confidence 10/10. Do not execute **any current CTest, GUI E2E or directly invoked affected test executable** until every destructive test path in the suite has been isolated. Do not open, read, overwrite, remove or inspect the contents of any actual fixed/PID path in the user's TEMP directory.

A proposed isolated patch is `build/temp-safe-fix/safe-fixture.patch`; it passed `git apply --check` and isolated sentinel, parallel, and forced-exception tests. It is an input for review, not a preapproved substitute for the acceptance criteria. The real system TEMP fixture was not touched.

## Ownership and scope

Own `tests/**` and `tests/CMakeLists.txt` only as needed for test fixture isolation; do not edit production parser, GUI, data or other agents' changes. Do not commit plan files. Other agents share the workspace; do not revert their changes. The next task may edit shared test files only after this task completes.

## Acceptance criteria

- [ ] Audit every fixture, screenshot, output, directory and subprocess temporary path across `tests/**`, including PID/timestamp-derived names and subprocesses. For **every** test executable and each directly runnable test as well as CTest, use an atomically/exclusively created private per-invocation sandbox or exclusive file creation that avoids truncating/removing any pre-existing path; subprocess paths must stay within the owner sandbox. Reserved-device and Unicode path checks must retain their real purpose. Screenshots/evidence remain obtainable at a reported owned path, without overwriting user files. Record inventory and ownership decision per path in Self-Check.
- [ ] Resource ownership and cleanup are exception-safe: remove only objects whose creation and ownership by this invocation have been confirmed and registered; remove the invocation's own directory only when empty, never recursively delete an unverified path. On normal success and on exceptions **after registration**, remove registered objects and the now-empty owned directory. If an exception interrupts a child-created object **before ownership is confirmed**, leave the unknown object untouched, do not remove its nonempty directory, and report the remaining path as a diagnostic; do not claim unconditional cleanup. No unbounded retries. Preserve the existing meaningful import-provenance checks.
- [ ] For GUI Save of a new file, atomically create an owned unique directory, verify the target name does not yet exist, and pass that path to the GUI so this remains a genuine first-save scenario. Only after confirmed successful Save and validation that the resulting regular file is inside the owned directory may the test register it for cleanup. Never pre-register the absent target and never transform this scenario into an overwrite merely for cleanup.
- [ ] Exercise at least four distinct cases: (1) successful new GUI Save followed by cleanup; (2) forced exception after registering owned objects followed by their cleanup; (3) forced exception before registration with an unexpected/sentinel object whose exact bytes remain unchanged and whose nonempty owned directory is retained and reported; (4) deterministic exclusive-create collision and two concurrent independent sandbox allocations. In isolated negative tests create sentinels for both former fixed names and representative PID-derived names; these are **not** actual paths in the user's system TEMP. Verify cleanup never removes other files. At least two concurrent affected test invocations use distinct fixtures and both pass; no owned directories remain after the normal successful path or after cleanup of registered objects. For GUI execution requiring shared desktop, test sandbox allocation independently/concurrently without racing the desktop.
- [ ] Before the fix, reproduce the risk only in a private sandbox or inspect the previous source; never execute the unsafe real CTest. After the fix, targeted `dos_input_output`, build and the complete `tools\test.cmd` exit 0. Notify Plan Executor before GUI execution so the user is informed. Preserve GUI, numerical and catalogue coverage.
- [ ] The prior unrelated `native dialog did not close` failure remains root-cause unknown; do not report it fixed by this task.

## Verification

Document exact full-suite temporary-path inventory, commands, sandbox paths, ownership/collision and exception controls, parallel execution outputs, `git diff --check`, `cmd.exe /c tools\build.cmd` and `cmd.exe /c tools\test.cmd` with exit codes. Include the precise point at which the entire suite becomes safe to execute. The plan's baseline 0.2.0 and science models do not change.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`, return Pre-Brief, reproducible checks and exit codes, limitations and confidence ≥7/10, and commit only own test files by explicit path; no `--amend` or hook bypass. Do not write/commit plan artifacts.
