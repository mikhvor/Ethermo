# Fix Cycle Task: C4-02-dev-app

**Cycle:** C4  
**Assignee:** dev-app  
**Priority:** HIGH  
**Status:** TODO  
**Depends on:** C4-01-test-writer

## Problem and root cause

`src/dos_parser.cpp:32–34` increments the diagnostic column for every UTF-8 byte instead of every decoded Unicode code point. Reproduction without the unsafe CTest: a UTF-8 DOS file containing `<Noion> VAR=Я,P=bad,T=300,[H]=2;` passed to `ethermo.exe --dos-file <file>` yields `line 1, column 18`; the `b` of `bad` is at logical 1-based column 17. Root cause confidence 10/10 from source and CLI. Decoding CP866 to UTF-8 before parsing has the same issue. The plan requires 1-based line and column diagnostics for supported DOS input.

## Ownership and scope

After C4-01 has completed, own `src/dos_parser.cpp`, `tests/dos_tests.cpp`, `tests/dos_cli_test.py`, `tests/gui_tests.cpp`, and `docs/user/dos-input.md` only as needed. Do not revert or overwrite the C4-01 fixture safety fix or others' changes. Do not change solver, numerical data, existing CLI JSON, grammar acceptance or encoding validation, except accurate diagnostic locations. Do not edit plan artifacts.

## Acceptance criteria

- [ ] Report logical positions as 1-based line and Unicode-code-point column after input decoding, not UTF-8 byte offset, consistently for CLI and GUI. Preserve ASCII positions, CRLF/newline line reset and explicit UTF-8/CP866 selection; define tabs as one code point and document this convention if needed. Do not confuse UTF-16 code units with code points for supplementary characters. Invalid UTF-8 must remain a clear error and never be silently accepted.
- [ ] CLI UTF-8 reproduction reports line 1 column 17; equivalent CP866 metadata reports the same logical location. Add multiline/CRLF, ASCII and mixed multi-byte characters including a supplementary Unicode character, and location at end-of-input. Independently count code points in expected values rather than using the implementation under test. Ensure valid input and existing syntax/error rejection unchanged.
- [ ] GUI exercises an equivalent non-ASCII error after real decoding and visibly shows matching line/column. Preserve existing GUI scenarios and old CLI JSON/stdout/stderr/exit contracts except the corrected error column. No re-solve and no scientific model changes.
- [ ] Add regression tests which fail on pre-fix code; run targeted DOS/CLI/GUI tests and the full build/test suite only after C4-01 has made it safe. Notify Plan Executor before GUI tests. Explicitly report original unrelated `native dialog did not close` remains unknown unless independently reproduced and diagnosed.

## Verification

`cmd.exe /c tools\build.cmd`, targeted DOS/CLI/GUI tests, full `cmd.exe /c tools\test.cmd`, `git diff --check`, plus documented direct UTF-8 and CP866 CLI commands and exit codes. Preserve exact error text except location where unchanged.

## ⛔ SELF-CHECK

Follow `$dev-rounds-loop`, report Pre-Brief, root-cause reproduction, exact commands and exit codes, edge cases, limitations and confidence ≥7/10. Explicitly stage only own files; no `--amend`, plan artifacts, hook bypass or tests before safety prerequisite.
