# CRITIQUE: 2026-12-02-tx-phase-grid

## Round B — strict-plan-reviewer

- [x] HIGH: GUI конфликтует с HP/relax/transport. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md` — отключённые controls с уведомлением, E2E переключения. Commit: c695268. (Уверенность: 8/10, режимы разделены).
- [x] HIGH: прокрутка и позиционирование GDI не определены. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md` — scroll bounds/offset, resize и repaint. Commit: c695268. (Уверенность: 8/10, проверки заданы).
- [x] HIGH: при округлении совпадают координаты. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md` — конечность end-start, строгая монотонность, nextafter. Commit: c695268. (Уверенность: 9/10, отказ определён).
- [x] HIGH: all-failed карта не имеет фазовых результатов. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md` — выбор по candidates/Species, кресты ошибок. Commit: c695268. (Уверенность: 8/10, наличие фазы не выводится из ошибок).
- [x] HIGH: provenance отсутствовал в экспорте. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md` — NASA revision/SHA/p°, caller_supplied для других данных. Commit: c695268. (Уверенность: 8/10, ложный source исключён).
- [x] MEDIUM: экспорт/геометрия и выбор узлов не тестируются. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md` — header-only seam, Save/Cancel/ошибка, markers/keyboard. Commit: c695268. (Уверенность: 8/10, seams и E2E заданы).
- `comdlg32` уже был задан 01 в исходном плане; замечание reviewer отозвал.

## Round C+D — Task Executability and Cross-Task Coherence

Ожидается независимый отчёт.
