# CRITIQUE: 2026-12-02-species-catalog

## Round B — strict-plan-reviewer

- [x] CRITICAL: неполный масштаб H/S стыка отличается от HP. Fix: `00-overview.md` формула max(RT,|H|) и max(R,|S|), положительная полная копия O2; `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 9/10, проверено по hp.cpp и O2).
- [x] HIGH: грамматика не определяет пробелы, EOF, metadata и CHON. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, порядок и byte limits определены).
- [x] HIGH: UTF-8 path может быть переинтерпретирован ACP. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`: wide/u8path и реальные E2E. Commit: a12e2b6. (Уверенность: 8/10, Windows путь явен).
- [x] HIGH: пользовательский HP может быть немонотонным. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`, `04-docs.md`: warning, synthetic два корня и отказ bracket. Commit: a12e2b6. (Уверенность: 8/10, уникальность не утверждается).
- [x] HIGH: нет точных schemas и матрицы флагов. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, структуры и режимы описаны).
- [x] MEDIUM: числовой underflow/locale. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, ложный ноль отклоняется).

## Round C+D — Task Executability and Cross-Task Coherence

- [x] HIGH: parent junction/reparse мог обходить проверку конечного файла. Fix: `00-overview.md` § «Уточнения независимого Round C+D», `01-dev-app.md`, `03-test-writer.md`: проверка всех компонентов и handle до чтения, тест parent junction. Commit: 4b9740c. (Уверенность: 8/10, локальный threat model указан).
- [x] HIGH: IDs GUI не сопоставлены действиям и опции импорта. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`: IDs 1035–1039 и режимы off/on. Commit: 4b9740c. (Уверенность: 9/10, действия и тесты определены).
- [x] HIGH: структура materials и units не определяла фазы/h. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`: formula/mixture, отдельные phase/enthalpy_phase, null h, units/intervals. Commit: 4b9740c. (Уверенность: 9/10, поля заданы).
- [x] MEDIUM: условный wmain и кроссплатформенная сборка. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`. Commit: 4b9740c. (Уверенность: 8/10, поведение определено).
- 01-dev-app: строгий формат, snapshot/SHA и локальные файлы. 02-dev-app: режимы, Unicode и GUI. 03-test-writer: provenance, атомарность, HP и границы. 04-docs: ограничения и неподдержанные режимы. Между задачами конфликтов после исправления не найдено. Итоговый PASS. (Уверенность: 8/10, независимый аудированный отчёт).
