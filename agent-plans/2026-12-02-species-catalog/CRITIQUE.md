# CRITIQUE: 2026-12-02-species-catalog

## Round B — strict-plan-reviewer

- [x] CRITICAL: неполный масштаб H/S стыка отличается от HP. Fix: `00-overview.md` формула max(RT,|H|) и max(R,|S|), положительная полная копия O2; `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 9/10, проверено по hp.cpp и O2).
- [x] HIGH: грамматика не определяет пробелы, EOF, metadata и CHON. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, порядок и byte limits определены).
- [x] HIGH: UTF-8 path может быть переинтерпретирован ACP. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`: wide/u8path и реальные E2E. Commit: a12e2b6. (Уверенность: 8/10, Windows путь явен).
- [x] HIGH: пользовательский HP может быть немонотонным. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`, `04-docs.md`: warning, synthetic два корня и отказ bracket. Commit: a12e2b6. (Уверенность: 8/10, уникальность не утверждается).
- [x] HIGH: нет точных schemas и матрицы флагов. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, структуры и режимы описаны).
- [x] MEDIUM: числовой underflow/locale. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`. Commit: a12e2b6. (Уверенность: 8/10, ложный ноль отклоняется).

## Round C+D — Task Executability and Cross-Task Coherence

Ожидается независимый отчёт.
