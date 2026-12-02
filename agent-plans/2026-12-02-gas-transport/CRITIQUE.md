# CRITIQUE: 2026-12-02-gas-transport

## Round B — strict-plan-reviewer

- [x] CRITICAL: Wilke fallback не был вычислимо определён. Fix: `00-overview.md` — явные φ/ψ формулы и synthetic численный эталон, `02-dev-app.md`, `04-test-writer.md`. Commit: eb3e681. (Уверенность: 8/10, формулы и входы заданы).
- [x] HIGH: отсутствовал точный transport JSON и зависимости V/C. Fix: `00-overview.md`, `03-dev-app.md`, `04-test-writer.md`; статусы и null, ссылки и диапазоны. Commit: eb3e681. (Уверенность: 8/10, схемы определены).
- [x] HIGH: 01 модуль не проверялся компиляцией. Fix: `01-dev-app.md`, standalone MSVC compile и hash/extraction. Commit: eb3e681. (Уверенность: 8/10, отдельная проверка предусмотрена).
- [x] HIGH: возможно повторное решение равновесия. Fix: `03-dev-app.md`, `04-test-writer.md`; один solve и передача Result/HPResult. Commit: eb3e681. (Уверенность: 8/10, ownership и тест заданы).
- [x] HIGH: не описаны дубли, фазы и переполнение. Fix: `00-overview.md`, `02-dev-app.md`, `04-test-writer.md`; явные ошибки и устойчивое суммирование. Commit: eb3e681. (Уверенность: 8/10, случаи перечислены).
- [x] MEDIUM: границы и повреждённые записи. Fix: `00-overview.md`, `02-dev-app.md`; верхний интервал, данные не маскируются. Commit: eb3e681. (Уверенность: 8/10, поведение явно).

## Round C+D — Task Executability and Cross-Task Coherence

- [x] HIGH: Для чистого C-only газа λ доступна без V, ψii=1. Fix: `00-overview.md:75`, `02-dev-app.md`, `04-test-writer.md` — отдельные проверки чистого газа и смеси. Commit: 04e109f. (Уверенность: 9/10, следует из формулы смеси).
- [x] HIGH: Неполная схема sources. Fix: `00-overview.md:83`, `02-dev-app.md`, `03-dev-app.md`, `04-test-writer.md` — имена, источники, условия, единицы, диапазоны, ревизия и SHA. Commit: 04e109f. (Уверенность: 9/10, поля заданы).
- [x] HIGH: estimate μ может работать без индивидуальной C. Fix: `00-overview.md:75`, `02-dev-app.md`, `04-test-writer.md`. Commit: 04e109f. (Уверенность: 9/10, зависимости и synthetic test определены).
- [x] HIGH: Git autocrlf может изменить исходный хэш. Fix: `00-overview.md:84`, `01-dev-app.md`, `04-test-writer.md` — точечный .gitattributes -text и проверка байтов. Commit: 04e109f. (Уверенность: 9/10, установленный config учтён).
- [x] HIGH: docs roadmap противоречил существующим сериям, docs-check предшествовал 05. Fix: `04-test-writer.md`, `05-docs.md` — документацию проверяет VG, отложен transport на сериях/картах. Commit: 04e109f. (Уверенность: 9/10, порядок задач проверен).
- 01-dev-app: данные и офлайн reproducibility; 02-dev-app: физика и test seam; 03-dev-app: опциональные CLI/GUI и provenance; 04-test-writer: тесты; 05-docs: ограничения и roadmap.
- Между задачами конфликтов после исправления не найдено. Два независимых C+D: PASS. (Уверенность: 8–9/10, аудированные отчёты).
