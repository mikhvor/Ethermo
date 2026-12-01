# CRITIQUE: 2026-12-01-hp-mass-input

## Round B — strict-plan-reviewer

- [x] CRITICAL: абсолютный допуск не масштабировался. Fix: `00-overview.md`, `03-test-writer.md`: энергетический масштаб пропорционален составу, тест 1e-10–1e6. Commit: 5715499. (Уверенность: 8/10, масштаб и тесты заданы).
- [x] CRITICAL: неопределённые скачки HP и непрерывность bracket. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`: первый HP только газ, проверка полного покрытия и стыков, тест seam скачка, явные ошибки. Commit: 5715499. (Уверенность: 8/10, ограничения и проверки описаны).
- [x] HIGH: неполные эталонные входы. Fix: `03-test-writer.md`, `00-checklist.md`: интервалы, давления, кандидаты. Commit: 5715499. (Уверенность: 9/10, входы указаны).
- [x] HIGH: отсутствовал воспроизводимый CLI/GUI JSON и IDs. Fix: `00-overview.md`, `02-dev-app.md`: имена компонентов, JSON, IDs, флаги. Commit: 5715499. (Уверенность: 8/10, контракт записан).
- [x] HIGH: отсутствовал test seam скачка и ошибки TP. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`. Commit: 5715499. (Уверенность: 8/10, seam описан).
- [x] MEDIUM: прямая H без provenance. Fix: `00-overview.md`: `user_direct`, предупреждение, единицы и пересчёт kJ/kg. Commit: 5715499. (Уверенность: 8/10, риски видимы).

## Round C+D — Task Executability and Cross-Task Coherence

Ожидается независимый отчёт.
