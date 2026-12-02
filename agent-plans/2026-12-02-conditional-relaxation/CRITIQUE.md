# CRITIQUE: 2026-12-02-conditional-relaxation

## Round B — strict-plan-reviewer

- [x] CRITICAL: немасштабируемые полы баланса и G. Fix: `00-overview.md` — относительные балансы, масштаб G по количеству и тест 1e−20/1/1e20; `03-test-writer.md`. Commit: 25b8a7b. (Уверенность: 8/10, условия масштаба заданы).
- [x] HIGH: масштаб D мог исказить скорость. Fix: `00-overview.md`, `01-dev-app.md` — нормирование только для λ, производная с исходным D, k×c/τ/c. Commit: 25b8a7b. (Уверенность: 9/10, масштаб сохранён).
- [x] HIGH: общий atol скрывал ошибку следового вида. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md` — atol_i от начального вида, явная непредставимость. Commit: 25b8a7b. (Уверенность: 8/10, шкала каждого вида явная).
- [x] HIGH: эталоны не имели полной настройки и допусков. Fix: `00-overview.md`, `03-test-writer.md`: T, rtol, независимые SciPy и количественные допуски. Commit: 25b8a7b. (Уверенность: 8/10, тесты конкретизированы).
- [x] MEDIUM: τ=0 и деградация начальной/пробной стадии, большой вывод. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`. Commit: 25b8a7b. (Уверенность: 8/10, статусы и E2E определены).

## Round C+D — Task Executability and Cross-Task Coherence

Ожидается независимый отчёт.
