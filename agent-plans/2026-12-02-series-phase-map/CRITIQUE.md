# CRITIQUE: 2026-12-02-series-phase-map

## Round B — strict-plan-reviewer

- [x] CRITICAL: Typed API 01 зависел от ParsedCommand и сериализации 02. Fix: `00-overview.md`, `01-dev-app.md`, `02-dev-app.md`; один вызов solve, сериализация 02 и сохранение метаданных. Commit: 2717843. (Уверенность: 8/10, границы API записаны).
- [x] HIGH: отсутствовало количество единой газовой фазы. Fix: `00-overview.md`, `01-dev-app.md`, `03-test-writer.md`: сумма газовых видов и отдельные конденсированные фазы. Commit: 2717843. (Уверенность: 9/10, сумма и тест определены).
- [x] HIGH: не классифицированы глобальные/поузловые ошибки. Fix: `00-overview.md`, `02-dev-app.md`, `03-test-writer.md`, `00-checklist.md`: правила status и exit 2/3. Commit: 2717843. (Уверенность: 8/10, ошибочные сценарии заданы).
- [x] HIGH: неполный пример частичного отказа. Fix: `00-overview.md`, `03-test-writer.md`: случаи 199/200/201 K H2 и 250/300/350 K CH4/H2/C(gr). Commit: 2717843. (Уверенность: 9/10, примеры воспроизводимы по текущим данным).
- [x] HIGH: не зафиксирована матрица параметров осей. Fix: `00-overview.md`, `02-dev-app.md`. Commit: 2717843. (Уверенность: 8/10, обязательные и запрещённые флаги указаны).
- [x] MEDIUM: RG-003 предполагал хрупкое сравнение JSON. Fix: `00-overview.md`, `03-test-writer.md`: структурная проверка, числовые допуски и отдельные балансы/KKT. Commit: 2717843. (Уверенность: 8/10, критерии измеримы).

## Round C+D — Task Executability and Cross-Task Coherence

- [x] HIGH: Cross-Agent Context противоречиво назначал сериализацию 01. Fix: `01-dev-app.md:25`, `02-dev-app.md:25`, `03-test-writer.md:25`, `04-docs.md:25` — 01 typed API, 02 serialization. Commit: 1f9037a. (Уверенность: 9/10, владение единообразно).
- [x] HIGH: root element_moles карты ошибочно постоянны. Fix: `00-overview.md:65`, `02-dev-app.md:41`, `03-test-writer.md:41` — bA/bB в root, element_moles каждого узла включая ошибки. Commit: 1f9037a. (Уверенность: 9/10, меняющийся баланс явен).
- [x] HIGH: предупреждение HP терялось при полном отказе. Fix: `00-overview.md`, `02-dev-app.md:41`, `03-test-writer.md:41`: формирование до solve и тест failed HP. Commit: 1f9037a. (Уверенность: 8/10, предупреждение доступно при любой серии).
- 01-dev-app: typed API отделён от ParsedCommand. 02-dev-app: сериализация и metadata у одного владельца. 03-test-writer: проверяет ошибки, карты, KKT, интерфейсы и RG-003. 04-docs: зависимости согласованы.
- Между задачами конфликтов после исправления не найдено. Итоговый PASS. (Уверенность: 8/10, независимый аудированный отчёт).
