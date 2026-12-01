# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-02-gas-transport/`

## Goal and Scope

Ownership: src/transport.hpp, src/transport.cpp, CMakeLists.txt. Реализовать standalone transport API для заданной температуры и состава, фаз и policy из overview, строгую обработку каждого положительного газового вида, чистые NASA V/C и парные функции, μ и λ_frozen по RP-1311, исключение конденсата с предупреждением. Missing pair: fallback только явно выбранным NASA/Wilke и каждую оценку маркировать; out-of-range существующей пары не заменять. Missing V/C приводит к подробной недоступности зависящих свойств, не к ложной величине. Независимые статусы, расчётные единицы и источники, интервалы, ограничения и точный API для 03. Сохранить VERSION/CMake single source.

## Context

`00-overview.md`, NASA RP‑1311 §5 и TM‑4647, закреплённый trans.inp, `src/thermo.hpp`, `src/command.cpp`, `src/gui.cpp`, `src/series.cpp`, `data/PROVENANCE.md`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/series_tests.cpp`, `tests/gui_tests.cpp`, `docs/specs/tp-equilibrium/spec.md`. Сохранить TP/HP/серии и их старые JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| data/transport*, data/PROVENANCE.md, .gitattributes, src/transport_data.* | 01-dev-app | read-only после коммита |
| src/transport.hpp, src/transport.cpp, CMakeLists.txt | 02-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 03-dev-app | read-only после коммита |
| tests/** | 04-test-writer | read-only |
| README.md, docs/user/** | 05-docs | read-only |

01 фиксирует типизированный API коэффициентов, 02 использует его и фиксирует transport API, 03 сериализует и формирует флаги, 04 проверяет. Исправление чужой зоны — через Plan Executor и отдельный fix cycle, не менять ownership молча.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 04 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: реализовать вычислимую Wilke φ и NASA ψ из overview; различать pair absent/out-of-range/data error и отдельно V/C зависимости. Поддержать injected data fixture и test-only φ/ψ access, не допуская production подмену. Все входы конечны, положительные доли не отбрасывать; обработать дубликаты/фазы и переполнение. Верхний интервал на границе, кроме последней верхней границы.

Round C+D: для единственного положительного газа с C-only и отсутствующей V μ unavailable, но λ=C поскольку ψii=1; для смеси двух или более положительных газов отсутствие V любого вида делает μ и λ unavailable. Не вызывать парную формулу для i=j.

Round C+D: объект sources описан в overview: виды, свойство V/C/V_pair, точный reference, URL/revision/SHA, единица источника и диапазон выбранной записи; пара представлена лексикографически упорядоченными именами, оценки отдельно.

Round C+D: при отсутствующей паре estimate требует V всех видов и молярные массы; C не требуется для μ. Если C отсутствует, V и массы полные, μ доступна с маркировкой Wilke, λ unavailable. Synthetic тест обязателен.
