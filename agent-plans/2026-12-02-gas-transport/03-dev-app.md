# Task: 03-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 02-dev-app
**Plan:** `agent-plans/2026-12-02-gas-transport/`

## Goal and Scope

Ownership: src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp. Добавить --transport strict|estimate только к одиночным TP/HP и GUI selector 1021 off/strict/estimate, используя одно ядро/API, вывод opt-in transport с результатами, единицами, источниками и диагностикой по overview. Недоступность transport не делает равновесие ошибочным. Без opt-in старые JSON и статусы неизменны; серии/карты с transport явно отклонять. Не потерять mass_input/user enthalpy warnings, старые GUI IDs 1001–1020, обеспечить читаемость controls.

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

Round A/B: JSON со строго заданными ключами, null и отдельными статусами по overview; расчёт равновесия ровно один раз, transport вызывается по тому же Result/HPResult.tp_result и не теряет mass/user warnings. Ожидаемые отсутствия данных — доступные статусы, ошибки данных и неучтённые исключения не подменять тихим fallback.

Round C+D: сериализовать и структурно проверять источники по обязательной схеме `sources` из overview, сохраняя user warnings и элементы estimated_pairs.
