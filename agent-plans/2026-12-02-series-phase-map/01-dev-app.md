# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-02-series-phase-map/`

## Goal and Scope

Ownership: src/thermo.hpp, src/series.*, CMakeLists.txt. Реализовать выделенные API серий и карты по 00-overview: проверка глобальных входов, ограниченный равномерный набор координат, независимые solve/solve_hp, структурированные ошибки/фазы на каждом узле. Фазу с отсутствующим элементом отражать excluded_zero_balance, не подменять отсутствие вычисления нулём. Принимать типизированные Request/HPRequest без зависимости от ParsedCommand; 02 самостоятельно хранит исходный ParsedCommand и mass metadata. Учитывать исключение графита HP; гарантировать консистентность сериализации с одиночными расчётами. Новые имена и подписи публичных API зафиксировать для 02. Сохранить VERSION/CMake single source.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/equilibrium.cpp`, `src/hp.cpp`, `src/material.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/gui_tests.cpp`, `tests/c1_baseline.inc`, `docs/specs/tp-equilibrium/spec.md`. Сохранить единичные TP/HP API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/thermo.hpp, src/series.*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 фиксирует типизированные запросы/результаты; 02 владеет serialization и метаданными; если нужен пересмотр чужих файлов, Plan Executor назначает fix cycle. 03 проверяет продуктовый API и сквозные интерфейсы, не меняет src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: typed API узлов не зависит от ParsedCommand; Result/HPResult или конкретная ошибка, один solve на точку, 02 сериализует и дополняет metadata без повторного solve. Возвратить газовые виды и количество единой газовой фазы как сумму; обеспечить excluded_zero_balance для выбранных конденсированных кандидатов.
