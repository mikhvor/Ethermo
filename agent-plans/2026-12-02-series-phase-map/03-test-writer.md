# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 01-dev-app, 02-dev-app
**Plan:** `agent-plans/2026-12-02-series-phase-map/`

## Goal and Scope

Ownership: tests/**. Автотесты всех осей TP-T/TP-p/HP-p: каждый успешный и ошибочный узел против одиночного, N=1/границы/предел, некорректные точки/форматы, частичный и полный отказ, GUI/CLI. Карта CH4/O2 с Cantera значениями и допусками overview, нулевой элемент и excluded_zero_balance, x=0/1, threshold=0 и положительный, неверные вектора, графит, стабильные фазы и статусы, KKT и баланс. HP по p при фиксированной H, графит в кандидате даёт ожидаемый отказ; сохранение provenance и user table warnings. Исправить RG-003: структуру и все важные поля TP JSON сравнивать численно с задокументированными abs+rel допусками, не побайтово на 17 цифр; ошибки и schema проверять строго. Полный suite под Windows и второй компилятор если доступен, иначе отметить неподтверждённость.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/equilibrium.cpp`, `src/hp.cpp`, `src/material.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/gui_tests.cpp`, `tests/c1_baseline.inc`, `docs/specs/tp-equilibrium/spec.md`. Сохранить единичные TP/HP API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/thermo.hpp, src/series.*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 фиксирует типизированные запросы/результаты и интерфейс serialization для 02; если нужен пересмотр чужих файлов, Plan Executor назначает fix cycle. 03 проверяет продуктовый API и сквозные интерфейсы, не меняет src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.
