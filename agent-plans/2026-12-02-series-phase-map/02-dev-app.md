# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-02-series-phase-map/`

## Goal and Scope

Ownership: src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp. Добавить новые режимы и флаги/схемы из 00-overview, строгую проверку конфликтов и координат, совместное единое API, 0/2/3 exit codes и JSON. Обеспечить отображение частичных ошибок; сохранить все одиночные формы, mass_input/warnings, старые GUI IDs и задать 1013–1020. UI компонуется и управляется Windows без перекрытий; неактивные поля режимов не передаются. Не менять файлы 01.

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

Round A/B: реализовать root request с условиями, provenance и warnings даже при failed; сериализовать типизированный результат 01 и mass metadata без повторного solve. Соблюдать матрицу флагов, строго различать global exit 2 и point error exit 3, включая unknown candidate и HP графит по 00-overview. GUI передаёт только активные поля и не теряет состав и фиксированную H.

Round C+D: до любого solve формировать предупреждение HP об условиях и совместимости NASA для user_direct/user_table_unverified и включать в root request независимо от исхода, добавляя mass warnings; одиночный JSON не менять. У карты element_moles не общий: bA/bB в root, element_moles каждого x в соответствующей точке, в том числе ошибочной.
