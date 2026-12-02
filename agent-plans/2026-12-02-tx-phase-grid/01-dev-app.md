# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-02-tx-phase-grid/`

## Goal and Scope

Ownership: src/phase_grid.*, CMakeLists.txt. Реализовать отдельный типизированный API 2D из 00-overview, независимый существующий 1D/solve для каждого узла, упорядочивание и глобальную/поузловую валидацию, без повторного вычисления и без изменения 1D API. Точные статусы, excluded_zero_balance, устойчивый контроль count/overflow и ограничение 1024, координаты/единицы и threshold только для описания фазы. Передать типы 02, CMake берёт VERSION.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/series.cpp`, `src/equilibrium.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/series_tests.cpp`, `tests/gui_tests.cpp`, `tests/json_test.hpp`, `docs/specs/tp-equilibrium/spec.md`, `docs/user/data-and-models.md`. Сохранить TP/HP/series/transport/relax API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/phase_grid.*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp, src/grid_view.hpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 фиксирует типизированный API, отдельные GridRequest/GridResult и test seams; 02 владеет serialization, typed view-model, CLI/GUI и использует результат без повторного solve. При изменении чужой зоны Plan Executor назначает fix cycle. 03 проверяет продуктовый API и сквозные интерфейсы, не меняет src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

01 заранее связывает GUI target с `comdlg32` на Windows для Save dialog задачи 02, не добавляя product UI code; CMake остаётся единым владельцем 01.

Round A/B: соблюсти строго возрастающие представимые координаты при N>1, проверить end-start и умножение count до выполнения; границы и отказы по дополнению overview.
