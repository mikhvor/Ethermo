# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-02-conditional-relaxation/`

## Goal and Scope

Ownership: src/relaxation.*, CMakeLists.txt. Реализовать отдельный typed API и эволюцию по математическим формулам/ограничениям 00-overview; independent row basis, масштабированный rank-revealing solve, отсутствие скрытой регуляризации, RK2 step doubling, positivity всех стадий, G и все балансы каждой принятой точки. Лимит шагов, намеренно малые лимиты и численная диагностика — тестируемый seam; список сохранённых точек ограничен. NASA allowlist нейтральности и отдельно указанный synthetic seam, никаких вымышленных NASA данных. CMake собирает модуль. Вернуть точный интерфейс 02.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/thermo.cpp`, `src/equilibrium.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/core_tests.cpp`, `tests/gui_tests.cpp`, `tests/transport_tests.inc`, `docs/specs/tp-equilibrium/spec.md`, `trusov/32.pdf`. Сохранить TP/HP/series/transport API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/relaxation.*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 фиксирует типизированный API, test-only injectable synthetic thermodata и диагностические seams; 02 владеет serialization, CLI/GUI и использует 01 без повторного запуска. Если нужен пересмотр чужих файлов, Plan Executor назначает fix cycle. 03 проверяет интерфейсы, не меняет src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: индивидуальный atol_i и безразмерные scale-invariant остатки/G — из overview. Solve λ с D/maxD, derivative с исходным D. Контрольные точки 2–101 достигаются точным укорочением шага без интерполяции; test-only observer каждого принятого шага, derivative seam, injected отказ стадии и ограничение max_attempts. τ=0 и все ошибки — как в overview.
