# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 02-dev-app
**Plan:** `agent-plans/2026-12-02-tx-phase-grid/`

## Goal and Scope

Ownership: tests/**. Автотесты из overview: 1D каждой строки, одиночный solve каждого узла и CHON/KKT, Cantera графит 1800 K .7/.8/.9, endpoints x=0/1 и excluded_zero_balance, полный и частичный отказ, порог не меняет solve, количество и overflow, T data min/max, неправильные/конфликтные флаги, строгая структурная JSON схема, старые API. GUI/CLI, deterministic seam каждого стиля/маркера/подписи/ошибки, одиночные оси, плотность/resize/DPI, сохранённый JSON, очистка предыдущего графика, partial/failed. Запуск второго компилятора при наличии, иначе NOT VERIFIED.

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

03 сохраняет runtime screenshots success, partial/failed, узкое окно и проверенный DPI в `build/visual-evidence/tx-grid/`, проверяет клавиатуру/focus/подписи/контраст, и передаёт пути/среду Plan Executor для просмотра и сохранения plan evidence. Непроверенные DPI — NOT VERIFIED. См. Design Decisions в overview.

Измерить максимальную сетку 1024 узла на текущей машине с кодом выхода и временем, проверить восстановление управления GUI; JSON >64 KiB проверить на отсутствие скрытого усечения и экспорт полного исходного payload byte-for-byte. Неподтверждённое время worst case не превращать в гарантию.

Round A/B: выполнить примеры partial/failed по overview, 1×N/N×1, 32×32, 17×61, разбираемое overflow и nextafter(1,+∞) N=3, полное сохранение JSON. В all-failed C(gr) map показывать кресты без успешных phases; тестировать seam Save success/cancel/write failure и сырые UTF-8 байты; scroll вниз, resize при ненулевом offset и grid↔HP/relax/transport. Для каждой точки численные/структурные допуски и отдельные баланс/KKT по overview.

Round A/B: выполнить основную 3×9 T=1700/1800/1900 и x=.1… .9 со сравнением всех узлов, строгими балансами/KKT и эталонной строкой 1800 K; сетка 64×16 H2 для лимита и экспорта, 64×17/65×1/нулевой count — до выделения памяти, несимметричная 2×3 для порядка, nextafter отдельно для T/x.

Проверить ориентацию T снизу вверх/x слева направо, текст ID 1034 при выборе узлов клавиатурой и мышью, включая overlapping и ошибки; цвета дополняются формой и текстом.

Проверить thermodynamic_data у встроенного NASA и synthetic caller_supplied, exact revision/SHA/p°, отсутствие ложного NASA для injected данных; сохранение UTF-8 без BOM, overwrite/cancel/write failure и нет изменений старых тестов.
