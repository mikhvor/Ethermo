# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-02-tx-phase-grid/`

## Goal and Scope

Ownership: src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp, src/grid_view.hpp. Реализовать заданные CLI/GUI, строгую матрицу флагов и статус/JSON. Один GridResult служит и JSON, и optional typed view-model CommandOutput, без второго solve или парсинга JSON; сохранять старую структуру и exit codes. Отдельное GDI дочернее окно, дискретные маркеры с легендой/координатами, возможность выбора фазы и сохранения точного исходного JSON через Save dialog, проверка ошибок записи; seam стилей/геометрии, resize/DPI и обработка ошибок/неактивных режимов. Для CMake link comdlg32 координировать с 01 через заранее определённый seam; не менять CMake в этой задаче.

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

GUI расчёт синхронный: предупреждать пользователя до запуска о возможной временной неотзывчивости и невозможности отмены; хранить полный UTF-8 JSON независимо от EDIT, проверять предел и длину после установки, при усечении — явная ошибка отображения с сохранением доступа к экспорту полного результата.

Round A/B: `grid_view.hpp` только inline/header-only без WinMain; выбор фазы по candidate и типу, чтобы all-failed карта рисовала кресты. Save seam для отмены/ошибки/проверки сырых байтов. На grid явно уведомлять об отключённых HP/relax/transport и не отправлять их флаги; при выходе восстанавливать доступность. Scroll bounds — нижняя граница controls плюс margin, синхронизация child HWND при ненулевом offset, WM_SIZE/WM_DPICHANGED и repaint.

Ось x слева направо, T снизу вверх; текстовый доступный статус выбранного мышью/клавиатурой узла — ID 1034 с индексом, T, x, фазовым количеством либо ошибкой. При плотной сетке выбор по индексам и JSON остаются доступны.

Root grid JSON содержит thermodynamic_data с kind/revision/SHA/p° по overview; injected набор не объявлять NASA по именам. Save seam: UTF-8 без BOM, тестируемые cancel/write error/overwrite и нативное подтверждение перезаписи.
