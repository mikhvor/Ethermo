# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-01-hp-mass-input/`

## Goal and Scope

Ownership: `src/thermo.hpp, src/thermo.cpp, src/equilibrium.cpp, src/hp*, src/material*, CMakeLists.txt`. Реализовать отдельный HP Request/Result API, сохраняющий существующие TP aggregate Request и json(Result). Bracketed TP root с проверками диапазонов и конечной невязки из 00-overview; фиксированный конечный лимит и диагностика. Реализовать явный массовый ввод и изолированные от NASA пользовательские формулы и h с provenance и предупреждениями, правила аддитивности и ошибки. Обеспечить тестовый seam для NASA9 с искусственными коэффициентами, не использовать synthetic_g_rt режим для энтальпии. Не позволять неявное включение реакционных теплот или h input дважды; выводить полную H продукта. Документировать точный API и имена компонентов для 02.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/equilibrium.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/core_tests.cpp`, `tests/gui_tests.cpp`, `docs/specs/tp-equilibrium/spec.md`, `docs/user/user-enthalpies.md`. Сохранить TP API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/thermo.hpp, src/thermo.cpp, src/equilibrium.cpp, src/hp*, src/material*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

Договорённость: 01 закрепляет в thermo.hpp/API реализуемые структуру и формат HP/массового ввода, 02 использует их без изменения файлов 01. Если нужен пересмотр, Plan Executor назначает fix cycle. 03 читает интерфейсы и проверяет результат не меняя src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; сверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После завершения 03 полные suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.


Обеспечить полный контроль непрерывности bracket по всем участкам данных, явный отказ от конденсированных кандидатов HP и test-only evaluator/iteration seam по 00-overview.md. Нормировать невязку на E масштаба системы. Физических гарантий уникальности не заявлять. Вывести поля/метаданные источника H и структуру HP JSON, совместимую с GUI.

Синхронизировать версию CMake project с корневым VERSION 0.2.0; проверить совпадение после configure без дублирующихся несогласованных источников.
