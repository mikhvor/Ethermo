# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-01-hp-mass-input/`

## Goal and Scope

Ownership: `src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp`. На основе API 01 добавить разобранные и валидируемые HP и --mass входы в CLI и Unicode GUI, выбор прямой H либо user h, явный выбор аддитивности кислоты и предупреждения. Сохранить существующий TP parse_arguments и JSON, коды и GUI IDs; расширить интерфейс без смешения режимов. Для HP один общий путь расчёта, тот же JSON на GUI и CLI, исключение избыточных или противоречивых флагов и сброс старого GUI результата при ошибке. Назначить стабильные новые IDs и задокументировать в task evidence.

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


Соблюдать фиксированные ASCII names, HP JSON, флаги, взаимные исключения и IDs 1007–1012 из 00-overview.md. Поле состава принимает `mass:NAME=KG`. Прямое H и табличное H показывают предупреждение о неподтверждённом согласовании с NASA.

GUI в HP не передаёт заполненное поле TP температуры 1001; в TP не передаёт поля и флаги HP независимо от их содержимого. CLI несовместимые флаги отклоняет.
