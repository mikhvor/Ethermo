# Task: 04-docs

**Assignee:** docs
**Status:** TODO
**Depends on:** 01-dev-app, 02-dev-app, 03-test-writer
**Plan:** `agent-plans/2026-12-01-hp-mass-input/`

## Goal and Scope

Ownership: `README.md, docs/user/**`. Документировать HP CLI и Windows GUI, прямой H и массу, user h и предупреждения, неизвестные T/p/отсчёты и отсутствие экспериментальной проверки, риск NASA-согласования, 70/30 смесь, отсутствующий N2O и случаи отказа. Привести примеры с формулами пользователя и проверенные тесты, не выдавая расчёт как физически валидированный. Обновить user-enthalpies.md и руководство в соответствии с реализованным поведением. Явно сохранить roadmap: серии, фазовые карты, транспорт, условная кинетика и её неприменимость для физического времени.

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
