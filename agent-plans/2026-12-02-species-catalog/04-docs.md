# Task: 04-docs

**Assignee:** docs
**Status:** TODO
**Depends on:** 03-test-writer
**Plan:** `agent-plans/2026-12-02-species-catalog/`

## Goal and Scope

Ownership: README.md, docs/user/**. Документировать точную грамматику ETHERMO_NASA9 1, лимиты, единицы, p0, интервалы и стыки/gaps, атомарность и SHA, реальные Unicode пути, примеры CLI/GUI, отдельные materials. Пример только вымышленные коэффициенты с явной пометкой исключительно для тестов, не физические данные, либо лицензированные с конкретным provenance. Указывать, что neutral/charge/source/license/reference state и права — непроверенные утверждения пользователя, unknown не означает разрешения; импорт не распространяется автоматически, нет физической валидации. Неподдерживаемые режимы и области NASA/HP явно описать.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/thermo.cpp`, `src/hp.cpp`, `src/material.cpp`, `src/command.cpp`, `src/cli.cpp`, `src/gui.cpp`, `data/PROVENANCE.md`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/gui_tests.cpp`, `docs/specs/tp-equilibrium/spec.md`, `docs/user/user-enthalpies.md`. Preserve old API/JSON where no import.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/species_catalog.*, src/material.cpp, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 публикует типизированный API snapshot/provenance и read-only материалы, CMake link; 02 владеет CLI/GUI, диспетчеризацией и JSON; 03 тесты. Если понадобится изменение чужой зоны, Plan Executor назначает fix cycle, не менять ownership молча.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Пользовательский HP: несогласованная/немонотонная H может иметь несколько корней, bracket failure не доказывает их отсутствие, физическая корректность не подтверждается численным успехом; указать это в документации.

Документировать ограничение локальным обычным файлом: UNC/сетевые диски, devices, pipes, каталоги и reparse points не поддерживаются.
