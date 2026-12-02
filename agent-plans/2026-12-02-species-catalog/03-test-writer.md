# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 02-dev-app
**Plan:** `agent-plans/2026-12-02-species-catalog/`

## Goal and Scope

Ownership: tests/**. Независимые фикстуры O2 NASA копия под TEST_O2, проверка Cp/H/S/G и TP/HP, соседние стыки и gap endpoints, наследование полей, два блока; known SHA-256 vectors, BOM/LF/CRLF, snapshot mutation seam и атомарность, недоверенный input UTF-8/размер/число/locale/charge/phase/unknown ключи/metadata/интервалы/коллизии; экранирование JSON, unknown license, невыдуманные права. Создать временный настоящий путь с кириллицей и вне BMP и проверить CreateProcessW CLI и GUI W file path, не только преобразование строки. Все несовместимые режимы явно отклонять; полноценные регрессии TP/HP/transport/series/grid/relax без флага, provenance и предупреждения. GUI скриншоты success/error/Unicode/narrow/проверенный DPI в build/visual-evidence/species-catalog, Plan Executor просматривает и переносит plan evidence; неподтверждённое NOT VERIFIED.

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
