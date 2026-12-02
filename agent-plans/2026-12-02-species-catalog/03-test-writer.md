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

Round A/B: точные тесты грамматики whitespace, строк, разделения по первому =, окончания файла, BOM/CRLF, -0/exponent в атомах; H/S сравнение на стыках с большими ненулевыми значениями и шкалой HP. Полная копия O2 положительный пример (стык 1000 K), а ошибочный стык проверяется отдельным намеренно повреждённым synthetic fixture.

Round B: проверить точные JSON schemas catalog/materials/preview, отсутствие лишних флагов и отказ до открытия пути, повтор --thermo-file. Synthetic nonmonotone H/R=T−0.001T² с двумя корнями и brackets [350,650]/[300,550] — по overview; не требовать ложную уникальность. Стыки NASA O2 1000/6000 K проверять с полной точностью, без округления перед сравнением.

Round A/B: fixtures O2 и TEST_O2 проверять в отдельных TP/HP вызовах; пределы и +1, SHA empty/abc/BOM/CRLF, snapshot mutation A→B и invalid multi-record rollback, real GUI file-open и CreateProcessW с U+1F9EA, preview >64 KiB; underflow числа и locale. Справку о сетевом пути не подменять ложным утверждением об отсутствии любого сетевого чтения ОС.

Проверить отказ UNC/сетевого диска, каталога, reparse и device/pipe до чтения, реальные Unicode локальные файлы принимаются; ошибка открытия/типа/размера имеет line=null, syntax — 1-based. Metadata лимит 1024/+1 bytes и другие точные границы.

Round C+D: parent junction/reparse, UNC/device/pipe/network volume отклоняются до чтения и тестируются счётчиком; реальный parent junction при доступности ОС, иначе NOT VERIFIED. Проверить каждую кнопку/поле 1035–1039, opt-in off/on, preview, материалы и TP/HP с кириллицей/U+1F9EA.

Round C+D: строго сравнить типы `units`, intervals_K, atoms_or_mixture, phase и enthalpy_phase, null h N2O/смеси; O2/H2/CH4 входная phase unknown при enthalpy_phase liquid.

Проверить сборку второго доступного toolchain/платформы, если доступен; иначе NOT VERIFIED, не PASS.
