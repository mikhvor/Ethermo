# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-02-species-catalog/`

## Goal and Scope

Ownership: src/species_catalog.*, src/material.cpp, CMakeLists.txt. Создать неизменяемый catalog snapshot с раздельным provenance без изменения aggregate Species и built-in NASA. Строгий построчный парсер грамматики из overview, UTF-8/лимиты/locale-independent числа, charge/phase/atoms/p0, H/S стыки, gap/endpoints, атомарное отклонение и ID коллизии. Одно бинарное bounded чтение + SHA-256 по тем же байтам, Windows wide path, отдельная metadata для каждого вида. CNG SHA-256 и bcrypt link Windows, остальные платформы по overview. Создать read-only API существующей materials таблицы без дублирования и без ложного h для N2O, source и unknown. Описать точные типы и тестовый seam изменения файла после захвата; 02 не должен зависеть от временных ссылок.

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

Round A/B: точная грамматика UTF-8/BOM/порядка/чисел и формула H/S стыка в overview; проверять полную pinned O2 копию, не считать её заведомо непрерывностным отказом. Неподтверждённые source/license/reference и charge остаются утверждениями пользователя.

Round A/B: SHA test-only seam over arbitrary bytes для empty/abc vectors. Отвергать overflow и ненулевой decimal, округлившийся в ноль; задать `line=null` если ошибка открытия/размера до номера строки. Размер/грамматика/atomic mutation согласно overview.

Round A/B: Windows importer принимает локальные обычные disk files, отклоняет UNC/сетевой диск, устройство/pipe, каталог и reparse point согласно overview; проверить до bounded read и type открытого handle. Никаких обещаний отсутствия гонок привилегированного локального процесса.

Round C+D: до открытия данных проверять все существующие компоненты абсолютного пути (включая родительские директории) на reparse, отклонять UNC/device/pipe и сетевые volume aliases; после единственного открытия handle проверить тип disk и отсутствие directory. При привилегированных гонках не обещать полную защиту.
