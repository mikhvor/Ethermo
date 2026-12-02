# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-02-conditional-relaxation/`

## Goal and Scope

Ownership: src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp. Изолированный --relax режим по overview, явный список n/k и конфликтующих опций; достоверно разделить флаги без значений, не обходить проверку. GUI selector 1022, τ 1023, состав 1024, k 1025, остальные IDs сохранить; неактивные поля не передавать. Общий путь API/JSON, complete/incomplete/invalid exit 0/3/2, GUI ошибки и предупреждения; старые режимы/JSON без изменений.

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

Round A/B: GUI IDs 1026 (количество 2–101), 1027 (rtol), обеспечить точный полный JSON на >64 KiB либо явную ошибку отображения; статусы ok/unreached и incomplete сохраняются. Режимы не смешиваются; GUI и CLI показывают одинаковые контрольные точки.

Round C+D: сериализация точки trajectory и diagnostics строго по схеме в overview; порядок species и статус `unreached` сохраняется, при incomplete на τ=0 точка j=0 уже ok.
