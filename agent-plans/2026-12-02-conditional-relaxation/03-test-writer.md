# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 02-dev-app
**Plan:** `agent-plans/2026-12-02-conditional-relaxation/`

## Goal and Scope

Ownership: tests/**. Автотесты independent SciPy эталонов H2/H τ=.1,1,2 из overview, синтетический seam, все принятые точки G/балансы/положительность, сходимость при ужесточении, разные k и k×c/τ/c, малые k, перестановка; rank(A)=N и зависимые строки, плохо обусловленный rank и явная диагностика без регуляризации. Неверные n/k, конденсат/ион, отсутствие данных, τ=0, overflow/underflow, max attempts/min step и выдача incomplete. CLI/GUI для NASA вида, общие структуры/единицы/предупреждения, конфликты и старые тесты, контроль τ не выдавать за секунды. Второй компилятор при наличии, иначе NOT VERIFIED.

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

Round A/B: выполнить все конкретные допуски и эталоны, диапазоны scale, rank и underflow из overview, три отдельных SciPy запроса до τ=.1,1,2 и тест сходимости. Проверить каждую принятую точку через observer, контрольные точки N=2 и 101, строго возрастающие координаты при τ>0, incomplete с последней внутренней и unreached, τ=0 с вырожденной D; непосредственные отклонения стадий и лимит, малые k, нормирование D без изменения исходной динамики. Проверить JSON >64 KiB в Windows GUI и запрет тихого обрезания, CLI/GUI обычный NASA H2/H при T=2500 K, p=100000 Pa, τ=.1, k=1.

Round C+D: проверять строгие поля и типы всех объектов trajectory/diagnostics по overview, корректные null при τ=0 и до первого решения системы, полный порядок species, j=0 ok и отсутствие численных данных у unreached.
