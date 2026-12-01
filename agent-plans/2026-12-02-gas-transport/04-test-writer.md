# Task: 04-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 03-dev-app
**Plan:** `agent-plans/2026-12-02-gas-transport/`

## Goal and Scope

Ownership: tests/**. Автотесты NASA fixed parser/SHA/reference единиц/интервалов и границ, чистый O2 и двойной H2/O2 эталоны overview, аналитический чистый предел, перестановка состава, нормировка и графит; нулевые и любые малые положительные компоненты; missing HNO3, V или C, отсутствие пары, табличная и выбранная NASA/Wilke, существующая пара вне диапазона без fallback. Тестировать отдельно статусы μ/λ и provenance, единицы и warning. Проверку итоговой документации выполняет VG после 05. Полный suite старых TP/HP/series, CLI и GUI opt-in/off, ошибки свойств с успешным равновесием, история массового ввода/предупреждения. Второй компилятор при наличии, иначе NOT VERIFIED.

## Context

`00-overview.md`, NASA RP‑1311 §5 и TM‑4647, закреплённый trans.inp, `src/thermo.hpp`, `src/command.cpp`, `src/gui.cpp`, `src/series.cpp`, `data/PROVENANCE.md`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/series_tests.cpp`, `tests/gui_tests.cpp`, `docs/specs/tp-equilibrium/spec.md`. Сохранить TP/HP/серии и их старые JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| data/transport*, data/PROVENANCE.md, .gitattributes, src/transport_data.* | 01-dev-app | read-only после коммита |
| src/transport.hpp, src/transport.cpp, CMakeLists.txt | 02-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 03-dev-app | read-only после коммита |
| tests/** | 04-test-writer | read-only |
| README.md, docs/user/** | 05-docs | read-only |

01 фиксирует типизированный API коэффициентов, 02 использует его и фиксирует transport API, 03 сериализует и формирует флаги, 04 проверяет. Исправление чужой зоны — через Plan Executor и отдельный fix cycle, не менять ownership молча.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 04 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: использовать injectable фикстуры и воспроизводимые E2E H2O и O2 300 K, HNO3 trace 1000 K и H2/O2 250 K по overview; проверки зависимости μ и λ от V/C и отсутствия пары, оценочной Wilke формулы и маркировки. Проверить JSON по полям и типам, null/status/reason/source, экранирование; границы и обе стороны интервалов, дубли, фазу C/C(gr), переполнение, одну точку расчёта равновесия и GUI при resize. Итоговый docs-check делает VG после 05, не 04.

Проверить численный synthetic Wilke эталон из overview (φ12/φ21, ψ12/ψ21, μmix/λfr, строгая маркировка); табличный эталон H2/O2 и оценочный — два различных случая и не эксперименты.

Round C+D: synthetic C-only чистый газ — μ unavailable и λ успешно равно индивидуальному C, при добавлении второго положительного газа μ и λ unavailable. Это проверка диагонали ψii=1 и применимости зависимостей без вымышленных production значений.

Round C+D: проверить каждое поле каждого `sources`, revision/SHA, отдельные V/C интервалы, сортировку пары, отсутствие фиктивного табличного источника для Wilke.

Round C+D: synthetic смесь, отсутствующая пара и C одного вида, обе V и массы доступны: estimate выдаёт μ c маркированным Wilke и λ unavailable; strict недоступен для обоих зависящих свойств.

Round C+D: проверить byte-preserving .gitattributes для исходного trans.inp и совпадение SHA рабочих/закоммиченных байтов после получения файла из Git; тесты установленного runtime не должны требовать Git.
