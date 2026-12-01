# Task: 05-docs

**Assignee:** docs
**Status:** TODO
**Depends on:** 04-test-writer
**Plan:** `agent-plans/2026-12-02-gas-transport/`

## Goal and Scope

Ownership: README.md, docs/user/**. Документировать интерфейс, конкретные записи и отдельные диапазоны, исходные ссылки NASA, ревизию, SHA и лицензию, единицы, доли газа и конденсат, независимые статусы, строгий/оценочный режим и условия отказов; λ_frozen не реакционная, диффузия отсутствует, плотный/околокритический газ и плазма не валидированы. NASA/NIST и бинарный эталон маркировать сравнениями моделей, не экспериментом; верифицированный независимый бинарный эксперимент отсутствует. Транспорт на сериях/картах, непрерывные диаграммы и исследовательская условная релаксация остаются roadmap, условное время не физические секунды.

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
