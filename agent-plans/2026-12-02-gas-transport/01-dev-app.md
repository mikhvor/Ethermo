# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-02-gas-transport/`

## Goal and Scope

Ownership: data/transport*, data/PROVENANCE.md, .gitattributes, src/transport_data.*. Проверить NASA trans.inp указанной ревизии и SHA-256 из overview, права/NOTICE, корректно разобрать фиксированные поля включая E 00 и соседние отрицательные значения; выделить достоверные записи каждого из перечисленных 17 видов и все необходимые присутствующие пары, при отсутствии записи честно отметить. Сохранять отдельные V/C интервалы, единицы и исходные references по каждой записи и паре, источник и лицензию, молекулярные массы; source subset и воспроизводимый экстрактор с проверкой SHA. Не менять thermo NASA данные. Предоставить типизированный read-only API данных для 02, данные диапазона/отсутствия различимы.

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

Хранить исходный закреплённый файл `data/transport-trans.inp` для офлайновых тестов; проверка SHA перед каждым reproducible extraction. Не зависеть от сети при обычной сборке или тестировании.

Round A/B: данные и офлайновый экстрактор проверяются до 02; предоставить injectable immutable набор с тестовыми записями без изменения production. Standalone compile: вызвать `VsDevCmd.bat -arch=x64` из VS Build Tools и `cl /nologo /std:c++17 /EHsc /W4 /c src\transport_data.cpp /Fobuild\transport_data_review.obj`, проверить exit; отдельно запустить проверку хэша и экстракции закреплённого файла.

Round C+D: добавить или расширить .gitattributes правилом `/data/transport-trans.inp -text`, не меняя существующие правила. Проверить `git check-attr text -- data/transport-trans.inp`, SHA сырых байтов и воспроизведение файла после checkout/архива; использовать закреплённый upstream SHA без нормализации строк.
