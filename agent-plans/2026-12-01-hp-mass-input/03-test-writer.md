# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 01-dev-app, 02-dev-app
**Plan:** `agent-plans/2026-12-01-hp-mass-input/`

## Goal and Scope

Ownership: `tests/**`. Создать автоматические тесты ядра, CLI и GUI, включая существующие TP регрессии. Synthetic H2: NASA9 coeff[2]=3.5, остальные 0, 1 mol H2, H=26190.557247182704 J → 900 K; synthetic_g_rt не применять. Cantera 3.2.0 VCS с NASA9 rev 2f79a647e85737742fb08a127da00d1ea1d069da: H2=2 mol, O2=1 mol при 298.15 K, p=101325 Pa, H=-1.824075255979369e-5 J, candidates H2,O2,H,O,OH,H2O; ожидаем T=3074.5311798798216 K, допуск 0.1 K, H residual и KKT по overview. Сравнение алгоритмов на одной базе, не независимый эксперимент. Тестировать неизвестные/несовместимые данные, конденсированный фазовый скачок или контролируемую имитацию, отсутствие bracket, вне диапазона, предел итераций и несходимость, элементные балансы массового ввода топлива/70-30, все значения пользовательской таблицы, отсутствие N2O h, совместное/дублированное H и UI-предупреждения, равенство GUI/CLI.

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


Точные входы: synthetic H2=1 mol, p=100000 Pa, кандидаты H2, Tmin=500 K, Tmax=1200 K; Cantera H2/O2 пример Tmin=2500 K, Tmax=3500 K. Тестировать также корень на endpoint, отрицательный/обратный/пустой bracket, перерыв NASA и несогласованность на стыках, запрет конденсатов HP, управляемый TP fail и лимит, постоянное H(T) и скачок без корня. Проверить инвариантность масштаба при 1e-10, 1, 1e6 для synthetic и системы с Htarget≈0; остатки H/E и KKT. 1 kg O2 → −398300 J, 1 kg SINTIN → +980000 J; кислота 70/30 при аддитивности 1 kg → −1992950 J, предупреждения об отсчёте и теплоте смешения. Все строки user table, отсутствие N2O, null/negative/NaN/overflow mass, конфликты флагов, API TP aggregate и старый JSON, IDs 1001–1006 и новые IDs, совпадение CLI/GUI, предупреждения и сброс GUI после ошибки.

GUI E2E: переключить TP → HP → TP с заполненными неактивными полями; убедиться, что передаются только данные текущего режима, результат соответствует CLI и нет ошибки из-за скрытых флагов. Проверить совпадение CMake project version с корневым VERSION.

## Согласованная зависимость C1

Промежуточный red-test commit `5a05265` создан владельцем 03 и намеренно воспроизводит FAIL граничного HP-корня; это не завершение задачи и не PASS. Перед дальнейшей работой 03, C1-01 исправляет только `src/hp.cpp` и проходит собственный Task Review и verification. После этого 03 продолжает свои tests/** и коммитит их сам. Полный диапазон проверки 03 включает commit C1 по `src/hp.cpp` как согласованную межзадачную зависимость: при Task Review и verification явно назвать реальных авторов и проверить все коммиты диапазона, не использовать выбор одного SHA для сокрытия изменений.

Обязательные регрессии C1: оба endpoint, в том числе Htarget≈0 и масштабы 1e-10, 1, 1e6; настоящая ошибка отсутствующего bracket; плоское H(T) на краю и внутри и отказ от неоднозначного успеха. Task Review 03 проверяет исходный red-test commit, промежуточный source commit C1 и финальные tests/**, без приписывания source-коммита тестировщику.
