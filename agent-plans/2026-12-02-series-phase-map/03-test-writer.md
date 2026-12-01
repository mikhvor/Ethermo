# Task: 03-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 01-dev-app, 02-dev-app
**Plan:** `agent-plans/2026-12-02-series-phase-map/`

## Goal and Scope

Ownership: tests/**. Автотесты всех осей TP-T/TP-p/HP-p: каждый успешный и ошибочный узел против одиночного, N=1/границы/предел, некорректные точки/форматы, частичный и полный отказ, GUI/CLI. Карта CH4/O2 с Cantera значениями и допусками overview, нулевой элемент и excluded_zero_balance, x=0/1, threshold=0 и положительный, неверные вектора, графит, стабильные фазы и статусы, KKT и баланс. HP по p при фиксированной H, графит в кандидате даёт ожидаемый отказ; сохранение provenance и user table warnings. Исправить RG-003: структуру и все важные поля TP JSON сравнивать численно с задокументированными abs+rel допусками, не побайтово на 17 цифр; ошибки и schema проверять строго. Полный suite под Windows и второй компилятор если доступен, иначе отметить неподтверждённость.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/equilibrium.cpp`, `src/hp.cpp`, `src/material.cpp`, `src/command.cpp`, `src/gui.cpp`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/gui_tests.cpp`, `tests/c1_baseline.inc`, `docs/specs/tp-equilibrium/spec.md`. Сохранить единичные TP/HP API и JSON.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/thermo.hpp, src/series.*, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 фиксирует типизированные запросы/результаты; 02 владеет serialization и метаданными; если нужен пересмотр чужих файлов, Plan Executor назначает fix cycle. 03 проверяет продуктовый API и сквозные интерфейсы, не меняет src.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: выполнить полные воспроизводимые примеры и допуски из раздела уточнений overview: 199/200/201 K H2, 250/300/350 K CH4/H2/C(gr), полный отказ 190–199 K, HP 101325–110000 Pa, карту Cantera, x=0/1 и threshold 0.1. Проверять gas_total_mol как сумму газовых видов, root request/provenance при failed, Unicode JSON escape, N=1/256, overflow и несовместимые флаги. GUI — оба новых режима, переключение на единичный и очистка после глобальной ошибки; HP графит — все point error, exit 3. RG-003 структурно с формулой численного допуска и отдельной проверкой баланса/KKT из overview.

Round C+D: проверить element_moles каждой точки карты, включая error, и отсутствие общего element_moles у переменной смеси; failed HP для user_direct и user_table_unverified содержит root warning о совместимости с NASA даже без единого успешного solve, а массовая смесь сохраняет дополнительные warnings.

## Согласованная зависимость C1

После трёх попыток Task Review создан C1-01 для обязательного сравнения ошибок каждой точки серии и отдельного процесса CLI. C1 владеет tests/** последовательно, без параллельной правки 03. При повторном Review и verification 03 проверять весь диапазон от её task-start, включая исходные тестовые commits и C1 commit; не скрывать вклад C1 через выбор единственного SHA и указывать авторство по факту.
