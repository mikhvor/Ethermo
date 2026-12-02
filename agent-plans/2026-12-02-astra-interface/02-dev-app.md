# Task: 02-dev-app

**Assignee:** dev-app  
**Status:** TODO  
**Depends on:** 01-dev-app  
**Plan:** `agent-plans/2026-12-02-astra-interface/`

## Scope и ownership

src/dos_* и src/command.*, src/cli.cpp, CMakeLists.txt. Не откатывать чужие изменения; shared файлы редактировать последовательно после указанной зависимости. Продуктовые коммиты делает исполнитель, плановые артефакты — Plan Executor.

## Cross-Agent Context

| shared_files | owner | non-owner whitelist |
|---|---|---|
| src/command.* | 01 then 02 sequentially | read-only until owner completes |
| CMakeLists.txt | 01 then 02 then 03 sequentially | read-only until owner completes |
| tests/gui_tests.cpp, tests/catalog_gui.inc, tests/tx_grid_gui.inc | 03 then 04 sequentially | read-only until owner completes |
| remaining tests/** | 04-test-writer | read-only |
| README.md, docs/user/**, CHANGELOG.md | 05-docs | read-only |

## Requirements

Реализовать строгий DOS parser и человеческий renderer согласно overview: явный Noion, единицы, масса и значения, позиции ошибок, серии, status, CP866/UTF-8; сравнимые с API данные и предупреждения; запрет неподдерживаемого. Добавить документированный opt-in CLI, не менять обычный JSON/stdout/stderr/exit. Один вызов solve на точку, использовать bridge 01. Тестовый seam контроля formatter/parser. Передать GUI и тестам заголовки/API.

Все измеримые контракты `00-overview.md` обязательны. Безусловно сохранять неподдерживаемые/ошибочные состояния, физические допущения, ограничения и provenance.

## Verification

- `cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd` — exit 0.
- Проверить конкретные end-user сценарии своей задачи и критерии overview; приложить exact commands и exit codes.
- `git diff --check`; проверить свой diff и зависимости.

## ⛔ SELF-CHECK

Следовать `$dev-rounds-loop`: Pre-Brief → реализация → проверки → Self-Check Report. Указать файлы, команды/exit, наблюдаемый результат, ограничения, confidence ≥7/10, commit hash; коммитить только собственные файлы, без артефактов плана и без bypass hooks. При обнаружении product bug вернуть FOUND_BUG.

Владение: 02 реализует общий parser CHON-формул с дробными индексами и массовый/энергетический ввод по формулам overview; 03 использует его для вкладки топливной пары. Нельзя полагаться на фиксированный material catalog как parser произвольных формул.
