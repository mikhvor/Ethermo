# Task: 04-test-writer

**Assignee:** test-writer  
**Status:** TODO  
**Depends on:** 03-dev-app  
**Plan:** `agent-plans/2026-12-02-astra-interface/`

## Scope и ownership

tests/**. Не откатывать чужие изменения; shared файлы редактировать последовательно после указанной зависимости. Продуктовые коммиты делает исполнитель, плановые артефакты — Plan Executor.

## Cross-Agent Context

| shared_files | owner | non-owner whitelist |
|---|---|---|
| src/command.* | 01 then 02 sequentially | read-only until owner completes |
| CMakeLists.txt | 01 then 02 then 03 sequentially | read-only until owner completes |
| tests/gui_tests.cpp, tests/catalog_gui.inc, tests/tx_grid_gui.inc | 03 then 04 sequentially | read-only until owner completes |
| remaining tests/** | 04-test-writer | read-only |
| README.md, docs/user/**, CHANGELOG.md | 05-docs | read-only |

## Requirements

Добавить численные тесты конверсии kg и единиц, parser full consume, негативные директивы и выходы, серии и partial ошибки, старый JSON, отчёт против единственного typed результата; GUI E2E новый вид и все прежние режимы, Unicode файлы, сохранение, кнопки, отсутствие неподдерживаемых расчётов, клавиатура и large output. Сохранить meaningful существующее покрытие; собрать visual evidence success/error/empty/disabled/narrow/typical/wide и сопоставить с ASTRA, другой DPI явно обозначить.

Все измеримые контракты `00-overview.md` обязательны. Безусловно сохранять неподдерживаемые/ошибочные состояния, физические допущения, ограничения и provenance.

## Verification

- `cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd` — exit 0.
- Проверить конкретные end-user сценарии своей задачи и критерии overview; приложить exact commands и exit codes.
- `git diff --check`; проверить свой diff и зависимости.

## ⛔ SELF-CHECK

Следовать `$dev-rounds-loop`: Pre-Brief → реализация → проверки → Self-Check Report. Указать файлы, команды/exit, наблюдаемый результат, ограничения, confidence ≥7/10, commit hash; коммитить только собственные файлы, без артефактов плана и без bypass hooks. При обнаружении product bug вернуть FOUND_BUG.
