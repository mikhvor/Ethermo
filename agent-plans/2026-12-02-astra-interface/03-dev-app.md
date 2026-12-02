# Task: 03-dev-app

**Assignee:** dev-app  
**Status:** TODO  
**Depends on:** 02-dev-app  
**Plan:** `agent-plans/2026-12-02-astra-interface/`

## Scope и ownership

src/gui.cpp, src/grid_view.hpp, CMakeLists.txt, tests/gui_tests.cpp, tests/catalog_gui.inc, tests/tx_grid_gui.inc. Не откатывать чужие изменения; shared файлы редактировать последовательно после указанной зависимости. Продуктовые коммиты делает исполнитель, плановые артефакты — Plan Executor.

## Cross-Agent Context

| shared_files | owner | non-owner whitelist |
|---|---|---|
| src/command.* | 01 then 02 sequentially | read-only until owner completes |
| CMakeLists.txt | 01 then 02 then 03 sequentially | read-only until owner completes |
| tests/gui_tests.cpp, tests/catalog_gui.inc, tests/tx_grid_gui.inc | 03 then 04 sequentially | read-only until owner completes |
| remaining tests/** | 04-test-writer | read-only |
| README.md, docs/user/**, CHANGELOG.md | 05-docs | read-only |

## Requirements

Переделать Win32 GUI по описанным двум вкладкам ASTRA с компактной формой и большим DOS-отчётом, формулой/двумя условиями и DOS-редактором; загрузка/сохранение и активные supported TP/HP. Дополнительная страница сохраняет все старые рабочие режимы, предупреждения, исходный JSON и экспорт карты. Явно отключить неподдерживаемые сопло/ионы/растворы, валидировать поля; не притворяться что рассчитываются. Клавиатура, resize/scroll, UTF-8/CP866, правильная локализация и неполные точки. Зафиксировать видимые состояния и screenshot evidence.

Все измеримые контракты `00-overview.md` обязательны. Безусловно сохранять неподдерживаемые/ошибочные состояния, физические допущения, ограничения и provenance.

## Verification

- `cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd` — exit 0.
- Проверить конкретные end-user сценарии своей задачи и критерии overview; приложить exact commands и exit codes.
- `git diff --check`; проверить свой diff и зависимости.

## ⛔ SELF-CHECK

Следовать `$dev-rounds-loop`: Pre-Brief → реализация → проверки → Self-Check Report. Указать файлы, команды/exit, наблюдаемый результат, ограничения, confidence ≥7/10, commit hash; коммитить только собственные файлы, без артефактов плана и без bypass hooks. При обнаружении product bug вернуть FOUND_BUG.

## Миграция GUI-тестов

До per-task gate перенести существующие tests/gui_tests.cpp, catalog_gui.inc, tx_grid_gui.inc на новые контролы и DOS-представление, сохранив все прежние проверяемые сценарии. Эти файлы временно принадлежат 03; 04 добавляет независимые сценарии после её коммита. Полный tools\test.cmd обязателен до Task Review 03.
