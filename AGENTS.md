<!-- mission-control:codex:start -->
## Mission Control в Codex

- Обычные локальные задачи выполняй по запросу. Для proposal, Stage 0, нового или существующего плана и его гейтов выбери этап через `$mission-control`. Для полного прохода от proposal до локальной интеграции используй `$proposal-pipeline`.
- Для задач плана держи в согласии `state.json`, `00-checklist.md` и `log.md` командами `node scripts/mc-plan.mjs`. Перед сменой этапа сверяй статус, фактические проверки и коды выхода.
- Для независимой роли запускай именованного субагента по `$subagent-gate` и дождись его отчёта. Записывай evidence после завершения и появления аудита. Задания на ревью ограничивай чтением и текстовым отчётом.
- Для вердиктов, гипотез и заявлений о готовности применяй [Confidence Protocol](docs/ai-system/codex/rules/confidence-protocol.md). Для коммитов артефактов плана применяй [plan-files-commits](docs/ai-system/codex/rules/plan-files-commits.md). Для задачи разработчика или рефакторинга смотри `$dev-rounds-loop` или `$refactoring-gates`.
- Используй команды проекта из `docs/ai-system/project-profile.md` и синтаксис текущей оболочки. В Windows с PowerShell вызывай `curl.exe`, если нужен cURL, и проверяй коды нативных команд через `$LASTEXITCODE`. Если кириллица в выводе искажена, задай `[Console]::OutputEncoding = [Text.UTF8Encoding]::new($false)` перед чтением файлов в том же вызове.
- Настройки разрешений, инструменты и возможности наследуются от текущей сессии Codex. Если действие требует участия пользователя, сохрани следующий шаг в плане и запроси решение через доступный интерфейс.
<!-- mission-control:codex:end -->
