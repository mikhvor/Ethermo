---
name: dev-rounds-loop
description: Use when implementing code changes in a plan task — the executor contract Pre-Brief → Implement with targeted checks → Validation → Self-Check Report.
---

# Dev Contract: Pre-Brief → Implement → Self-Check

Контракт исполнителя задачи плана. С 1.16.0 заменяет цикл R1–R5 (реализация →
самокритика → рефакторинг → повторная самокритика → валидация): критику diff
ведёт независимый `task-reviewer` в отдельном контексте и (в `$proposal-pipeline`)
на другой модели — `Independent is better than Self-reviewed`. Самокритика
исполнителя дублировала его и не была независимым evidence.

Имя skill и правило `docs/ai-system/codex/rules/dev-rounds-required.md` сохранены для
совместимости установок.

## Inputs

- Задача `agent-plans/<plan>/NN-<agent>.md` (или явная постановка)
- Зона владения агента (agent profile и task file)
- Pre-flight выполнен: `$environment-prep-checker`, ветка и окружение в порядке

## Шаг 1. Pre-Brief (3–5 строк, до кода)

- **What changes:** сущности/модули/контракты, которые меняются.
- **Invariants:** что не должно измениться.
- **Impact:** API compatible vs breaking, data/runtime/security/downstream.
- **Concealment check:** не вводит ли решение паттерн сокрытия (`docs/ai-system/principles.md`: fallback на дефолт, безлимитный retry, проглоченная ошибка, слой без названной проблемы).
- **Verification plan:** happy path + 2–3 edge cases + End-User Observable Check.

Brief не заполняется без догадок — СТОП: прочитай код и reference implementation или задай вопрос.

## Шаг 2. Implement + targeted checks

- Малые порции (1 файл / 1 endpoint / 50–100 строк); после порции — тесты и сборка затронутого модуля.
- Для runtime-задач — `$runtime-verification` после порций.
- Новая проверка (тест, валидатор, guard) сопровождается отрицательным контролем: мутация собирается и роняет именно эту проверку (`$verification-before-completion` § Отрицательные контроли).
- Рефакторинг без смены поведения — `$refactoring-gates`, малые шаги.

## Шаг 3. Validation

Обязательные проверки своего модуля, свежий запуск в этой сессии, явные коды выхода:

- `echo "N/A — commands.lint не задан в .install-config.yml"`
- `echo "N/A — commands.typecheck не задан в .install-config.yml"`
- `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`
- `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`
- runtime evidence по `$runtime-verification` (curl, smoke, логи) — для задач с API/UI/integration.

Гоняй их в пределах своего модуля или пакета (фильтр пакета, путь, `--grep`): полный прогон по репозиторию один раз выполняет Plan Executor — `node scripts/mc-plan.mjs verify-task` после Task Review, — и дублировать его не нужно. Команда не умеет сужаться — запусти целиком.

`$verification-before-completion`: никаких completion claim без вывода команд этой сессии.

## Шаг 4. `## ✅ Self-Check Report`

Формат — секция `## ⛔ SELF-CHECK` task-файла (`agent-plans/_template_v3/01-agent.md.template`):
Pre-Brief, изменённые файлы, команды с кодами выхода, End-User Observable Check,
известные ограничения (что не сделано или не проверено) и уверенность завершения.

Без Self-Check Report Plan Executor не ставит `agents[].status = "done"`
(hook `selfcheck-guard` вернёт followup).

## `round_log` (deprecated)

`state.json.agents[].verification.round_log` больше не заполняется и не
блокирует `done`; поле остаётся в схеме (`string | null`) для старых планов.

## Что стало невидимым и где теперь видно

| Было | Где теперь |
|---|---|
| Таблица самокритики R2–R4 исполнителя | Findings независимого `task-reviewer` в `state.json.agents[].task_review` |
| `round_log` в `state.json` | Self-Check Report в ответе исполнителя + `task_review.summary` |
| «R5 exit-коды» | Шаг 3 Validation (таргетно по своему пакету) + полный прогон Plan Executor на Шаге 1.5 (`mc-plan verify-task`) |

## Links

- Pre-flight: `$environment-prep-checker`
- Runtime checks: `$runtime-verification`
- Evidence: `$verification-before-completion`
- Refactor discipline: `$refactoring-gates`, `$refactoring-diagnosis`
