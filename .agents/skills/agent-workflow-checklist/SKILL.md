---
name: agent-workflow-checklist
description: v3 checklist rules for plan execution. Use when starting work, updating progress, and closing tasks. Includes И-gates (executable enforcement gates).
---

# Agent Workflow Checklist (v3)

Используй этот skill, чтобы держать plan-артефакты консистентными и применять И-gates (исполняемые гейты).

## Sources of Truth

- `state.json` — статусы, гейты, метрики (machine-readable source-of-truth)
- `00-checklist.md` — чеки и one-line вердикты гейтов
- `log.md` — хронология событий и lessons learned

`00-overview.md` — human-readable, НЕ source-of-truth.

## Required Updates by Lifecycle

Кто что пишет: assignee отмечает чеки своей секции `00-checklist.md` и коммитит свою работу. `state.json`, строки статуса и `log.md` меняет Plan Executor командами `node scripts/mc-plan.mjs` (`$plan-artifacts-updater`): команда обновляет три файла вместе и отклоняет переход, который не пройдёт хук.

### Перед стартом работы

1. Plan Executor: `task-start` — статус `in_progress`, `base_commit`, запись в `log.md`.
2. Assignee: отметка старта в своей секции `00-checklist.md`.

### Во время работы

Assignee после каждого завершённого шага обновляет task/check item в своей секции `00-checklist.md`. Отклонения от плана он называет в Self-Check Report («Известные ограничения»); в `log.md` их переносит Plan Executor.

### После завершения задачи

Plan Executor, по порядку:

1. `task-evidence` — Self-Check Report assignee (при `execution_mode = "subagent_required"` — Subagent execution evidence).
2. `task-review` — вердикт Task Review, если `state.json.agents[].task_review.required = true`.
3. `verify-task` — per-agent verification по всем коммитам задачи от `task-start`. Коммиты делает assignee; в `state.json.agents[].commits` их записывает `task-complete`.
4. `task-complete` — статус `done` (hook блокирует `done` без Task Review `pass` и verification `pass`).

**Блокировка без коммита:** задача НЕ может перейти в `done`, если `state.json.agents[].commits` пуст. `verify-task` и `task-complete` отклоняют задачу, у которой после `task-start` нет коммитов вне каталога плана.

**Блокировка без Task Review:** для задач с `state.json.agents[].task_review.required = true` задача НЕ может перейти в `done`, если `task_review.summary` пустой, `task_review.verdict != "pass"`, или `open_blocker_count|open_high_count` не равны `0`.

**Блокировка без Subagent evidence:** для `execution_mode = "subagent_required"` задача НЕ может перейти в `done`, если `agents[].execution_evidence.status != "completed"` или `summary` пустой. Task Review также требует `agents[].task_review.subagent_evidence.status = "completed"` и непустой `summary`.

**Self-Check evidence:** финальный ответ исполнителя содержит `## ✅ Self-Check Report` по `$dev-rounds-loop` (Pre-Brief, коды выхода Validation).

**E2E environment readiness (для E2E-задач):** перед написанием тестов проверь:

```bash
curl -sf  || echo "ENVIRONMENT_NOT_READY"
```

Если `ENVIRONMENT_NOT_READY` — зафиксируй `SKIP — env not ready: <причина>` в `log.md` и НЕ пиши тесты вслепую.

**Test exit requirement:** задачи с тестами требуют `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` exit 0 (или `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` exit 0) или явного `SKIP — env not ready, <причина>`. «Тесты написаны» ≠ «тесты прошли».

---

## И-gates (исполняемые enforcement gates)

Часть И-гейтов исполняют хуки зарегистрированного рантайма и git-хук `pre-commit`. Для согласованного перехода используй `mc-plan` и явный валидатор, особенно после записи через shell.

| Гейт | Enforcement |
|---|---|
| И0 (execution_mode + evidence), И7 (лимит задач), И11 (checklist↔state sync) | **hook** `validate-plan-artifacts` после поддерживаемого инструмента записи; при коммите — git-хук `pre-commit` |
| И1 (debug instrumentation), И13 (stale VG при close), branch-check, секрет-скан, ручной бамп root (И15) | git-хук `pre-commit` на каждом коммите |
| И15 (release finalization merge/tag guards), git safety, запрет обхода git-хука, коммит без подключённого git-хука (ask) | **hook** `git-guard` перед поддерживаемым shell-вызовом |
| Subagent evidence аудит | **hook** `subagent-audit` (`.subagent-audit.jsonl`) |
| И2, И2.1, И2.2, И3, И4, И4.1, И13.1, И14 | агент (описаны ниже) |

Ручная проверка hook-валидируемых гейтов: `node .mission-control/hooks/validate-plan-artifacts.mjs --check <plan-dir>`.

### И0 — Execution Mode + Evidence Gate (hook-enforced)

Валидируется хуком `validate-plan-artifacts` при каждой правке `state.json`: `execution_mode` из словаря, для claim `done|pass` соответствующий evidence block — `completed` с непустым `summary`, completed evidence подтверждён завершённым запуском в `.subagent-audit.jsonl` (для планов `schema_rev: 2`: журнал обязателен, запуск с ошибкой не считается, запуск известной роли подтверждает evidence только этой роли). Для lifecycle steps, которые ещё не должны быть завершены, `status = "pending"` допустим.

Тем же хуком (кроме `execution_mode = "legacy_exempt"`):

- `agents[].status = "done"` требует `task_review.verdict = "pass"` без открытых `BLOCKER`/`HIGH` (при `task_review.required = true`) и `verification.status = "pass"`. Поэтому результат Task Review и per-agent verification записывается **до или вместе** со статусом `done`, а не после.
- `status = "in_progress" | "closed"` при `subagent_required` требует `completed` evidence у каждого раунда из `state.json.rounds` (или approved fallback) — план с пропущенным раундом критики не стартует.

### И1 — Debug Instrumentation Pre-Commit Gate (hook-enforced)

Git-хук `pre-commit` блокирует `git commit`, если staged diff добавляет `console.*` / `debugger` / `// DEBUG` вне allowlist-путей (`hooks.debug_output_allowlist` в `.install-config.yml`). Если commit заблокирован — убери отладочный вывод; не пытайся обойти хук переформулировкой команды.

### И2 — Full Domain E2E Suite Rule

**На Verification Gate прогоняй ПОЛНЫЙ domain E2E suite — никогда не subset.**

```bash
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error
```

**Классификация падений:**

- **Regression:** тест, ранее проходивший, теперь падает → BLOCKER, блокирует VG PASS
- **Pre-existing failure:** тест уже падал до этого плана → задокументируй в `log.md` как `[Pre-existing: <test name>]`, не блокирует VG, если не связано со scope плана

**Никогда не подменять:** запуск subset (например, только `--grep smoke`) не удовлетворяет требованию VG E2E. Если полный suite не запускается (env not ready), запиши `SKIP — env not ready: <причина>` в `log.md` и в VG verdict.

Focused smoke / `--grep @smoke` допустимы только как **Integration Smoke** между agent tasks. Это ранний сигнал и НЕ evidence для VG PASS.

### И2.1 — Root Static Gate

На Verification Gate package-local checks недостаточно: нужен root-level статический прогон по project profile.

```bash
echo "N/A — commands.typecheck не задан в .install-config.yml"
echo "N/A — commands.lint не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
```

Все команды должны завершиться exit 0 или VG получает `FAIL|INCOMPLETE`.

### И2.2 — Ненастроенные команды (N/A)

Если команда в `.install-config.yml` пуста, installer рендерит её как
`echo "N/A — commands.<key> не задан в .install-config.yml"` (exit 0). Это не
блокер и не флаг: система готова к работе сразу после установки.

**Правило:**

1. В отчёте гейта такая проверка записывается как `N/A (not configured)`, а не
   как `PASS` и не как `FAIL`. Не выдавай N/A за пройденную проверку.
2. Если план **добавил** в репозиторий реальную команду (скрипт `test`, `lint`,
   `build` и т.п.), он обязан прописать её в `.install-config.yml` и
   перерендерить систему: `node <mission-control>/scripts/install.mjs --target . --upgrade`.
   Невыполнение — MEDIUM-finding «config drift» на Task Review / VG (не блокер).
3. Первый план greenfield-проекта по умолчанию — скелет по
   `docs/ai-system/bootstrap-stage0.md`; он и заполняет `commands.*`.

**Проверка drift (для Task Review / QA):**

```bash
# команды, которые есть в репо, но не в конфиге — кандидаты в .install-config.yml
rg -n '"(test|lint|typecheck|build)"\s*:' package.json 2>/dev/null || true
rg -n '^\s*(typecheck|lint|build|test_unit):\s*("")?\s*$' .install-config.yml || true
```

**Анти-рационализация:** «N/A — значит проверено» — неверно. N/A означает, что
проверки не было; это честно фиксируется в отчёте и не блокирует план.

### И3 — Plan Closure Lessons Learned Checklist

Перед закрытием любого плана (помечая статус = `closed`):

- [ ] Секция Lessons Learned добавлена в `log.md` с минимум одной записью на каждое значимое падение или неожиданное открытие
- [ ] Любой урок rated HIGH или CRITICAL перенесён в `docs/lessons-learned.md`

**HIGH/CRITICAL критерии:**

- **CRITICAL:** паттерн, вызвавший падение тестов, потерю данных или security issue
- **HIGH:** паттерн, вызвавший >1 fix cycle или >4 часов незапланированной работы
- **MEDIUM и ниже:** записываются в `log.md` только, transfer не требуется

### И4 — Pre-E2E Stale Dist Gate

**Перед запуском E2E тестов пересобери все пакеты, затронутые этим планом:**

```bash
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
```

**Правило:** E2E против stale `dist/` (или эквивалента сборки) даёт false results. Rebuild обязателен, когда изменены сборочные модули.

### И4.1 — Docker Runtime Consistency Gate

Применяется только если `state.json.flags.has_docker_runtime_gate = true`.

- [ ] Определены затронутые Dockerfile/compose/runtime folders.
- [ ] `docker compose config` или эквивалентный config-check exit 0.
- [ ] Dockerfile/compose обновлены минимально и не используют floating `latest` для production images.
- [ ] Тестовая стадия образа собрана из чистого дерева (`git archive HEAD`), если план добавил тесты, читающие файлы вне каталогов приложения (`$verification-before-completion` § Скрытые входы тестов).
- [ ] Результат записан: `mc-plan gate <plan> docker_runtime --status pass|fail --summary-file <f>`.

### И7 — Plan Size Limit (hook-enforced)

**Лимит:** базовых задач в `state.json.agents[]` — не больше `limits.max_tasks_per_plan` (сейчас 8); иначе план ДОЛЖЕН быть разбит на отдельные планы (fix cycles `C<N>-NN-*` не считаются). Исключение одно — `state.json.task_budget`: бюджет среза из handoff proposal (`mc-plan task-budget`, не выше 16, с причиной и источником). Валидируется хуком `validate-plan-artifacts` при правке `state.json` и git-хуком `pre-commit`; текущие значения — `node scripts/mc-plan.mjs status <plan>`, строка `tasks: N/M`.

**Обоснование:** лимит по умолчанию ≈ 2 рабочих дня скоординированной параллельной работы; сверх — координационный overhead перевешивает. Бюджет среза — для случая, когда задач много, но они несложные и лежат в разных зонах: координации мало, а дробление на планы дороже. **Подход к разбиению:** группируй связанных агентов по domain boundary; планы могут зависеть друг от друга через `depends_on`.

### И8 — упразднён

Self-review большого diff перед коммитом снят вместе с самокритикой исполнителя (`$dev-rounds-loop`): diff каждой задачи проверяет независимый `task-reviewer`, а хук `validate-plan-artifacts` не даёт поставить `done` без `task_review.verdict = "pass"` (И0). Номер не переиспользуется.

### И11 — `00-checklist.md` ↔ `state.json` Sync Check (hook-enforced)

**Правило:** строка `**Статус:** <value>` в `00-checklist.md` совпадает со `state.json.status` (underscore-форма, например `in_progress`). Валидируется хуком `validate-plan-artifacts` при правке любого из двух файлов; при рассинхроне сначала восстанови согласованность и проверь артефакты.

### И13 — VG Commit Tracking + Re-verification Trigger (hook-enforced)

Когда Verification Gate проходит, запиши в `state.json.gates.verification` commit hash и дату — без них закрытие плана заблокировано.

Git-хук `pre-commit` блокирует коммит закрытия плана (переход `status` в `closed`), если `gates.verification.commit` не является коммитом репозитория или после `gates.verification.commit` изменялись product-файлы (вне папки плана). Если И13 сработал:

1. Поставь `gates.verification.status = "incomplete"` и `gates.review.status = "pending"` — старый Review Gate не покрывает новый diff.
2. Не закрывай план до fresh Verification Gate PASS и нового Review Gate PASS.

См. также: `$verification-before-completion` для требования fresh evidence.

### И13.1 — Release-артефакты не инвалидируют VG (`versioning.mode = release-train`)

Коммиты `release prepare`/`release finalize` (version-файлы, манифест `docs/releases/v*.json`, changelog) идут **после** `plan: close` и не являются product-diff — они не должны триггерить И13 повторно. Механически это не требует отдельной проверки: `release prepare` выполняется уже после Verification/Review Gate PASS и `plan: close`, а `git-guard` (§8) уже не пропускает merge плана до `release_finalization.status = pass`, так что стейл-VG на этом этапе не возникает.

### И14 — Closure Merge Gate (optional)

Generic framework не требует squash/tag merge по умолчанию. Если команда проекта включает `gates.closure`, merge/tag выполняются только после явного approval пользователя; `deferred` допустим с reason в `state.json.gates.closure.notes`.

### И15 — Release Finalization Gate (только `versioning.mode = release-train`, hook-enforced)

`gates.release_finalization` обязателен для merge плана в base branch: `not_applicable` для `mode != release-train`, иначе `pending → pass` только через `release finalize` пользователя в TTY. `git-guard` (§8) деньет `git merge <plan-branch>`, если `gates.release_finalization.status` не `pass`/`not_applicable`, деньет `git tag v*` из агента и деньет ручной бамп root version-файла вне `release prepare`. См. `$release-lifecycle`.

---

## Структура чеклиста (v3)

`00-checklist.md` должен содержать:

1. `Requirements (Delta)` с ADDED/MODIFIED/REMOVED (для behavioral)
2. General verification checks
3. Functional checks by agent
4. Task Review evidence by agent
5. Integration Gates (если есть cross-boundary smoke)
6. E2E scenarios
7. Test Coverage Notes / Test Writer Results (если применимо)
8. `Verification Gate` one-line вердикт
9. `Review Gate` one-line вердикт
10. `Proposal Archive Gate` one-line verdict (если есть source proposal)
11. `Spec Merge Gate` one-line вердикт (для behavioral)
12. `Release Finalization Gate` one-line вердикт (для `versioning.mode = release-train`)

НЕ добавляй aggregate status таблицы, дублирующие `state.json`.

## Gate Handling

- Verification Gate status выставляется в `state.json.gates.verification`.
- Review Gate status выставляется в `state.json.gates.review`.
- Proposal Archive Gate status выставляется в `state.json.gates.proposal_archive`.
- Spec Merge Gate status выставляется в `state.json.gates.spec_merge`.
- Release Finalization Gate status выставляется в `state.json.gates.release_finalization` (только `versioning.mode = release-train`).

Для каждого update гейта:

1. Обнови `state.json` gate status и date.
2. Обнови one-line вердикт в `00-checklist.md`.
3. Добавь событие в `log.md`.

Readonly QA/Review Subagents не закрывают gate сами: Plan Executor записывает structured result в artifacts после проверки `subagent_evidence`.

## Gate Invalidation

Affected gates должны быть invalidated перед fix-cycle execution:

- Verification Gate `FAIL|INCOMPLETE` → `gates.verification.status = "incomplete"`, `gates.review.status = "pending"`.
- Review Gate `FAIL|INCOMPLETE` → `gates.review.status = "fail|incomplete"`; если fix меняет product code/behavior, также `gates.verification.status = "incomplete"`.
- Любой relevant commit после `gates.verification.commit` → И13 требует fresh VG и Review Gate.

## Fail-fast Rule

Если per-agent verification падает:

- Останови переход к следующему агенту
- Сохрани gate как failed/pending в `state.json`
- Plan Executor вызывает Orchestrator Subagent для fix cycle, если failure actionable
- Не продолжай до `status=created` и появления `C<N>-NN-*` entries в `state.json.agents[]`

## Naming Rules

- Agent tasks: `NN-<agent>.md` (например, `01-dev-server.md`, `02-dev-engine.md`)
- Fix cycle tasks: `C<N>-NN-<agent>.md`

## Uncommitted Files (hook-enforced, ЗАПРЕЩЕНО очищать самостоятельно)

**Правило:** незакоммиченные файлы — всегда вопрос к пользователю. Команды «очистки» (`git stash`, `git reset --hard`, `git clean`, `git rm -r/-f`, `git checkout -- .`) механически блокируются хуком `git-guard`; `git push` требует подтверждения пользователя.

**Действие при `git status --porcelain` не пустом:** остановись, перечисли файлы пользователю, спроси решение (закоммитить / отменить вручную / другое) и не продолжай close/merge/checkout до ответа.

## Forbidden Legacy Patterns

- YAML frontmatter как status source-of-truth
- `notes.md` для отслеживания прогресса
- `verification.md` как обязательный execution-артефакт
- `agent-plans/<plan>/verification/` для новых планов
