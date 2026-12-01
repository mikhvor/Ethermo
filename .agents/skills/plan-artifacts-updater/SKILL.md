---
name: plan-artifacts-updater
description: Single playbook for updating state.json, 00-checklist.md, and log.md consistently in workflow v3 plans — through the scripts/mc-plan.mjs CLI.
---

# Plan Artifacts Updater

Используй этот skill всякий раз, когда меняется прогресс плана.

## Single Source of Truth

- Статусы и гейты: `state.json`
- Чек-айтемы и one-line вердикты гейтов: `00-checklist.md`
- Хронология событий и lessons: `log.md`

Не храни дублирующие status-таблицы в чеклист-файлах.

## Update Sequence

Переходы состояния плана выполняет CLI `node scripts/mc-plan.mjs` (1.19.0): одна команда обновляет `state.json`, строки статуса в `00-checklist.md` и `00-overview.md` и дописывает UTC-запись в `log.md` — либо выходит с кодом ≠ 0, ничего не записав. Переход проверяется той же библиотекой, что и хук `validate-plan-artifacts`.

- Не правь `state.json` через `jq … > tmp.json && mv`: ручная правка рассинхронизирует три файла и ломает JSON. Хук остаётся страховкой для любой правки в обход CLI.
- CLI не принимает решений: вердикт, summary и evidence ты передаёшь аргументами (`--summary-file` для многострочного текста).
- `--git-commit` после перехода делает `plan:`-коммит только файлов плана.
- Чекбоксы и one-line вердикты гейтов в `00-checklist.md` (кроме строки `**Статус:**`) отмечаешь ты.

Readonly gate Subagents (`qa-engineer`, `critique-reviewer`) возвращают structured verdict, но не пишут artifacts. В autonomous Plan Executor flow именно Plan Executor применяет их verdict через этот skill.

## Common Operations

`<plan>` — id плана или путь к его каталогу.

| Событие | Команда |
|---|---|
| Старт исполнения | `node scripts/mc-plan.mjs start-plan <plan> --git-commit` |
| Агент начал задачу | `node scripts/mc-plan.mjs task-start <plan> <task-id>` |
| Assignee вернул ответ с Self-Check Report | `node scripts/mc-plan.mjs task-evidence <plan> <task-id> --summary-file <f>` |
| Task Review вернул вердикт | `node scripts/mc-plan.mjs task-review <plan> <task-id> --verdict pass\|needs_fix\|blocked --blockers <N> --highs <N> --summary-file <f>` |
| Per-agent verification (после коммитов assignee и Task Review `pass`) | `node scripts/mc-plan.mjs verify-task <plan> <task-id>` |
| Задача завершена | `node scripts/mc-plan.mjs task-complete <plan> <task-id> --git-commit` (записывает все коммиты задачи; `--commit <hash>` — для задачи без `base_commit`, начатой до появления этого поля) |
| Verification Gate | `node scripts/mc-plan.mjs gate <plan> verification --status pass\|fail\|incomplete --confidence <X> --summary-file <f> --git-commit` |
| Review Gate | `node scripts/mc-plan.mjs gate <plan> review --status pass\|fail\|incomplete --confidence <X> --summary-file <f>` |
| Docker Runtime / Proposal Archive / Spec Merge (статус) | `node scripts/mc-plan.mjs gate <plan> docker_runtime\|proposal_archive\|spec_merge --status <status> --summary <text>` |
| Закрытие плана | `node scripts/mc-plan.mjs close <plan>` (затем коммит `plan: close <plan-id>` вместе с changelog и version-файлом) |
| Сводка | `node scripts/mc-plan.mjs status <plan>` |

Порядок по задаче — `task-start` (запоминает `base_commit`) → assignee работает и коммитит сам → `task-evidence` → `task-review` (до `pass`; исправления — новыми коммитами assignee) → `verify-task` → `task-complete`. CLI отклонит `task-complete` без Task Review `pass` и verification `pass`, `gate review --status pass` — без Verification Gate `pass`, `close` — без обоих гейтов. Вердикт гейта — всегда с `--summary` / `--summary-file` (кроме сброса в `pending`); PASS гейтов `verification`, `review`, `spec_merge` — с `--confidence` не ниже 7, иначе вердикт `incomplete`; PASS `verification` и `review` — только у плана в `in_progress` с завершёнными задачами; PASS `spec_merge` — только после `close`. `task-review` отклоняется, пока нет `task-evidence`, а `task-evidence` — если задача не в работе.

### Per-agent verification: профили `verify-task`

`verify-task` смотрит diff всех коммитов задачи — от `base_commit` до `HEAD`, без каталога плана (один коммит — `--commit <sha>`; так же работает задача без `base_commit`) — и выбирает профиль:

- **`package-local`** — изменён код: `typecheck`, `lint`, `test_unit`, `build` полностью. Это единственный полный прогон по задаче: исполнитель во время работы гоняет только таргетные тесты своего пакета.
- **`docs-only`** — изменена только документация (`verification.profiles.docs_only` в `.install-config.yml`): `lint` и проверка plan-артефактов; `typecheck`, `test_unit`, `build` откладываются до Verification Gate, где они обязательны. Перед этим команда ищет тесты, которые читают изменённые файлы (runbook с SQL, который парсит интеграционный тест): нашла — тесты запускаются сразу.

Команда печатает профиль, причину выбора, выполненные и отложенные проверки и записывает `agents[].verification` (`status`, `profile`, `checks`, `deferred`). Exit 1 — проверка упала, `verification.status = "fail"`: останови переход к следующему агенту. `--dry-run` показывает профиль и список проверок без запуска. Запускай только когда в рабочем дереве нет работающих агентов.

### Review findings

Review findings живут в `review.md`; gate status — в `state.json.gates.review`. При readonly Review Gate Plan Executor пишет оба на основе structured reviewer result. При `fail|incomplete` на Verification Gate не запускай Review Gate: передай structured failure handoff в `governor-orchestrator`.

### Spec Merge Gate

- Для **behavioral** планов:
  - Plan Executor НЕ мержит specs.
  - Architect мержит delta в `specs/<domain>/` и сверяет затронутые `docs/design-specs/**` с кодом после plan `closed` и Proposal Archive Gate, до Release Finalization Gate и branch merge.
  - `pending → pass` — только после Architect merge: `node scripts/mc-plan.mjs gate <plan> spec_merge --status pass --confidence <X> --summary "<spec-файлы>" --git-commit`.
  - `pending → fail` — код не соответствует Requirements Delta: `… gate <plan> spec_merge --status fail --confidence <X> --summary "<расхождения>" --git-commit`; дальше Orchestrator создаёт цикл с `--source spec_merge`, который возвращает план в `in_progress` и гейт в `pending`.
- Для **non-behavioral**: `not_applicable`.

### Release Finalization Gate (только `versioning.mode = release-train`)

`gates.release_finalization` (`status = "pass"`, `tag`, `manifest`), `gates.closure` и `release.finalizedAt` пишет сама команда `node scripts/release/cli.mjs finalize`, которую выполняет пользователь. Агент эти поля не пишет ни командой, ни вручную: после подтверждения пользователя перечитай `state.json` и убедись, что они на месте. Для `mode != release-train` остаётся `not_applicable` из шаблона.

### Fix Cycle creation

Fix-cycle artifacts создаёт только Orchestrator. Plan Executor может инициировать создание через Orchestrator Subagent, но не пишет `C<N>-NN-*` самостоятельно. После создания task-файлов цикла Orchestrator регистрирует его одной командой (`$fix-cycle-creation` Шаги 5–5.1):

```bash
node scripts/mc-plan.mjs fix-cycle <plan> --source <per_agent|task_review|verification|review|spec_merge|release_finalization> --task NN-<agent> [--task NN-<agent>=<assignee> …] [--chain] [--product-change] [--user-quote <подтверждение пользователя>]
```

Команда увеличивает `metrics.fix_cycle_count` (цикл сверх `limits.max_fix_cycles` — только с `--user-quote`), добавляет записи `agents[]`, сбрасывает гейты по `--source` и пишет запись в `log.md`.

### Раунды критики, флаги, пауза (Orchestrator)

| Событие | Команда |
|---|---|
| Раунд критики вернул вердикт | `node scripts/mc-plan.mjs round <plan> a\|b\|cd --summary-file <f>` |
| Бюджет задач среза из handoff proposal (`Task budget: <N>`) | `node scripts/mc-plan.mjs task-budget <plan> --max-tasks <N> --reason <text> --source <путь к proposal>` (только в `draft`, не выше `limits.max_task_budget`) |
| Флаг плана (Round A: `has_e2e`; Шаг 1: `is_behavioral`, `bumps_version`) | `node scripts/mc-plan.mjs flag <plan> <flag> true\|false` (только в `draft`) |
| Пауза / возобновление | `node scripts/mc-plan.mjs pause <plan> --reason <text>` / `resume <plan>` (`$plan-lifecycle-management`) |

## Validation

Команды `mc-plan` проверяют переход сами. Проверить план целиком (например, после `release finalize` или правки вручную):

```bash
node .mission-control/hooks/validate-plan-artifacts.mjs --check agent-plans/<plan>
```
**Expected:** exit 0.

## Guardrails

- Никогда не используй `00-overview.md` как status source-of-truth.
- Никогда не используй `notes.md`; используй `log.md`.
- Никогда не добавляй summary-таблицы, дублирующие state из `state.json`.
- Никогда не закрывай гейт без Уверенность ≥7/10 (см. `docs/ai-system/codex/rules/confidence-protocol.md`).
