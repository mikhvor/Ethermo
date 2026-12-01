---
name: release-lifecycle
description: Manage release-train versioning for monorepos — root version + independent target versions, release queue, and Git-native finalization (prepare → verify → finalize).
---

# Release Lifecycle (release-train)

Владелец процесса release-train — режима `versioning.mode: release-train`, альтернативного `semver-per-plan` (`docs/ai-system/release-model.md` — нормативная модель root/targets; этот skill — операционные шаги и роли).

**Активен только при `versioning.mode = release-train` в `.install-config.yml`.** Для `semver-per-plan` см. версионирование в `governor-orchestrator.md` § Создание плана, Шаг 4 и проверку версии при закрытии в git-хуке `pre-commit`. Режимы взаимоисключающи.

**CLI установлен всегда** (`scripts/release/`), независимо от режима. Переход на `release-train` — правка `.install-config.yml` + `install.mjs --upgrade` отдельным шагом **вне плана**. Если план обнаружил, что нужный режим/инструмент не настроен — это не задача плана и не повод расширять его scope: остановись, попроси пользователя поменять конфиг и перерендерить, продолжай после. CLI — код фреймворка: не дорабатывай его в планах, дефекты — через `$framework-feedback`.

## Когда применяется

- Проект — монорепо (несколько независимо версионируемых apps/libs/e2e) или репозиторий, которому нужен релиз-как-событие (git-тег + манифест) на каждом закрытом плане, даже docs/workflow-only.
- НЕ применяется для одиночного пакета/сервиса с одной версией — там `semver-per-plan`.

## Роли и владение

| Роль | Владеет |
|---|---|
| `proposal-manager` | Секция `## Release Strategy` в handoff (`rootBumpIntent`, priority, targets) |
| `governor-orchestrator` | `state.json.release` при создании плана; НЕ бампает `app_version` (root бамп — на finalize) |
| Task agents | `release.changelogFragments[]` — 1-3 строки на изменённый target |
| `plan-executor` | Шаг 8 Release Finalization Gate — вызывает CLI, не бампает версии сам |
| Пользователь (TTY) | Единственный, кто запускает `release finalize` (создаёт тег, делает squash-merge) |
| `git-guard` (hook) | Механически блокирует merge без finalization и `git tag v*` от агента |
| git-хук `pre-commit` | Механически блокирует ручной бамп root version-файла |

## Артефакты

- `docs/releases/release-targets.json` — реестр independent-версионируемых targets (`versioning.release.targets_file`).
- `docs/releases/release-train.json` — soft-очередь: зарезервированные root-minor слоты по приоритету P1..P5 и дате (`versioning.release.train_file`).
- `docs/releases/v<root>.json` — релизный манифест, пишется `release finalize`.
- `versioning.file` (root version-файл) + `versioning.changelog` (root-индекс релизов) — те же поля, что у `semver-per-plan`.
- CLI — `versioning.release.cli_path` (default `scripts/release`), команды `node <cli-path>/cli.mjs <prepare|verify|finalize>`.

## Root bump rules (max wins)

| Кандидат | Условие |
|---|---|
| `patch` | Любой закрытый план (baseline — release-train бампает root на каждой финализации) |
| `minor` | `proposal_implementation_scope = full` у закрываемого плана |
| `major` | Только явный `release.rootBumpIntent = "major"` **и** `release.majorApproval.approved = true` с непустой `quote` от PO |

Итоговый бамп = максимум из применимых кандидатов. Root бампается **всегда**, даже для чисто docs/workflow планов — у каждого закрытого плана есть релиз и тег.

## Target bump rules

- Target бампается только при diff внутри его `pathPrefix` (из `release-targets.json`).
- **Consumer rule:** изменение библиотеки бампает саму библиотеку, а не потребителей; потребители, которым нужен пересобранный деплой, попадают в `release.deployTargets[]` (список для build/deploy, не для version bump).
- Bump kind (patch/minor/major) для target задаёт Orchestrator при создании плана (`release.versionTargets[]`); target, затронутый diff, но не названный в списке, `prepare` добавляет сам с `patch` (`auto-inferred`).

## Life of a release slice

```mermaid
flowchart LR
  proposal["Proposal: Release Strategy"] --> queue["release queue (release-train.json)"]
  queue --> planCreate["Orchestrator: state.release"]
  planCreate --> tasks["Task agents: changelogFragments"]
  tasks --> closeGate["VG + Review + close"]
  closeGate --> specMerge["Proposal Archive → Spec Merge (behavioral)"]
  specMerge --> prepare["release prepare --write"]
  prepare --> verify["release verify"]
  verify --> finalize["release finalize (TTY only, user)"]
  finalize --> push["user: git push --atomic"]
```

### 1. Proposal — Release Strategy

`proposal-manager` заполняет в handoff (`## Release Strategy`): priority `P1..P5`, kind (patch/minor/major intent), expected version targets, deploy targets, rollout notes. См. `proposal-manager.md` § Ready-for-Orchestrator Handoff.

### 2. Plan creation — `state.json.release`

`governor-orchestrator` при `mode: release-train`:
- `flags.bumps_version = false` (root бамп — не при создании плана).
- Заполняет `state.json.release`: `schemaVersion: 1`, `sliceId` (= plan id), `summary`, `rootBumpIntent` (из Release Strategy), `versionTargets[]`, `deployTargets[]`.
- НЕ трогает `app_version` (остаётся `{ base: null, current: null }`).

### 3. Execution — changelog fragments

Каждый task agent, меняющий target, добавляет запись в `release.changelogFragments[]` (`{ target, summary }`, 1-3 строки) — источник для target-changelog при `prepare`.

### 4. Close — как обычно

Verification Gate, Review Gate, close — без изменений (`plan-executor.md` Шаги 1-6). `gates.release_finalization` остаётся `pending` до Шага 8.

### 5. Proposal Archive Gate, затем Spec Merge Gate — как обычно

Spec Merge Gate (behavioral, Architect) завершается до `prepare`: `finalize` сливает ветку и ставит тег, коммиты спеки после него в релиз не попадут. Его FAIL «чинится в коде» возвращает план в `in_progress` (`$fix-cycle-creation`, `--source spec_merge`).

### 6. Release Finalization Gate (`plan-executor.md` Шаг 8)

После Proposal Archive Gate и Spec Merge Gate (`gates.spec_merge` ∈ `pass | not_applicable`), до merge:

1. `node <cli-path>/cli.mjs prepare --write` — вычисляет root bump (max wins), target bumps (diff по `pathPrefix`), пишет root version-файл + root changelog индекс + target version-файлы/changelogs, обновляет `state.json.release.preparedAt/baseCommit/plannedRootVersion/plannedTag/manifestPath`. Коммит с этими изменениями — единственный легитимный способ поменять root version-файл (`git-guard` блокирует любой другой).
2. `node <cli-path>/cli.mjs verify` — прогоняет build-команду каждого затронутого target (`release-targets.json.targets[].build`), проверяет consistency манифеста.
3. `node <cli-path>/cli.mjs finalize` — **TTY-only, только пользователь**: squash-merge плана в base branch, создаёт annotated tag `v<root>`, пишет `docs/releases/v<root>.json`, обновляет `gates.release_finalization = { status: "pass", tag, manifest, date }` и `gates.closure = { status: "done", ... }`.
4. Пользователь вручную выполняет `git push --atomic` (CLI никогда не пушит).

`git-guard` механически блокирует merge плана в base branch, пока `gates.release_finalization.status != "pass"`, и блокирует `git tag v*` от агента — тег создаёт только шаг 3 в TTY пользователя.

## Anti-patterns

| Anti-pattern | Почему нельзя | Механизм защиты |
|---|---|---|
| Manual version bump in task commit | Root версия рассинхронится с манифестом/тегом | git-хук `pre-commit`: deny коммита с root version-файлом без staged `release.preparedAt` |
| Агент делает `git tag v*` | Тег — событие релиза, требует человеческого решения о финализации | `git-guard`: deny `git tag v*` при `mode: release-train` |
| Merge плана до finalize | База получает недокументированный код без релиза/тега | `git-guard`: deny merge без `gates.release_finalization = pass` |
| `flags.bumps_version = true` вместе с `release` блоком | Конфликт двух моделей версионирования одного плана | `state-checks.mjs`: инвариант `release` присутствует ⇒ `bumps_version = false` |
| `rootBumpIntent: major` без approval | Major — breaking change, требует явного решения PO | `state-checks.mjs`: `major` требует `majorApproval.approved` + `quote` |
| CLI вызывает `git push` | Push — необратимая операция в remote, вне контроля агента | CLI `finalize` никогда не вызывает push; `git-guard` дополнительно требует подтверждения на любой `git push` |

## Single-package repos

`release-targets.json` с `targets: {}` вырождается в «одна версия репо + тег на каждом релизе» — работает для любого стека без монорепо-специфики. Для проектов без потребности в релиз-манифесте предпочтителен `semver-per-plan` (проще, бамп на создании плана).

## Запрещено

- Бампать `app_version` при `mode: release-train` (используй `state.release`, не `app_version`).
- Создавать git-тег вручную или из агента (только `release finalize`, TTY).
- Мержить план в base branch без `gates.release_finalization.status = "pass"`.
- Устанавливать `rootBumpIntent: major` без `majorApproval.approved` и цитаты PO.
- Пропускать `changelogFragments` для targets, которые план фактически изменил.
