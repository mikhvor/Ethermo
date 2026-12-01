# Release Model (release-train)

Нормативная спецификация модели root-версия ↔ target-версии для `versioning.mode: release-train` (1.11.0). Producer-агенты (`repo-architect`, `governor-orchestrator`, task agents) и CLI (`scripts/release`) ссылаются на этот документ, а не дублируют модель.

Операционные шаги (кто что запускает и когда) — `.agents/skills/release-lifecycle/SKILL.md`. Этот документ — только модель и артефакты.

## CLI: где лежит и как включается

- CLI (`scripts/release/cli.mjs` + `lib/`) устанавливается инсталлятором **всегда**, независимо от `versioning.mode`. Это код фреймворка: он обновляется `install.mjs --upgrade`, а не дорабатывается в планах проекта. Дефекты и пожелания — через skill `framework-feedback`.
- Включение режима — шаг конфигурации, не задача плана: `versioning.mode: release-train` (+ `file`, `changelog`) в `.install-config.yml`, затем `install.mjs --upgrade` (перерендерит `hooks-config.json`, заскаффолдит `release-targets.json`). При другом режиме команды CLI отказывают с этой же инструкцией.
- **Первый релиз greenfield-репо.** Если version-файла на base branch ещё нет (он создан в ветке первого плана), `finalize` берёт baseline `0.0.0` для root и `previousVersion: null` для новых targets. Рекомендованная начальная версия в скелете — `0.0.0`: `release prepare` поднимет её до первой реальной (`0.1.0` при `proposal_implementation_scope = full`).
- **Что CLI намеренно не делает.** Не пушит, не создаёт теги вне `finalize`, не откатывает частично применённый `finalize` автоматически (все проверки данных проходят до первой мутации; после squash-merge возможен только сбой сверки версии — инструкция по откату в сообщении об ошибке), не защищается от пользователя с правом записи в репозиторий. Модель угроз CLI — ошибка процесса, не злоумышленник с доступом к репо; требования вроде symlink-confinement или атомарной публикации рефов вне спеки.

## Модель: два независимых уровня версионирования

Root-версия репозитория (или сервиса как целого) и версии independent-версионируемых targets (apps/libs/e2e внутри монорепо) — два **независимых** semver-счётчика:

- **Root** — версия репозитория/сервиса как целого. Источник git-тега `v<root>` и релизного манифеста. Бампается на **каждой** финализации, независимо от того, какие targets менялись (аналог «fixed»-режима в Lerna/Nx/Changesets).
- **Targets** — независимые semver-версии внутри `release-targets.json` (аналог «independent»-режима). Бампаются только когда diff плана затрагивает их `pathPrefix`.

Для single-package репозитория (`release-targets.json.targets = {}`) модель вырождается в «одна версия сервиса + тег на каждом релизе» — работает для любого стека без монорепо-специфики.

## Root bump rules

| Кандидат | Условие | Приоритет |
|---|---|---|
| `patch` | Любой закрытый план (baseline) | 1 (минимум) |
| `minor` | `proposal_implementation_scope = "full"` у закрываемого плана | 2 |
| `major` | `release.rootBumpIntent = "major"` **и** `release.majorApproval = { approved: true, quote: "<дословная цитата PO>" }` | 3 (максимум) |

Итог = **max** из применимых кандидатов среди всех planов, входящих в release slice. Root бампается на каждой финализации без исключений — включая docs/workflow-only планы, у которых нет ни одного version target.

## Target bump rules

| Кандидат | Условие |
|---|---|
| `patch` | Bug fix / внутренний рефакторинг в пределах `pathPrefix` target-а, без изменения публичного контракта |
| `minor` | Новая функциональность в пределах target-а, обратно совместимая |
| `major` | Breaking change публичного контракта target-а |

Bump kind задаёт Orchestrator при создании плана — запись `{ target, bump, reason }` в `state.json.release.versionTargets[]`. Target, который затронут diff плана, но в списке не назван, `release prepare` добавляет сам с `patch` и пометкой `auto-inferred`.

### Consumer rule

Если план меняет library-target, от которого зависят другие targets (consumers):

- Библиотека получает version bump (patch/minor/major по её собственному изменению).
- Consumers **не** получают version bump за это изменение — они попадают в `release.deployTargets[]` (список для пересборки/передеплоя), а не в `versionTargets[]`.
- Это предотвращает версионный "шум" у потребителей при каждом изменении зависимости.

## Артефакты

| Артефакт | Путь (default) | Пишет |
|---|---|---|
| Реестр targets | `docs/releases/release-targets.json` (`versioning.release.targets_file`) | Человек / `repo-architect` (черновик) |
| Release queue | `docs/releases/release-train.json` (`versioning.release.train_file`) | CLI `prepare` (резервирует minor-слоты по приоритету P1..P5) |
| Root version-файл | `versioning.file` (package.json / Cargo.toml / pyproject.toml / VERSION) | CLI `prepare --write` |
| Root changelog (индекс релизов) | `versioning.changelog` | CLI `prepare --write` |
| Релизный манифест | `docs/releases/v<root>.json` | CLI `finalize` |
| Target version-файлы / changelogs | `release-targets.json.targets[].versionFile/changelog` | CLI `prepare --write` |

### `release-targets.json` (schema)

```json
{
  "schemaVersion": 1,
  "targets": {
    "<target-id>": {
      "pathPrefix": "apps/admin/",
      "versionFile": "apps/admin/package.json",
      "changelog": "apps/admin/CHANGELOG.md",
      "kind": "app",
      "build": "pnpm --filter admin build",
      "deployOn": ["packages/core-lib/"]
    }
  },
  "legacyTagNormalization": { "v2.0": "2.0.0" }
}
```

Root **не** является записью в `targets` — root version-файл/формат/changelog берутся из `versioning.file/field/format/changelog` (тот же источник истины, что у `semver-per-plan`), единый и для `git-guard`, и для CLI.

### `docs/releases/v<root>.json` (манифест, пишет `finalize`)

```json
{
  "schemaVersion": 1,
  "root": { "version": "2.4.0", "previousVersion": "2.3.1", "tag": "v2.4.0", "bump": "minor" },
  "targets": [
    { "target": "admin", "version": "1.6.0", "previousVersion": "1.5.0", "bump": "minor" }
  ],
  "slices": ["2026-09-14-fixture-release-valid"],
  "finalizedAt": "2026-09-14T11:00:00Z",
  "squashCommit": "<sha>"
}
```

## `state.json.release` (per-plan slice)

Заполняется `governor-orchestrator` при `mode: release-train`; не существует у планов с `semver-per-plan`/`none`. Полная схема — `framework/schemas/state.schema.json` § `release` / `releaseFinalizationGate`.

| Поле | Кто пишет | Когда |
|---|---|---|
| `schemaVersion`, `sliceId`, `summary`, `rootBumpIntent`, `versionTargets[]`, `deployTargets[]` | Orchestrator | При создании плана |
| `majorApproval` | Orchestrator | Только если `rootBumpIntent = "major"` |
| `changelogFragments[]` | Task agents | Во время исполнения задач |
| `preparedAt`, `baseCommit`, `plannedRootVersion`, `plannedTag`, `manifestPath` | CLI `prepare --write` | Release Finalization Gate, шаг 1 |
| `finalizedAt`, `squashCommit` | CLI `finalize` | Release Finalization Gate, шаг 3 |

## Конфликты параллельных релизов

Разрешаются на root-уровне (не как в `semver-per-plan`, где конфликт решается ребейзом плана и повторным бампом на создании):

- **`STALE_RELEASE_BASE`** — `prepare` зафиксировал `baseCommit`; если base branch продвинулся дальше до `finalize`, финализация отклоняется — нужен повторный `prepare`.
- **Tag collision** — `finalize` проверяет, что `v<plannedRootVersion>` ещё не существует как тег; коллизия → пересчёт root-версии и повторный `prepare`.

## Soft-очередь release train

`docs/releases/release-train.json` резервирует предварительные root-minor версии по приоритету `P1..P5` и дате постановки в очередь (`recalculateQueueSlots`). Пересчитывается на review proposal и перед финализацией (слот мог освободиться/сдвинуться, если план с более высоким приоритетом закрылся раньше). Не блокирует финализацию — источник предсказуемости для роадмапа, не hard-constraint.

## Legacy tag normalization

Проекты, мигрирующие на release-train с уже существующей историей тегов в нестандартном формате (`v2.0` вместо `v2.0.0`), фиксируют маппинг в `release-targets.json.legacyTagNormalization` — используется CLI при вычислении `previousVersion` для первого релиза после миграции.

## Примеры конфигурации по стекам

### pnpm-монорепо (Node.js)

```yaml
versioning:
  mode: release-train
  file: package.json          # root version-файл (корневой package.json)
  field: version
  changelog: CHANGELOG.md
  release:
    targets_file: docs/releases/release-targets.json
    train_file: docs/releases/release-train.json
    cli_path: scripts/release
```

```json
{
  "schemaVersion": 1,
  "targets": {
    "admin": { "pathPrefix": "apps/admin/", "versionFile": "apps/admin/package.json", "changelog": "apps/admin/CHANGELOG.md", "kind": "app", "build": "pnpm --filter admin build" },
    "core-lib": { "pathPrefix": "packages/core-lib/", "versionFile": "packages/core-lib/package.json", "changelog": "packages/core-lib/CHANGELOG.md", "kind": "lib", "build": "pnpm --filter core-lib build", "deployOn": [] }
  }
}
```

### Python (uv/poetry workspace)

```yaml
versioning:
  mode: release-train
  file: pyproject.toml        # root pyproject.toml, [project] version
  format: toml
  changelog: CHANGELOG.md
```

```json
{
  "schemaVersion": 1,
  "targets": {
    "api": { "pathPrefix": "services/api/", "versionFile": "services/api/pyproject.toml", "changelog": "services/api/CHANGELOG.md", "kind": "app", "build": "uv build --package api" },
    "shared": { "pathPrefix": "libs/shared/", "versionFile": "libs/shared/pyproject.toml", "changelog": "libs/shared/CHANGELOG.md", "kind": "lib", "build": "uv build --package shared" }
  }
}
```

### Rust (Cargo workspace)

```yaml
versioning:
  mode: release-train
  file: Cargo.toml            # root [workspace.package] version (или корневой crate)
  format: toml
  changelog: CHANGELOG.md
```

```json
{
  "schemaVersion": 1,
  "targets": {
    "server": { "pathPrefix": "crates/server/", "versionFile": "crates/server/Cargo.toml", "changelog": "crates/server/CHANGELOG.md", "kind": "app", "build": "cargo build -p server --release" },
    "engine": { "pathPrefix": "crates/engine/", "versionFile": "crates/engine/Cargo.toml", "changelog": "crates/engine/CHANGELOG.md", "kind": "lib", "build": "cargo build -p engine --release" }
  }
}
```
