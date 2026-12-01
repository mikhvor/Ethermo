# Install Config Schema

Этот документ — единственный framework-owner структуры `.install-config.yml`.
Producer-агенты (`repo-architect`, `scope-architect`) ссылаются на него и не
дублируют полную схему в своих инструкциях.

## Principles

- `origin: repo` означает detected-values: стек, команды, ownership и tooling
  выводятся из существующего репозитория с evidence.
- `origin: scope-first` означает decided-values: стек, команды и ownership
  выводятся из scope-беседы до появления кода.
- `origin` по умолчанию `repo`, чтобы старые brownfield-конфиги оставались
  валидными.
- `project.stack` и `commands.package_manager` остаются required. В
  scope-first режиме их выбирает пользователь в беседе.
- Verification-команды (`typecheck`, `lint`, `build`, `test_unit`,
  `e2e_test`) могут быть пустыми в любом origin. Пустая команда рендерится
  как `echo "N/A — commands.<key> не задан в .install-config.yml"` (exit 0) —
  это не блокер и не флаг. Гейты пишут `N/A (not configured)`; первый план
  проекта заполняет команды, после чего конфиг перерендеривается
  `install.mjs --upgrade`.
- Флагов-блокеров в конфиге нет. Поле `bootstrap_required` (1.5.0–1.11.0)
  удалено в 1.12.0; installer снимает его из старых конфигов с предупреждением.

## Canonical YAML Shape

```yaml
# .install-config.yml
origin: repo # repo | scope-first
archetype: "" # web-service | api-service | generic | custom
runtimes: ["codex"] # Для совместной установки: ["cursor", "codex"]; Claude Code требует Cursor.
# verification:          # профили `mc-plan verify-task` (1.19.0); без секции — значения по умолчанию
#   profiles: { docs_only: { paths: ["docs/**", "**/*.md"], exclude: [] } }
#   test_globs: ["**/*.test.*", "**/*.spec.*", "**/__tests__/**", "e2e/**", "tests/**", "test/**"]
#   reader_test_command: ""

project:
  name: ""
  base_branch: main
  base_branch_prefix: plan
  stack: "" # nodejs | go | python | rust | polyglot | other

paths:
  agents: "" # Опциональный путь настройки слоя Cursor
  skills: "" # Опциональный путь настройки слоя Cursor
  rules: "" # Опциональный путь настройки слоя Cursor
  plans: "agent-plans"
  lessons_learned: "docs/lessons-learned.md"
  architecture_docs: "docs/architecture"
  proposals: "docs/proposals"
  proposals_implemented: "docs/proposals/implemented"
  design_logs: "docs/design-log"
  design_specs: "docs/design-specs"
  e2e_scenarios: "e2e/scenarios"

commands:
  package_manager: ""
  install: ""
  dev_start: ""
  typecheck: ""
  lint: ""
  build: ""
  test_unit: ""
  e2e_test: ""
  infra_start: ""
  infra_stop: ""

urls:
  health: ""
  web: ""
  admin: ""
  server: ""

tools:
  e2e: ""
  db_tool: ""
  db_package: ""
  db_generate: ""
  db_migrate: ""
  db_seed: ""
  compose_file: ""

verification:
  mode: central-e2e # central-e2e | plan-local
  e2e_package_filter: ""

agents:
  dev:
    - name: dev-app
      file: dev-app.md
      responsibilities: "Основная application-логика"
      ownership: "src/**"
      ownership_status: intended # detected | intended
      dependencies: "—"
      typical_priority: "Stage 1"
  designer:
    - name: designer-architecture
      file: designer-architecture.md
      profile: architecture
      responsibilities: "Архитектурные решения, design specs"
      ownership: "docs/architecture/**, docs/proposals/arch-*.md, docs/design-specs/**"
      ownership_status: intended # detected | intended
      dependencies: "Координируется с CTO"
      typical_priority: "Stage 0"
```

## Validation Contract

`validateInstallConfig()` должен hard-fail до рендера, если:

- `project.name`, `project.stack`, `project.base_branch`,
  `project.base_branch_prefix` или `commands.package_manager` пусты;
- `origin` не `repo|scope-first`;
- `origin = scope-first`, но `archetype` пуст;
- любая из `commands.*` задана не строкой;
- `agents.dev[]` пуст или содержит запись без `name`, `file`,
  `responsibilities`, `ownership`;
- `agents.*[].ownership_status` не `detected|intended`, если поле задано.

Для backward compatibility отсутствие `origin` трактуется как `repo`, а
отсутствие `ownership_status` у brownfield-агентов трактуется как `detected`.

## Producer Rules

### Repo Architect

- Заполняет только evidence-backed значения.
- Использует `ownership_status: detected` для ownership, найденного в коде.
- Оставляет поле пустым и задаёт confirmation question, если уверенность <7/10.

### Scope Architect

- Заполняет decided-values из scope-беседы.
- Использует `ownership_status: intended` до появления кода.
- Оставляет несуществующие verification-команды пустыми строками (не
  выдумывает их); решение о `versioning.mode` принимает с пользователем до
  установки.

## Merge Precedence

Для scope-first:

1. Явные правки пользователя.
2. Ответы scope-беседы.
3. Defaults из `framework/archetypes/*.yaml`.

