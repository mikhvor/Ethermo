# Project Profile (шаблон)

Этот файл генерируется установщиком при развёртывании системы. Хранится в `docs/ai-system/project-profile.md` целевого репо. Содержит project-specific значения, которые используются агентами и навыками через ссылки.

> Этот документ — **шаблон**, который установщик заполняет из `.install-config.yml`. Финальная версия в твоём репо после установки.

## Project

- **Name:** Ethermo 2
- **Stack:** C++ (CMake) (nodejs / go / python / rust / polyglot / other)
- **Base branch:** master
- **Branch prefix для планов:** codex (по умолчанию `plan`)
- **Config origin:** repo или scope-first (см. `.install-config.yml.origin`; если поле отсутствует, считать `repo`)
- **Archetype:** см. `.install-config.yml.archetype` (для scope-first)
- **Ненастроенные команды:** ниже отображаются как `echo "N/A — commands.<key> не задан …"` — это не блокер; заполни `.install-config.yml` и перезапусти `install.mjs --upgrade`

## Paths

- **Профили Codex:** .codex/agents · **Регламенты ролей:** docs/ai-system/codex/roles
- **Навыки:** .agents/skills
- **Правила:** docs/ai-system/codex/rules
- **Планы:** agent-plans (по умолчанию `agent-plans`)
- **Уроки:** docs/lessons-learned.md (по умолчанию `docs/lessons-learned.md`)
- **Architecture docs:** docs/architecture (по умолчанию `docs/architecture`)
- **Инициативы:** docs/proposals (по умолчанию `docs/proposals`)
- **Реализованные инициативы:** docs/proposals/implemented (по умолчанию `docs/proposals/implemented`)
- **Дизайн-логи:** docs/design-log (по умолчанию `docs/design-log`)
- **Дизайн-спеки:** docs/design-specs (по умолчанию `docs/design-specs`)
- **E2E scenarios:** e2e/scenarios (по умолчанию `e2e/scenarios`)

## Commands

- **Package manager:** other
- **Install:** `echo "N/A — commands.install не задан в .install-config.yml"`
- **Typecheck:** `echo "N/A — commands.typecheck не задан в .install-config.yml"`
- **Lint:** `echo "N/A — commands.lint не задан в .install-config.yml"`
- **Build:** `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`
- **Unit tests:** `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`
- **E2E tests:** `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`
- **Dev start:** `echo "N/A — commands.dev_start не задан в .install-config.yml"`
- **Infra start:** `echo "N/A — commands.infra_start не задан в .install-config.yml"`
- **Infra stop:** `echo "N/A — commands.infra_stop не задан в .install-config.yml"`

## URLs

- **Health:** 
- **Web:** N/A — urls.web не задан
- **Admin:** N/A — urls.admin не задан
- **Server / API:** 

## Tools (если применимо)

- **E2E framework:**  (playwright / cypress / puppeteer / etc.)
- **DB ORM:**  (prisma / typeorm / sqlx / etc.)
- **DB package:** 
- **DB generate:** ``
- **DB migrate:** ``
- **DB seed:** ``
- **Compose file:** 

## Verification

- **Mode:** plan-local (central-e2e / plan-local)
- **E2E package filter:**  (если monorepo)

## Agent instances (рендерится установщиком)

Реальные инстансы этого репозитория из `.install-config.yml § agents.*`.
Источник истины — конфиг; при изменении состава агентов правь конфиг и
перезапускай `install.mjs --upgrade`, а не эту таблицу. `Status: intended`
означает, что зона владения назначена до появления кода и подлежит
ревалидации после первого плана-скелета.

### Developer agents

| Agent | Responsibilities | Ownership | Status | Dependencies | Priority |
|---|---|---|---|---|---|
| `dev-app` (`dev-app.md`) | Разработка нового приложения на C++ и настройка сборки CMake | `src/**, CMakeLists.txt` | intended | — | — |

### Designer agents

_(agents.designer[] пуст в .install-config.yml)_

## Domain principles (генерируется Phase 3)

При установке Prompt Engineer (Phase 3) анализирует код проекта и генерирует `docs/ai-system/domain-principles.md` с:

- Архитектурными инвариантами (server-as-truth, idempotency, CRDT, и т.д.)
- Domain-specific правилами (как обрабатываются permissions, audit logs, и т.д.)
- Запрещёнными паттернами в проекте

Для `origin: scope-first` до Bootstrap этот файл может быть отложен: сначала
используется `docs/ai-system/project-charter.md`, а `domain-principles.md`
создаётся после появления реального кода и повторной доточки.

## Platform-specific notes

### macOS

- _(не задокументировано)_ (например, `/etc/hosts` записи для dev domains, DNS fix для E2E)

### Linux

- _(не задокументировано)_

### Windows (WSL2)

- _(не задокументировано)_

## Использование в агентах и навыках

Все ссылки на проектные значения в core-агентах и навыках используют плейсхолдеры. Установщик заменяет их на конкретные значения из `.install-config.yml` при копировании файлов в целевой репо.

Источник истины для project-specific values — `.install-config.yml`; этот документ и значения в агентах и навыках — его рендер. При изменении (например, обновился `echo "N/A — commands.typecheck не задан в .install-config.yml"`):

1. Поправь `.install-config.yml`.
2. Запусти установщик с `--upgrade` из каталога Mission Control: `node <mission-control>/scripts/install.mjs --target . --upgrade` — он перерендерит этот документ, агентов, навыки и `hooks-config.json`.

Не правь значения в установленных файлах вручную: следующий `--upgrade` их перезапишет, а до него копии разойдутся.
