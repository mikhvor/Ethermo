# Первый план greenfield-проекта (Bootstrap Stage-0)

Рекомендуемый scope **первого** плана для репозитория, в котором ещё нет кода
(`origin: scope-first`, пустые `commands.*`, `ownership_status: intended`).

Это не гейт и не режим. После установки система готова к работе: флагов в
`.install-config.yml`, которые что-то запрещают, нет. Пользователь может начать
с любого плана — но пока нет кода, verification-гейты честно пишут
`N/A (not configured)`, поэтому первым планом почти всегда выгоднее сделать
скелет.

## Цель

Создать минимальную техническую основу, на которой обычные гейты Mission
Control начинают работать по-настоящему: реальные команды установки,
lint/typecheck/test/build и первый smoke-check.

## Рекомендуемый scope

План должен быть маленьким и инфраструктурным:

1. Минимальная структура проекта под выбранный stack.
2. Package manager / dependency manifest (+ version-файл с начальной версией,
   если `versioning.mode != none`: `0.1.0` для `semver-per-plan`, `0.0.0` для
   `release-train` — первую версию там выставит `release prepare`).
3. Реальные команды:
   - `commands.install`;
   - `commands.lint`;
   - `commands.typecheck` или явный эквивалент для stack;
   - `commands.test_unit`;
   - `commands.build` или явный `N/A` с обоснованием в charter/profile.
4. Один unit/smoke-тест, который реально запускается.
5. README или dev notes с local setup.
6. Обновлённый `.install-config.yml`: реальные `commands.*`, `origin: scope-first`
   сохраняется.
7. Перерендер системы: `node <mission-control>/scripts/install.mjs --target . --upgrade`
   (пустые `N/A`-команды в агентах и skills заменяются реальными).
8. Prompt Engineer Phase 3 по реальному коду (доточка dev-стабов,
   `domain-principles.md`, ревалидация `ownership_status`).

## Не входит в первый план

- пользовательские features;
- полноценная архитектура всех подсистем;
- production deployment;
- широкая миграция данных;
- UX polish;
- packaging beyond minimal build proof;
- **релизная и версионная инфраструктура.** Release CLI уже установлен
  инсталлятором (`scripts/release/`), режим версионирования выбран при
  установке. Если режим нужно поменять — это правка `.install-config.yml` +
  `install.mjs --upgrade` **до** или **после** плана, отдельным шагом, а не
  задача внутри него. Строить, дописывать или «закалять» release CLI в плане
  запрещено: это чужой код (фреймворка), его дефекты уходят в
  `framework-feedback`, а не в fix cycle плана.

Если задача просит что-то из этого — вынеси в отдельный план после закрытия
скелета.

## Правила гейтов на пустом репо

- Ненастроенная команда рендерится как `echo "N/A — commands.<key> не задан …"`
  (exit 0). Гейты записывают `N/A (not configured)` — это не PASS и не FAIL
  (`$agent-workflow-checklist` § И2.2).
- План, который добавил реальную команду в репо, но не прописал её в
  `.install-config.yml`, получает MEDIUM «config drift» на Task Review / VG.
- Никаких дополнительных условий закрытия у этого плана нет: обычные
  Verification Gate, Review Gate и closure.

## Orchestrator Prompt

```text
Роль governor-orchestrator: создай план-скелет проекта:
- используй docs/ai-system/bootstrap-stage0.md как рекомендуемый scope;
- используй docs/ai-system/project-charter.md как контекст;
- не включай feature work и релизную инфраструктуру;
- цель плана: минимальный scaffold, реальные verification commands,
  обновить .install-config.yml и выполнить install.mjs --upgrade.
```

## Definition of Done (рекомендация)

- `commands.install`, `commands.lint`, `commands.test_unit` заполнены;
- `commands.typecheck` и `commands.build` заполнены или явно объяснены как
  `N/A` в project profile / charter;
- команды из `.install-config.yml` реально запущены, exit-коды — в plan
  evidence;
- `install.mjs --upgrade` выполнен после обновления конфига (в отрендеренных
  файлах не осталось `N/A — commands.*`).
