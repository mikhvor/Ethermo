# Быстрый старт

Этот документ появляется в твоём репо после установки в `docs/ai-system/quickstart.md`. Здесь — пошаговое руководство «как сделать первую задачу», от установки до закрытия плана.

## Что у тебя должно быть после установки

Открой свой репозиторий и проверь, что появились эти папки:

```bash
ls .codex/agents/        # именованные профили Codex
ls .agents/skills/        # SKILL.md (включая proposal-pipeline, release-lifecycle, subagent-gate)
ls docs/ai-system/codex/rules/         # 5 .md файлов (включая subagent-watchdog.md)
ls .mission-control/hooks/         # git-guard, pre-commit, validate-plan-artifacts, subagent-audit, selfcheck-guard + hooks-config.json
ls .git/hooks/pre-commit  # git-хук: проверки коммита (ставится установщиком, в git не хранится)
cat .codex/hooks.json    # регистрация хуков (механический enforcement)
ls scripts/mc-plan.mjs        # CLI переходов состояния плана и verify-task
ls agent-plans/   # должен быть _template_v3
ls docs/ai-system/        # project-profile.md, quickstart.md (этот файл), schemas/ и другие
ls docs/proposals/        # README.md
ls docs/design-log/       # README.md
cat docs/lessons-learned.md  # пустая база уроков
```

В доверенном проекте Codex проверяет регистрацию и доверие к командам из `.codex/hooks.json`. Открой настройки хуков или `/hooks` в CLI и одобри команды Mission Control после проверки. Git-хук `pre-commit` работает и при ручном коммите. После клонирования поставь его через установщик с `--upgrade` и проверь `--verify`.

Если в `.install-config.yml` включено `versioning.mode: semver-per-plan`, версия приложения ведётся планами автоматически: план, меняющий код, поднимает minor при создании; fix cycle версию не меняет; закрытие плана требует секции с финальной версией в changelog приложения (см. `workflow.md` § Версия приложения).

Если включено `versioning.mode: release-train` (монорепо/релиз-как-событие), версия приложения не бампается планами напрямую: root-версия и версии targets бампаются один раз на Release Finalization Gate после закрытия плана (`release prepare` → `release verify` → `release finalize` пользователем в TTY), см. `workflow.md` § Релизы монорепо и `$release-lifecycle`.

Если что-то отсутствует — перезапусти установщик из каталога Mission Control (в этом репозитории его нет): `node <mission-control>/scripts/install.mjs --target . --upgrade`. `--upgrade` сохраняет твои правки в доточенных файлах; `--force` их затирает.

## Scope-first старт для greenfield-кода

Если проекта с кодом ещё нет, начни не с Repo Architect, а со Scope Architect.
Scope Architect — это producer конфига (Phase 1) в System Installer и запускается из
onboarding-репозитория фреймворка (не из этого target-репо). Запусти установщик
системы и выбери greenfield-ветку (Scope Architect), которая проведёт scope-беседу и
создаст `.install-config.yml` + `docs/ai-system/project-charter.md`.

Scope Architect:

1. Проверит, что repo действительно без product-кода.
2. Проведёт scope-беседу и выберет archetype (`web-service`, `api-service` или `generic`).
3. Вместе с тобой решит `versioning.mode` (`none` / `semver-per-plan` / `release-train`).
4. Создаст `.install-config.yml` с `origin: scope-first`; команды, которых ещё нет, останутся пустыми.
5. Создаст `docs/ai-system/project-charter.md`.

После установки система готова к работе сразу — никаких флагов, которые надо
«снять». Пустые команды отрендерены как `N/A — не задан` и в гейтах пишутся как
`N/A (not configured)`, а не как провал. Поэтому первым планом рекомендуется
скелет по `docs/ai-system/bootstrap-stage0.md`:

```text
Роль governor-orchestrator: создай план-скелет проекта по docs/ai-system/bootstrap-stage0.md
```

Этот план сам заполнит реальные `commands.*` в `.install-config.yml` и
выполнит `install.mjs --upgrade`, чтобы агенты и skills получили настоящие
команды вместо `N/A`. После него — обычные feature-планы.

Release CLI (`scripts/release/`) установлен всегда; если позже понадобится
`release-train` — поменяй `versioning.mode` в `.install-config.yml` и запусти
`install.mjs --upgrade`. Это отдельный шаг, а не задача плана.

## Первая задача — простой пример

Возьмём простую задачу: «добавь endpoint, который возвращает версию приложения и uptime». Конечно, в твоём проекте может не быть никакого сервера — это просто пример. Адаптируй под свой контекст.

### Шаг 1. Попроси Orchestrator-а создать план

Открой чат Codex и напиши:

```text
Роль governor-orchestrator: создай план для добавления endpoint /health/details, который возвращает версию приложения, uptime и статус БД
```

Что произойдёт:
1. Orchestrator прочитает уроки из прошлых планов (если есть)
2. Подумает над scope, разобьёт на задачи (для простой задачи — одна задача)
3. Создаст ветку `plan/2026-XX-XX-add-health-details-endpoint`
4. Скопирует шаблон плана из `agent-plans/_template_v3/`
5. Заполнит файлы плана: цель, чеклист, задача для разработчика
6. Сделает три раунда критики в две волны (A: тесты и B: общая критика — параллельно; затем C+D: исполнимость каждой задачи и согласованность между ними)
7. Сделает initial commit
8. Скажет тебе: «План готов, запускай Plan Executor вот этой командой...»

В конце ты увидишь сообщение типа:

```
✅ План готов к исполнению.
Уверенность: (Уверенность: 9/10, ...)

Команда для запуска:
Роль plan-executor: выполни план agent-plans/2026-XX-XX-add-health-details-endpoint
```

### Шаг 2. Запусти Plan Executor

Скопируй и выполни команду из ответа Orchestrator-а:

```text
Роль plan-executor: выполни план agent-plans/2026-XX-XX-add-health-details-endpoint
```

Что произойдёт:
1. Plan Executor проверит свежесть окружения (тесты можно запустить, сервер отвечает)
2. Прочитает базовую уверенность плана — если все оценки ≥7/10, продолжит
3. Возьмёт первую задачу и вызовет соответствующего dev-агента
4. Дев-агент:
   - Реализует код
   - Запишет Pre-Brief (что меняет, инварианты, риски)
   - Запустит typecheck/lint/build/tests в своём пакете и закоммитит работу
   - Пришлёт обязательный блок `## ✅ Self-Check Report`
5. Plan Executor запустит независимого Task Reviewer: тот проверит коммиты задачи; замечания BLOCKER/HIGH возвращаются дев-агенту.
6. После Task Review PASS Plan Executor сам перепроверит задачу (`mc-plan verify-task` — полный прогон проверок). Если что-то fail — вызовет Orchestrator как отдельного субагента для цикла исправления и продолжит после создания задачи исправления.
7. Если pass — задача `done`, переходит к следующей.
8. Когда все задачи готовы — запустится QA Engineer (финальная проверка).
9. После QA Engineer — Plan Executor сам запустит Critique Reviewer как независимого субагента-контролёра для Review Gate.
10. Если Verification/Review fail — Plan Executor запустит цикл исправления и затем повторит гейты.

### Шаг 3. Автономные гейты и циклы исправления

Plan Executor больше не требует ручного нового чата для Review Gate. Чистый контекст обеспечивает readonly-субагент:

1. QA Engineer возвращает Verification Gate verdict.
2. Critique Reviewer возвращает Review Gate verdict и findings.
3. Plan Executor записывает gate artifacts через `$plan-artifacts-updater`.
4. При fail Plan Executor вызывает Governor Orchestrator как отдельного субагента, тот создаёт `C<N>-NN-<agent>.md`, и Executor продолжает цикл исполнения.

Ревьюер-субагент:
1. Прочитает все задачи плана и сравнит с реализацией (Phase 1: соответствие спецификации)
2. Если соответствует — посмотрит качество кода (Phase 2: ищет BLOCKER / HIGH / MEDIUM / LOW замечания)
3. Вернёт structured verdict; Plan Executor запишет результат в `review.md` и `state.json`

### Шаг 4. Закрытие плана

Plan Executor:
- Проверит, что все гейты pass
- Запросит у тебя помощь с заполнением секции `Lessons Learned` (какие уроки стоит сохранить)
- Перенесёт уроки уровня HIGH/CRITICAL в `docs/lessons-learned.md`
- Поставит `state.json.status = "closed"`

Наш пример меняет поведение системы (новый endpoint), поэтому до merge нужен ещё один шаг — Spec Merge Gate. Plan Executor подскажет команду:

```text
Роль architect: выполни Spec Merge Gate для плана agent-plans/2026-XX-XX-add-health-details-endpoint
```

Architect перенесёт Requirements Delta из чеклиста в спецификации. Для плана без изменения поведения этот шаг не нужен (`spec_merge = not_applicable`). При `versioning.mode: release-train` после него идёт Release Finalization Gate — ветку сливает и помечает тегом `release finalize`, вручную мерджить не нужно.

После Spec Merge PASS (режимы `none` и `semver-per-plan`) ветку можно мерджить:

```bash
git checkout main
git pull
git merge --no-ff plan/2026-XX-XX-add-health-details-endpoint
git push
```

## Если что-то пошло не так

### Тесты упали при per-agent verification

Plan Executor зафиксирует failure и сам вызовет Orchestrator как отдельного субагента:

```
❌ Verification FAILED для 01-dev-server
Failed check: typecheck
Error: ...

Next action: governor-orchestrator subagent creates fix task
```

Orchestrator проанализирует root cause, создаст файл `C1-NN-<agent>.md`, добавит его в `state.json.agents[]`, пометит затронутые гейты устаревшими и вернёт управление Plan Executor.

### Финальный QA нашёл проблемы

Тоже автономный цикл исправления через субагента Orchestrator. Каждый цикл нумеруется (C1, C2, C3...). Когда число циклов дошло до лимита (`limits.max_fix_cycles` в `.install-config.yml`, сейчас 3), Plan Executor останавливается с human escalation; следующий цикл создаётся только с вашим подтверждением.

### Запутался, на каком этапе план

Посмотри `state.json` плана — там источник правды:

```bash
jq '.status, .agents[].status, .gates' agent-plans/<plan>/state.json
```

И `log.md` — там хронология событий:

```bash
cat agent-plans/<plan>/log.md
```

### Хочу abort-нуть план

```text
Роль governor-orchestrator: abort план @agent-plans/<plan>/

Причина: <почему>
```

Подробнее — навык `$plan-lifecycle-management`.

### Production сломался, нужен срочный фикс

См. `$emergency-response-workflow` — там описан режим hotfix с обходом некоторых гейтов (но typecheck, build, smoke test пропускать **никогда** нельзя).

## Сценарий посложнее: дизайн → инициатива → план

Для серьёзных фич с архитектурными решениями есть расширенный пайплайн.

### 1. Дизайн-сессия

```text
Роль <designer-instance>: проведи дизайн-сессию по теме <тема> и запиши design log в docs/design-log/YYYY-MM-DD-<тема>.md
```

Designer задаст вопросы (по одному за раз!), исследует 2-3 варианта решения с pros/cons. В конце выберет вариант с обоснованием и предложит создать инициативу.

### 2. Инициатива

```text
Роль cto: создай tech-proposal из @docs/design-log/YYYY-MM-DD-<тема>.md и сохрани как docs/proposals/tech-<тема>.md (status: under-review)
```

### 3. Handoff через Proposal Manager

```text
Роль proposal-manager: подготовь docs/proposals/tech-<тема>.md к Ready-for-Orchestrator Handoff
```

Proposal Manager соберёт ревью Architect и CTO, внесёт принятые решения в инициативу и переведёт её в `ready-for-orchestrator`, если нет blockers.

### 4. План из готовой инициативы

```text
Роль governor-orchestrator: создай план из docs/proposals/tech-<тема>.md
```

И дальше — стандартный флоу из шагов 2-4 простого сценария.

> **Сквозной автопилот (`$proposal-pipeline`):** шаги 3–5 (от ревью proposal до закрытия плана, Spec Merge Gate и локального слияния в `master`) можно запустить одной командой через навык-контролёр `$proposal-pipeline`:
> ```text
> $proposal-pipeline docs/proposals/tech-<тема>.md
> ```
> Главный агент проведёт этапы в текущем чате, соберёт результаты именованных участников и доведёт план до локальной интеграции.

### 5. Когда план закрыт

Plan Executor выполнит гейт синхронизации статуса инициативы, связанной с планом: при `implementation_scope=full` обновит status инициативы на `implemented` и перенесёт её в `docs/proposals/implemented/`; при `partial` оставит инициативу активной с `partially-implemented`.

## Полезные команды для мониторинга

### Список агентов

```bash
ls docs/ai-system/codex/roles/
```

### Список навыков

```bash
ls .agents/skills/
```

### Текущий статус всех планов

```bash
for state in agent-plans/*/state.json; do
  jq -r '"\(.plan): \(.status) (verification: \(.gates.verification.status), review: \(.gates.review.status))"' "$state"
done
```

### Найти все планы с failed гейтами

```bash
rg --files agent-plans -g 'state.json' | xargs jq -r 'select(.gates.verification.status == "fail" or .gates.review.status == "fail") | .plan'
```

## Что читать дальше

Когда устаканится первый план — почитай эти документы для глубокого понимания:

- [principles.md](principles.md) — почему система устроена именно так: The Zen of Mission Control
- [workflow.md](workflow.md) — полный жизненный цикл задачи
- [planning-rounds.md](planning-rounds.md) — что именно проверяется в четырёх раундах критики
- [confidence-protocol.md](confidence-protocol.md) — про оценки уверенности от 1 до 10
- [lessons-learned-loop.md](lessons-learned-loop.md) — как система сохраняет и использует уроки
- [fix-cycle-workflow.md](fix-cycle-workflow.md) — что делать, когда что-то пошло не так

И главное — **практикуйся**. Первые 2-3 плана будут с шероховатостями (это нормально), но система быстро становится привычной. И уроки накапливаются — последующие планы идут гладче.
