# Полный цикл задачи

Этот документ описывает, как задача проходит весь путь — от «у меня есть идея» до «закоммичено и смерджено». Если ты только начинаешь — сначала прочитай [quickstart.md](quickstart.md), он короче и с примерами.

## TL;DR

```
Идея пользователя
       ↓
Orchestrator делает план + критикует его 4 раза
       ↓
Plan Executor раздаёт задачи агентам по очереди
       ↓
После каждого агента — проверка (тесты, билд)
       ↓
Когда все готовы — QA Engineer прогоняет финальную проверку
       ↓
Если ОК — Plan Executor запускает Critique Reviewer как независимого субагента-контролёра
       ↓
Если гейт падает — Plan Executor вызывает субагента Orchestrator для цикла исправления
       ↓
Если ОК — план закрывается, можно мерджить
```

Для каждого этапа есть жёсткие правила: формат артефактов, обязательные проверки, оценки уверенности.

## Файлы плана

Каждый план живёт в собственной папке: `agent-plans/<YYYY-MM-DD-короткое-описание>/`. В ней:

- **`00-overview.md`** — обзор плана (цель, базовая уверенность, порядок исполнения). Только для людей.
- **`state.json`** — машиночитаемый источник правды по статусам и гейтам. Это **главный** файл — на него ориентируются все агенты.
- **`00-checklist.md`** — чеклист с разделами: что меняем (Requirements Delta), общие проверки, проверки по агентам, E2E-сценарии, итоги гейтов.
- **`CRITIQUE.md`** — единый файл критики плана с двумя секциями: раунд B и раунд C+D.
- **`review.md`** — финальное ревью (две фазы: соответствие спеке + качество кода).
- **`log.md`** — хронология событий и накопленные уроки.
- **`NN-<имя-агента>.md`** — задача для каждого агента. С обязательным блоком ⛔ SELF-CHECK в конце.
- **`_agent-fixcycle-template.md`** — шаблон для исправлений, если что-то пошло не так.

## Главные правила

1. Новые планы создаются только из шаблона `agent-plans/_template_v3/`.
2. Источник правды по статусам — только `state.json` (не `00-checklist.md`, не `00-overview.md`).
3. После каждой задачи — обязательная проверка Plan Executor (`mc-plan verify-task`: при изменённом коде — typecheck, lint, tests, build; при правке только документации — lint и проверка plan-артефактов, остальное — на Verification Gate). Если упало — стоп, дальше не идём.
4. Финальное ревью — только через чистый контекст: readonly-субагент `critique-reviewer` или explicit clean-chat fallback.
5. Если меняешь поведение системы для пользователя (behavioral change) — после закрытия плана нужен гейт обновления спецификаций (Architect мерджит изменения в спеки).
6. Уверенность ≥7/10 обязательна для всех PASS-вердиктов гейтов.
7. Финальный ответ агента **должен** заканчиваться блоком `## ✅ Self-Check Report`. Без него Plan Executor не пометит задачу `done` (hook `selfcheck-guard` напомнит автоматически).
8. Механические правила исполняются хуками, а не инструкциями: git safety — hook `git-guard` (`.codex/hooks.json`); секрет-скан, И1, ветка плана, И13 и валидность `state.json` на каждом коммите — git-хук `pre-commit`; схема `state.json`, словарь статусов, И7, И11 и аудит subagent evidence — hook `validate-plan-artifacts`. Заблокированное хуком действие — сигнал исправить причину, а не обойти проверку.

## Версия приложения (при `versioning.mode = semver-per-plan`)

Semver целевого приложения привязан к жизненному циклу планов:

- **Создание плана, меняющего код** (`flags.bumps_version = true`, определяется при разработке proposal и создании плана — аналогично behavioral → Spec Merge Gate): Orchestrator поднимает minor в ветке плана — `x.Y.z → x.(Y+1).0` — и фиксирует `state.json.app_version = { base, current }`.
- **Fix cycle версию не меняет** (1.18.0): `app_version.current` и version-файл остаются `x.(Y+1).0`, число циклов — в `metrics.fix_cycle_count` и строке `Fix-циклов: N` changelog. Версия `x.(Y+1).0` в base branch ещё не выходила, поэтому бамп на каждый внутренний цикл только рассинхронизировал lock-файлы и ссылки на версию в последующих задачах. Patch плана — всегда `0`; инвариант проверяет hook `validate-plan-artifacts`. Открытый план, созданный до 1.18.0 (без `schema_rev: 2`), сохраняет уже поднятый patch и дальше его не поднимает.
- **Закрытие плана**: Plan Executor добавляет в changelog приложения секцию `## [x.(Y+1).0] — дата` (цель, Requirements Delta, число fix-циклов); git-хук `pre-commit` не пропустит закрытие плана без корректного version-файла и changelog-секции.
- **Параллельные планы**: оба поднимают minor от одной базы — конфликт version-файла на merge осознанный; план, мерджащийся вторым, ребейзится на base branch и перебампывается от новой базовой версии.
- Docs-only и процессные планы (`bumps_version = false`) версию не трогают и changelog-секцию не пишут.

## Релизы монорепо (при `versioning.mode = release-train`)

Взаимоисключимо с `semver-per-plan`. Root-версия репозитория (тег, changelog-индекс) и версии targets (пакетов/приложений внутри монорепо) бампаются раздельно — гибрид fixed (root) + independent (targets), стандартная стратегия для монорепозиториев (аналог Lerna/Nx/Changesets), не деталь одного проекта. Полная модель: `$release-lifecycle`, `docs/ai-system/release-model.md`.

- **Создание плана:** `flags.bumps_version = false` всегда — root не бампается при создании плана. Orchestrator заполняет `state.json.release` (`rootBumpIntent`, `versionTargets`, `deployTargets`) из `## Release Strategy` proposal-хендоффа.
- **Fix cycle:** patch root не поднимается; таргеты обновляются в `release.versionTargets[]` по diff.
- **Закрытие плана:** Proposal Archive Gate, для behavioral — Spec Merge Gate (Architect), затем Release Finalization Gate (Plan Executor Шаг 8) — `release prepare --write` (root+targets bump, манифест) → `release verify` (build затронутых targets) → `release finalize` (**только пользователь, TTY**: squash-merge, annotated tag `v<root>`, манифест `docs/releases/v<root>.json`).
- **Merge/tag enforcement:** hook `git-guard` деньет merge плана в base branch без `gates.release_finalization.status = pass` и `git tag v*` от агента; git-хук `pre-commit` деньет ручной бамп root version-файла вне `release prepare`.
- **Параллельные релизы:** конфликты решаются на root-уровне (stale base после `prepare`, tag collision) — не «ребейзнись и перебампуйся» как в `semver-per-plan`.

## Что значит «behavioral»

Это важное разделение, потому что от него зависит, нужен ли гейт обновления спецификаций.

**Behavioral** — план меняет наблюдаемое поведение системы:
- Появляются новые endpoint'ы или меняется формат ответа
- Меняется UI пользователя
- Меняется взаимодействие админки с публичной частью
- Меняется протокол интеграции с внешними сервисами

**Non-behavioral** — наблюдаемое поведение не меняется:
- Оптимизации производительности
- Изменения инфраструктуры
- Внутренние рефакторинги (если поведение действительно сохранено)

Для behavioral планов в чеклисте обязательна секция Requirements Delta (что добавлено / изменено / удалено), и после закрытия плана Architect должен влить эту дельту в `docs/specs/<домен>/spec.md`.

## Жизненный цикл (схема)

```mermaid
flowchart TB
    start([Запрос пользователя]) --> orch["Orchestrator: создание плана"]
    orch --> rounds[Раунды критики: A и B, затем C+D]
    rounds --> ready{План готов?}
    ready -->|Нет| orch
    ready -->|Да| exec["Plan Executor: исполнение"]
    exec --> agentLoop[Агент N делает свою задачу]
    agentLoop --> selfCheck{Self-Check Report есть?}
    selfCheck -->|Нет| repeat[Запросить отчёт]
    repeat --> agentLoop
    selfCheck -->|Да| perAgent{Тесты после агента pass?}
    perAgent -->|Нет| fix1["Plan Executor: Orchestrator subagent creates fix task"]
    fix1 --> agentLoop
    perAgent -->|Да| nextAgent{Все агенты готовы?}
    nextAgent -->|Нет| agentLoop
    nextAgent -->|Да| vg["QA Engineer: финальная проверка"]
    vg --> vgResult{PASS?}
    vgResult -->|Нет| fix2["Plan Executor: Orchestrator subagent creates fix task"]
    fix2 --> agentLoop
    vgResult -->|Да| review["Critique Reviewer: independent subagent"]
    review --> reviewResult{PASS?}
    reviewResult -->|Нет| fix3["Plan Executor: Orchestrator subagent creates fix task"]
    fix3 --> agentLoop
    reviewResult -->|Да| close["Plan Executor: закрытие"]
    close --> behavioral{Behavioral?}
    behavioral -->|Нет| done1[Готов к merge]
    behavioral -->|Да| smg["Architect: Spec Merge"]
    smg --> smgResult{PASS?}
    smgResult -->|Да| done2[Готов к merge]
    smgResult -->|"Нет, чинится в коде"| fix4["Orchestrator: fix task, план снова in_progress"]
    fix4 --> agentLoop
```

При `versioning.mode = release-train` между «Spec Merge» и «Готов к merge» стоит Release Finalization Gate.

## Этапы подробнее

### Этап 0. Создание плана (Orchestrator)

Что делает Orchestrator:

1. **Читает уроки** из `docs/lessons-learned.md` и логов свежих планов — чтобы не повторять известных ошибок.
2. **Понимает scope** задачи: что делаем, чего НЕ делаем, кто пользователь результата, behavioral это или нет.
3. **Декомпозирует на задачи**: один агент = одна зона ответственности. Зависимости через `depends_on`. Лимит задач плана задан в `.install-config.yml` (`limits.max_tasks_per_plan`, сейчас 8); proposal может выделить срезу больше — `Task budget` в handoff, до 16. Не помещается — несколько планов.
4. **Создаёт ветку** `plan/<YYYY-MM-DD-id>` от base branch.
5. **Копирует шаблон** из `agent-plans/_template_v3/` и заполняет:
   - `00-overview.md` — цель, базовая уверенность (5 ключевых предусловий, все ≥7/10)
   - `00-checklist.md` — Requirements Delta (для behavioral), общие проверки, проверки по агентам
   - `state.json` — статусы, агенты, гейты
   - `NN-<имя>.md` для каждого агента — с обязательной секцией SELF-CHECK
6. **Прогоняет три раунда критики в две волны** (каждый раунд — отдельный readonly-субагент):
   - Волна 1, параллельно: **Раунд A** (Test Strategist) — есть ли тесты для всех новых фич? **Раунд B** (strict review) — что плохо в плане как целом?
   - Волна 2, по плану с правками первой волны: **Раунд C+D** — можно ли выполнить каждую задачу без угадывания и согласованы ли задачи между собой (имена, контракты, селекторы)?
7. **Делает initial commit** и говорит пользователю: «План готов, запускай Plan Executor».

Подробнее про раунды — [planning-rounds.md](planning-rounds.md).

**Когда план готов к исполнению:**

- Структура валидна (проверяется навыком `$plan-structure-validator`)
- Все три раунда выполнены
- В `CRITIQUE.md` нет незакрытых критичных проблем (🔴)
- Базовая уверенность в `00-overview.md` — все оценки ≥7/10
- Задач не больше лимита плана (правило И7: по умолчанию 8 либо бюджет среза из proposal)

### Этап 1. Исполнение задач (Plan Executor)

Plan Executor берёт задачи из `state.json.agents[]` в порядке `priority` и `depends_on`:

1. Для каждой задачи открывает соответствующий `NN-<имя>.md`.
2. Вызывает агента: `Роль <имя>: выполни задачу из @agent-plans/<plan>/NN-<имя>.md`.
3. Дожидается ответа агента. Агент сам коммитит свою работу — только файлы задачи, одним или несколькими коммитами. Финальный ответ **должен** содержать блок `## ✅ Self-Check Report`. Если нет — просит дополнить.
4. Запускает Task Reviewer: `Роль task-reviewer: проверь задачу @agent-plans/<plan>/NN-<имя>.md`.
5. Если Task Review вернул `BLOCKER`/`HIGH` или `NEEDS_FIX`, Plan Executor возвращает findings assignee и повторяет Task Review после исправлений (исправление — новый коммит агента).
6. Если в отчёте typecheck/lint/build упали — Plan Executor запускает цикл исправления (см. этап 3).
7. Если всё ок — Plan Executor сам перепроверяет задачу: `node scripts/mc-plan.mjs verify-task <plan> <task-id>`. Команда смотрит diff всех коммитов задачи (от её старта до `HEAD`) и выбирает профиль:
   - изменён код — полный `echo "N/A — commands.typecheck не задан в .install-config.yml"`, `echo "N/A — commands.lint не задан в .install-config.yml"`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release` (единственный полный прогон по задаче: исполнитель гоняет только таргетные проверки своего пакета);
   - изменена только документация — lint и проверка plan-артефактов; остальное откладывается до Verification Gate, а тесты, которые читают изменённые документы, запускаются сразу.
8. Все exit 0 → задача `done`: `node scripts/mc-plan.mjs task-complete …` обновляет `state.json` и `log.md` одной командой и записывает hash всех коммитов задачи. Сам Plan Executor коммитит только артефакты плана и то, что появилось после его собственных команд (например, lock-файл или автоформат после проверок).
9. Если хоть одна команда fail — автономный цикл исправления.

### Этап 2. Финальная проверка (QA Engineer)

Запускается, когда все задачи `done`:

1. **Pre-проверки**:
   - И1: нет ли `console.log` / `debugger` в staged-коммитах? (enforced git-хуком `pre-commit` на каждом коммите)
   - И4: пересобраны ли затронутые модули перед E2E?
   - И11: статус в чеклисте совпадает со `state.json.status`? (enforced хуком `validate-plan-artifacts`)
2. **Общие проверки**: typecheck, lint, build, unit tests — все зелёные.
3. **Функциональные проверки** по каждому агенту (из `00-checklist.md`).
4. **E2E-сценарии**: правило И2 — прогонять **полный** suite, не подвыборку. Если что-то ранее зелёное стало красным — это регрессия и блокер.
5. **Runtime smoke checks** — curl на health URL и т.п.
6. **Итог**: PASS / FAIL / INCOMPLETE с уверенностью ≥7/10.
7. При PASS обязательно фиксируется git commit hash (правило И13) — чтобы можно было определить, нужно ли перепроверять, если впоследствии что-то изменилось.

### Этап 3. Цикл исправления (если что-то fail)

Создаёт **только Orchestrator** (не Plan Executor сам):

```text
Plan Executor: что-то упало
       ↓
Plan Executor: commit состояния + помечает затронутые гейты устаревшими
       ↓
Plan Executor: вызывает субагента Orchestrator
       ↓
Orchestrator: анализирует root cause через $systematic-debugging
       ↓
Orchestrator: создаёт C<N>-NN-<имя>.md и добавляет задачу в state.json.agents[]
       ↓
Plan Executor: продолжает цикл исправления
```

Подробнее — [fix-cycle-workflow.md](fix-cycle-workflow.md).

### Этап 4. Review Gate

После Verification PASS Plan Executor сам запускает readonly-субагента `critique-reviewer`:

> `Роль critique-reviewer: проведи ревью @agent-plans/<plan>/review.md`

Зачем отдельный субагент? Контролирующая роль должна работать в независимом контексте, а не симулироваться внутри Plan Executor. Это снижает риск самоподтверждения: исполнитель не проверяет собственную работу тем же контекстом.

Ревью двухфазное:
- **Phase 1: соответствие спецификации** — если каждая задача уже принята независимым Task Review, проверяется ветка целиком (`git diff` от `state.json.base_branch`) против Requirements Delta, а для планов без Delta — против Definition of Done и acceptance criteria задач: требования выполнены итоговой системой, стыки модулей согласованы, временных костылей не осталось. Иначе — поштучно: задачи и Deliverables действительно реализованы? Ревьюер не читает Self-Check Report исполнителей (blind diff review). Phase 1 = FAIL — Phase 2 не запускается, общий вердикт FAIL.
- **Phase 2: качество кода** — поиск проблем категорий BLOCKER / HIGH / MEDIUM / LOW.

Если Review Gate `FAIL|INCOMPLETE`, Plan Executor передаёт structured findings субагенту Orchestrator. Тот создаёт задачу цикла исправления, затронутые гейты помечаются как устаревшие, затем заново запускаются Verification Gate и Review Gate.

### Этап 5. Закрытие плана (правило И3 — обязательные уроки)

Перед тем как поставить `status = "closed"`, Plan Executor проверяет:

- Все задачи `done`
- Все verification.status = `pass`
- Verification Gate = pass
- Review Gate = pass
- И13 подтверждает, что Verification/Review не устарели после latest relevant commit
- `git status --porcelain` пустой (если нет — спрашивает пользователя)
- В `log.md` заполнена секция `Lessons Learned` (минимум одна запись на каждое значимое падение или открытие)
- Уроки уровня HIGH и CRITICAL перенесены в `docs/lessons-learned.md`

Если всё ок — обновляет `state.json.status = "closed"` и `metrics.completed_at`.

После закрытия порядок один: Proposal Archive Gate (Plan Executor) → гейт обновления спецификаций (Architect, только behavioral) → Release Finalization Gate (только `release-train`) → мердж.

Plan Executor сообщает пользователю:
- Если behavioral → «вызови Architect для гейта обновления спецификаций перед мерджем»
- Если non-behavioral → «можно мерджить» (при `release-train` — после Release Finalization)

### Этап 6. Гейт обновления спецификаций (только для behavioral)

Это делается **после** закрытия плана (`status = closed`) и Proposal Archive Gate, **до** Release Finalization Gate и мерджа ветки: `release finalize` сам сливает ветку и ставит тег, поэтому правки спек должны попасть в неё раньше.

Architect:
1. Читает Requirements Delta из `00-checklist.md`.
2. Сливает дельту в `docs/specs/<домен>/spec.md` (создаёт файл, если его не было) и сверяет затронутые `docs/design-specs/**` с кодом (`$design-specifications` § Спека описывает текущее поведение).
3. Проверяет внутреннюю консистентность спек и отсутствие маркеров будущего/прошлого состояния (`! rg -n "вводится план|До мержа|приведено к коду|Прежний текст" docs/specs docs/design-specs`).
4. Обновляет `state.json.gates.spec_merge.status = "pass"`.

Если гейт не проходит, путь зависит от того, где чинится расхождение:

- **В спеке** (Delta неполна или противоречит действующей спеке, код менять не нужно) — Architect правит спеку сам; когда это продуктовый выбор, задаёт пользователю один вопрос. Цикл исправления не создаётся.
- **В коде** (реализация не соответствует Delta) — Architect записывает `gates.spec_merge = fail` и возвращает пользователю описание расхождений. Пользователь вызывает Orchestrator, тот создаёт цикл исправления с источником `spec_merge`: план возвращается в `in_progress`, Verification Gate и Review Gate проходятся заново, после повторного закрытия Architect запускает гейт ещё раз.

Для non-behavioral планов этот гейт = `not_applicable`.

## Сквозной конвейер в Codex

Для полного цикла proposal → plan → execution → Spec Merge → локальная интеграция используй `$proposal-pipeline`. Главный агент читает регламент текущей стадии, передаёт отдельные задания именованным профилям и принимает артефакты после их отчёта. Порядок запуска и evidence описаны в `$subagent-gate`.

Проверяй поддержку инструментов и хуки текущей сессии. Незавершённый запуск или отсутствующий журнал оставляет соответствующий гейт открытым.

## Метрики, которые ведутся

В `state.json.metrics`:

- `started_at`, `completed_at` — когда начал/закончил
- `fix_cycle_count` — сколько раз пришлось исправлять
- `verification_attempts` — сколько раз QA Engineer прогонялся
- `review_attempts` — сколько раз ревьюер ходил
- `total_commits` — сколько коммитов в плане

Счётчик, дошедший до лимита (`limits.max_fix_cycles`, сейчас 3), — сигнал, что что-то фундаментально не так. Plan Executor останавливается с human escalation вместо бесконечного autonomous loop; следующий цикл команда `mc-plan fix-cycle` создаёт только с дословным подтверждением пользователя.

## Полезные навыки

- `$plan-structure-validator` — валидация структуры плана
- `$plan-artifacts-updater` — переходы состояния плана через CLI `scripts/mc-plan.mjs` (state.json / checklist / log одной командой)
- `$environment-prep-checker` — pre-flight проверки
- `$agent-workflow-checklist` — правила чеклиста + И-гейты
- `$dev-rounds-loop` — контракт исполнителя: Pre-Brief → Implement → Validation → Self-Check
- `$fix-cycle-creation` — создание задач цикла исправления
- `$verification-before-completion` — требование свежих доказательств перед claim done
- `$proposal-pipeline` — сквозной контролёр `proposal → plan → execution → Spec Merge → merge`

## Дополнительные документы

- [principles.md](principles.md) — принципы проектирования, которые этот цикл исполняет, и критерий допуска сложности
- [planning-rounds.md](planning-rounds.md) — детали четырёх раундов критики
- [confidence-protocol.md](confidence-protocol.md) — про «Уверенность: X/10»
- [fix-cycle-workflow.md](fix-cycle-workflow.md) — структура циклов исправления
- [lessons-learned-loop.md](lessons-learned-loop.md) — как накапливаются и используются уроки
- [project-profile.md](project-profile.md) — настройки конкретно твоего проекта (заполняется при установке)
