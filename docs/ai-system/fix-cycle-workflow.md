# Что делать, когда сломалось — цикл исправления

Цикл исправления — это управляемый повтор работы, который запускается, когда что-то пошло не так в плане. Например, упали тесты после работы агента, или финальная проверка нашла проблемы.

Это нормальная часть процесса. Один-два цикла исправления могут появиться даже в хорошо продуманном плане. Когда число циклов дошло до лимита (`limits.max_fix_cycles` в `.install-config.yml`, сейчас 3), Plan Executor останавливается с human escalation, потому что дальше высок риск бесконечного цикла; следующий цикл команда создаёт только с дословным подтверждением пользователя.

## Кто создаёт цикл исправления

**Только Orchestrator.** Plan Executor НЕ создаёт артефакты цикла исправления сам: он вызывает `governor-orchestrator` как отдельного субагента со structured failure handoff и продолжает после `status=created`.

Это разделение ответственности: Plan Executor исполняет и координирует рабочий цикл, Orchestrator проектирует задачи исправления. Если Executor начнёт сам создавать `C<N>-NN-*`, это рекурсия и потеря дисциплины.

## Когда запускается

```
Plan Executor: что-то упало (per-agent, Task Review, Verification Gate, Review Gate
               или Release Finalization Gate)
       ↓
Plan Executor: фиксирует состояние, проверяет loop guards
       ↓
Plan Executor: вызывает субагента Orchestrator
       ↓
Orchestrator: анализирует root cause через $systematic-debugging
       ↓
Orchestrator: создаёт C<N>-NN-<имя>.md, добавляет задачу в state.json.agents[]
              и помечает затронутые гейты устаревшими (единственный исполнитель
              инвалидации — $fix-cycle-creation § Шаг 5.1)
       ↓
Plan Executor: продолжает цикл исправления
```

Два гейта идут уже после закрытия плана — Spec Merge Gate (Architect) и Release Finalization Gate. Если расхождение на них чинится только в коде, цикл возвращает закрытый план в работу: статус снова `in_progress`, Verification Gate и Review Gate проходятся заново, затем план закрывается повторно. После FAIL на Spec Merge Gate Orchestrator вызывает пользователь — с описанием расхождений, которое вернул Architect.

## Файлы цикла исправления

| Файл | Обязательность | Описание |
|---|---|---|
| `C<N>-NN-<имя>.md` | Обязательно | Задача цикла исправления |
| `C<N>-CRITIQUE.md` | Опционально | Если нужен Round B повторно (для крупных исправлений) |
| `C<N>-REVIEW.md` | Опционально | Если нужно отдельное ревью цикла исправления |

`<N>` — номер цикла (`C1`, `C2`, ...). Каждый цикл инкрементирует `state.json.metrics.fix_cycle_count`.

## Алгоритм создания

См. также навык `$fix-cycle-creation` для пошаговых команд.

### Шаг 0: Найди реальную причину

Это **обязательный** шаг — без подтверждённого root cause НЕ создавай цикл исправления. Используй `$systematic-debugging` Phase 1.

Без анализа причины ты попадёшь в **infinite loop**: будешь чинить симптомы, а корень проблемы будет создавать новые симптомы.

```
Root cause: <X> because <Y> (evidence: <Z>)
Уверенность: (Уверенность: ≥7/10, обоснование)
```

### Шаг 1: Определи номер цикла

```bash
node scripts/mc-plan.mjs status <plan>   # строка «fix cycles: N/M» → новый цикл C<N+1>; M — лимит
```

### Шаг 2: Определи приоритет

| Priority | Когда |
|---|---|
| **BLOCKER** | Полностью блокирует план; данные / security / runtime crash |
| **HIGH** | Серьёзный риск; функциональная регрессия |
| **MEDIUM** | Несоответствие требованию, но workaround есть |

### Шаг 3: Скопируй шаблон

```bash
cp agent-plans/_template_v3/_agent-fixcycle-template.md \
   agent-plans/<plan>/C<N>-NN-<имя>.md
```

### Шаг 4: Заполни задачу

Обязательные секции:
- **Cycle:** `C<N>`
- **Assignee:** тот же агент, что делал оригинальную задачу (если проблема в его зоне)
- **Priority:** BLOCKER | HIGH | MEDIUM
- **Status:** TODO
- **Problem:** симптом + команда, которая упала + вывод ошибки
- **Root Cause:** что именно вызвало (с уверенностью ≥7/10)
- **Scope of Fix:** какие файлы менять, что НЕ трогать
- **Acceptance Criteria:** конкретные, проверяемые
- **Verification Commands:** включая команду, которая воспроизводила баг
- **`## ⛔ SELF-CHECK`** (полная секция из шаблона)

### Шаг 5: Зарегистрируй цикл в state.json

Одной командой, когда task-файлы цикла уже созданы:

```bash
node scripts/mc-plan.mjs fix-cycle <plan> --source <per_agent|task_review|verification|review|spec_merge|release_finalization> --task NN-<agent> [--task NN-<agent>=<assignee> …] [--chain] [--product-change] [--user-quote <подтверждение пользователя>]
```

`--user-quote` обязателен только для цикла сверх лимита. Команда увеличивает счётчик циклов, добавляет задачи исправления в `state.json.agents[]` (иначе Plan Executor их не увидит), помечает затронутые гейты устаревшими и пишет запись в `log.md` — либо отклоняет переход, ничего не записав:

- `--source verification`: `gates.verification.status = "incomplete"`, `gates.review.status = "pending"`.
- `--source review`: `gates.review.status = "incomplete"`; с `--product-change` (исправление меняет product code/behavior) — также `gates.verification.status = "incomplete"`.
- `--source spec_merge` и `--source release_finalization` (план уже `closed`): план возвращается в `in_progress`, `gates.verification.status = "incomplete"`, `gates.review.status = "pending"`, сам гейт-источник и пройденный Spec Merge Gate — `pending`.

Версия плана на цикле исправления не меняется.

### Шаг 6: Запись в log.md

Запись о создании цикла пишет команда `fix-cycle`. Причина и root cause с уверенностью — в секциях `Problem` и `Root Cause` task-файла цикла.

### Шаг 7: Commit + structured output для Plan Executor

```bash
git add agent-plans/<plan>/
git commit -m "plan: add correction cycle C<N> for <plan-id>"
```

Ответ Plan Executor:

```text
status: created | blocked | needs_investigation
cycle_id: C<N>
created_task_files:
  - agent-plans/<plan>/C<N>-NN-<имя>.md
state_agents_updated: true
gates_invalidated:
  - verification
  - review
root_cause_confidence: <X>
next_executor_action: execute_fix_cycle_tasks | human_decision | gather_evidence
```

## После исполнения цикла исправления

1. Plan Executor запускает per-agent verification на `C<N>-NN-<имя>.md`
2. Если PASS — снова запускается **Verification Gate** (с проверкой И13: изменились ли релевантные файлы после VG-коммита)
3. Если PASS — снова запускается **Review Gate** через независимого субагента `critique-reviewer`
4. Если FAIL — Plan Executor снова вызывает субагента Orchestrator, пока не сработает escalation guard

## Антипаттерны

### Создание цикла исправления Plan Executor-ом

**Запрещено.** Только Orchestrator. Это разделение ответственности.

### Исправление без подтверждённой root cause

Без `$systematic-debugging` Phase 1 (с уверенностью ≥7/10) — НЕ создавай цикл исправления. Иначе попадёшь в бесконечный цикл «починили симптом → вылез другой симптом → починили его → вылез первый снова».

### Исправление без воспроизводимой failing команды

Если ты не можешь воспроизвести баг — ты не сможешь проверить, что фикс работает. Сначала воспроизведение, потом фикс.

### Цикл исправления без обновления `metrics.fix_cycle_count`

Эта метрика важна для:
- Триггера эскалации (лимит `limits.max_fix_cycles` исчерпан → нужен human/root-cause review)
- Анализа закрытого плана (сколько итераций потребовалось)

### Помечать цикл исправления done без verification

Команда, которая ранее воспроизводила баг, должна теперь проходить (exit 0). Если не проходит — фикс не работает, как бы хорошо ни выглядел код.

## Эскалация при многократных циклах

| Cycle | Действие |
|---|---|
| с 1-го по 3-й (`limits.max_fix_cycles`) | Нормально |
| следующий | Plan Executor ставит `blocked`/human escalation: нужен анализ паттерна, возможно re-planning или разбиение плана. `mc-plan fix-cycle` создаёт такой цикл только с `--user-quote <дословное подтверждение пользователя>` и записывает его в `metrics.fix_cycle_overrides` и `log.md` |

Эскалация при лимите — не вопрос «разрешить ещё один цикл?». Plan Executor
предлагает минимум три опции: разрешить исключительный цикл; **вывести
компонент из scope** (закрыть план без него, компонент — отдельным планом,
а если это код фреймворка — через `$framework-feedback`); остановить план.

Отдельный сигнал: если два цикла подряд касаются одного и того же модуля, а
Verification Gate при этом каждый раз проходит и падает только Review Gate —
проблема почти наверняка в scope (компонент не должен был быть в этом плане)
или в критериях ревью (см. `critique-reviewer.md` § Phase 2 — привязка к
спеке и модели угроз), а не в качестве кода. Не создавай следующий цикл, пока
этот вопрос не задан пользователю явно.

См. навык `$agent-recovery-procedures` § Escalation Levels.

## Связь с циклом извлечения уроков (правило И3)

При закрытии плана — каждый цикл исправления с приоритетом **BLOCKER** или **HIGH** должен оставить запись в `log.md § Lessons Learned`:

```markdown
### Technical Notes

- **Цикл исправления C2 (HIGH):** root cause был X. Будущие планы должны учитывать Y. (Уверенность: 9/10)
```

И уроки уровня **HIGH/CRITICAL** переносятся в `docs/lessons-learned.md` при закрытии (см. [lessons-learned-loop.md](lessons-learned-loop.md)).

## Главное

Цикл исправления — это **не неудача**, это нормальная часть итеративного процесса. Главное:

1. Сначала root cause, потом фикс (без этого — бесконечный цикл)
2. Воспроизводимая failing команда обязательна
3. Только Orchestrator создаёт артефакты цикла исправления
4. Уроки из цикла исправления обязательно сохраняются для будущих планов

## Ссылки

- Навык: `$fix-cycle-creation` — пошаговые команды
- Шаблон: `agent-plans/_template_v3/_agent-fixcycle-template.md`
- Workflow: [workflow.md](workflow.md) § Этап 3
- Восстановление: [agent-recovery-procedures](../skills/agent-recovery-procedures/SKILL.md) — для бесконечных циклов
- Отладка: [systematic-debugging](../skills/systematic-debugging/SKILL.md) — для root cause
