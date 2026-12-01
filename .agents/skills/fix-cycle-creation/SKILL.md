---
name: fix-cycle-creation
description: Create and manage fix cycles in workflow v3 using dedicated cycle task files.
---

# Fix Cycle Creation

Создание fix cycle после per-agent, Task Review, Verification Gate, Review Gate, Spec Merge Gate или Release Finalization Gate failure.

## Owner

Только **Orchestrator** создаёт fix-cycle artifacts. Plan Executor НЕ создаёт fix cycle самостоятельно: он вызывает `governor-orchestrator` Subagent со structured failure handoff и продолжает execution loop после `status=created`.

## Триггер

```
[Plan Executor: per-agent/task-review/VG/RG/release-finalization FAIL]
       ↓
[Plan Executor: commit state + loop guards]
       ↓
[Plan Executor: вызывает Orchestrator Subagent]
       ↓
[Orchestrator: создаёт fix cycle и инвалидирует affected gates (Шаг 5.1)]
```

Spec Merge Gate идёт после закрытия плана, поэтому его FAIL приходит не от Plan Executor: Architect записывает `gates.spec_merge = fail` и отдаёт payload пользователю, тот вызывает Orchestrator с `Source gate: spec_merge` (`architect.md` § Если Spec Merge Gate FAIL).

## И9 — Classify Before Creating

Перед созданием `C<N>` классифицируй finding:

| Ситуация | Действие |
|---|---|
| Per-agent verification fail | Создать fix cycle |
| Task Review BLOCKER/HIGH после assignee attempts | Создать fix cycle или вернуть `needs_investigation` |
| Verification Gate FAIL/INCOMPLETE из-за scope-регрессии | Создать fix cycle |
| Review Gate Phase 1 FAIL или BLOCKER/HIGH без accepted deferral | Создать fix cycle |
| Spec Merge Gate FAIL: код не соответствует Requirements Delta | Создать fix cycle (план переоткрывается, Шаг 5.1) |
| Spec Merge Gate: расхождение чинится в спеке | НЕ создавать fix cycle — правит Architect внутри гейта |
| `release verify` FAIL на Release Finalization Gate | Создать fix cycle (план переоткрывается, Шаг 5.1) |
| Enhancement / polish без failing requirement | НЕ создавать fix cycle; записать deferred improvement в `log.md` |
| Неподтверждённая гипотеза | Сначала root cause investigation, затем решение |

Fix cycle не является backlog для новых идей. Он существует только для восстановления failed gate / failed requirement.

## Алгоритм создания fix cycle

### Шаг 0: Анализ root cause

Применяй `$systematic-debugging`:
- Phase 1: Root cause investigation (mandatory)
- Phase 2: Pattern analysis
- Phase 3: Hypothesis testing

**Без подтверждённого root cause НЕ создавай fix cycle.**

### Шаг 1: Определи cycle number

```bash
node scripts/mc-plan.mjs status <plan>   # строка «fix cycles: N/M» → новый цикл C<N+1>; M — лимит (limits.max_fix_cycles)
```

### Шаг 2: Определи приоритет

| Severity | Когда применять |
|---|---|
| **BLOCKER** | Полностью блокирует план; данные / security / runtime crash |
| **HIGH** | Серьёзный риск; функциональная регрессия |
| **MEDIUM** | Несоответствие требованию, но workaround есть |

### Шаг 3: Скопируй template

```bash
cp agent-plans/_template_v3/_agent-fixcycle-template.md \
   agent-plans/<plan>/C<N>-NN-<agent>.md
```

### Шаг 4: Заполни fix cycle task file

Заполни секции:

- **Cycle:** C<N>
- **Assignee:** <agent> (тот же, что делал оригинальную задачу, если проблема в его зоне)
- **Priority:** BLOCKER | HIGH | MEDIUM
- **Status:** TODO

- **Problem:** symptom + failing command + error output
- **Root Cause:** что вызвало (с уверенностью ≥7/10)
- **Scope of Fix:** files to change, constraints (что НЕ трогать)
- **Acceptance Criteria:** конкретные, проверяемые
- **Verification Commands:** включая команду, воспроизводившую баг

### Шаг 5: Зарегистрируй цикл в state.json

Одна команда — после того как task-файлы `C<N>-NN-<agent>.md` созданы и заполнены:

```bash
node scripts/mc-plan.mjs fix-cycle <plan> --source <per_agent|task_review|verification|review|spec_merge|release_finalization> --task NN-<agent> [--task NN-<agent>=<assignee> …] [--chain] [--product-change] [--user-quote <подтверждение пользователя>]
```

- `--user-quote` — только для цикла сверх `limits.max_fix_cycles`: дословный ответ пользователя из human decision Plan Executor. Без него команда отклонит такой цикл; с ним запишет цитату в `metrics.fix_cycle_overrides` и `log.md`.
- `--task` — по одному на задачу цикла, в порядке root cause (сначала причина); `=<assignee>` — если исполнитель не совпадает с именем в файле; `--chain` — каждая следующая задача зависит от предыдущей.
- Команда увеличивает `metrics.fix_cycle_count`, добавляет записи `agents[]` (`cycle: C<N>`, `task_review.required = true`, integer `priority`), сбрасывает гейты (Шаг 5.1) и пишет запись в `log.md` — либо отклоняет переход, ничего не записав (например, если task-файла нет). Не правь `state.json` через `jq`.

**Версия на fix cycle не меняется (1.18.0).** `state.json.app_version.current` и version-файл проекта остаются прежними: число циклов живёт только в `metrics.fix_cycle_count` и в строке `Fix-циклов: N` changelog. Для плана с `schema_rev: 2` hook `validate-plan-artifacts` блокирует patch, отличный от `0`. Открытый план, созданный до 1.18.0 (без `schema_rev: 2`), с уже поднятым patch: версию не откатывай и дальше не поднимай.

**При `versioning.mode = release-train`:** root версия бампается один раз на Release Finalization Gate (`$release-lifecycle`). Fix cycle не трогает root version-файл; если fix меняет target из `release-targets.json`, добавь/обнови соответствующую запись в `state.json.release.versionTargets[]`.

### Шаг 5.1: Инвалидация affected gates (выполняет команда по `--source`)

Единственный исполнитель инвалидации — Orchestrator, вызывающий `fix-cycle`; Plan Executor не продолжает VG/Review, пока задачи цикла не выполнены.

- `--source verification`: `gates.verification.status = "incomplete"` и `gates.review.status = "pending"`.
- `--source review`: `gates.review.status = "incomplete"` (если не `fail|incomplete`); с `--product-change` (fix меняет product code/behavior) — также `gates.verification.status = "incomplete"`.
- `--source per_agent|task_review`: гейты не трогаются — финальные VG/Review не могут быть PASS до выполнения fix-cycle task.
- `--source spec_merge` (план уже `closed`, behavioral): `status = "in_progress"`, `metrics.completed_at = null`, `gates.verification.status = "incomplete"`, `gates.review.status = "pending"`, `gates.spec_merge.status = "pending"`; после цикла Plan Executor заново проходит VG, Review Gate, закрытие (Шаг 6) и Proposal Archive (Шаг 7), затем Architect повторяет Spec Merge Gate. У плана с `gates.spec_merge = "not_applicable"` команда отклоняет переход.
- `--source release_finalization` (план уже `closed`): `status = "in_progress"`, `metrics.completed_at = null`, `gates.verification.status = "incomplete"`, `gates.review.status = "pending"`, `gates.release_finalization.status = "pending"`, пройденный `gates.spec_merge` — снова `pending` (код изменится, спеку сверяют заново); после цикла Plan Executor заново проходит VG, Review Gate, закрытие (Шаг 6), Proposal Archive и `release prepare --write` + `verify` (Шаги 7–8) — `prepare` пересчитает `state.json.release.preparedAt/baseCommit/…`.

### Шаг 6: Запись в log.md

Запись о создании цикла (источник, задачи, сброшенные гейты) пишет команда `fix-cycle`. Root cause, причина и уверенность — в секциях `Problem` и `Root Cause` task-файла цикла; отдельный блок в `log.md` не нужен.

### Шаг 7: Commit

```bash
git add agent-plans/<plan>/
git commit -m "plan: add fix cycle C<N> for <plan-id>"
```

### Шаг 8: Structured output для Plan Executor

```text
status: created | blocked | needs_investigation
cycle_id: C<N>
created_task_files:
  - agent-plans/<plan>/C<N>-NN-<agent>.md
state_agents_updated: true
gates_invalidated:
  - <verification|review|spec_merge|release_finalization>
root_cause_confidence: <X>
next_executor_action: execute_fix_cycle_tasks | human_decision | gather_evidence
```

### Шаг 9: Re-verification ownership

После исполнения fix cycle:

- Per-agent verification выполняет Plan Executor.
- Verification Gate повторно выполняет QA Engineer; вердикт записывает Plan Executor командой `mc-plan gate`, она же считает попытку в `metrics.verification_attempts`.
- Review Gate FAIL возвращается через Orchestrator/fix-cycle path; reviewer не исправляет и не закрывает собственные findings.

## Fix cycle artifacts

- `C<N>-NN-<agent>.md` — task file fix cycle (обязательно)
- `C<N>-CRITIQUE.md` — критика fix cycle (опционально, если нужен Round B повторно)
- `C<N>-REVIEW.md` — ревью fix cycle (опционально)

## Когда создавать `C<N>-CRITIQUE.md`

Если:
- Fix cycle большой (трогает >2 файлов)
- Есть архитектурные решения
- Связан с security или data integrity

Применяй `$strict-code-review` к плану fix cycle перед исполнением.

## Запрещено

- Создавать fix cycle Plan Executor-ом (только Orchestrator)
- Создавать fix cycle без добавления task в `state.json.agents[]`
- Создавать fix cycle без подтверждённого root cause (нарушение `$systematic-debugging` Phase 1)
- Создавать fix cycle для enhancement, который не связан с failed requirement/gate
- Создавать fix cycle без обновления `state.json.metrics.fix_cycle_count`
- Создавать цикл сверх лимита без дословного решения пользователя (подставлять свой текст в `--user-quote`)
- Менять `app_version.current` или version-файл проекта на fix cycle (число циклов — только `metrics.fix_cycle_count`)
- Бампать root version-файл на fix cycle при `versioning.mode = release-train` (root бампается только на Release Finalization Gate)
- Оставлять stale `gates.verification.status = "pass"` или `gates.review.status = "pass"` после relevant fix-cycle diff
- Делать fix без воспроизводимого failing command (как же будет verify)
- Помечать fix cycle done без passing verification (включая команду, ранее воспроизводившую баг)
