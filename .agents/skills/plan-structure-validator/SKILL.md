---
name: plan-structure-validator
description: Validate workflow v3 plan structure and required artifacts. Use when creating a new plan or before execution.
---

# Plan Structure Validator

Валидация, что план следует v3 структуре и готов к исполнению.

## Required Files

Папка плана должна содержать:

- `00-overview.md`
- `state.json`
- `00-checklist.md`
- `review.md`
- `log.md`
- `CRITIQUE.md` (Round B и Round C+D — единый артефакт с секциями; состав по версиям — правило 6)
- Один или больше `NN-<agent>.md` файлов

Опционально:

- `_agent-fixcycle-template.md`
- `C<N>-NN-<agent>.md`
- `C<N>-CRITIQUE.md`, `C<N>-REVIEW.md`

## Validation Rules

1. `00-overview.md` — plain markdown (без YAML frontmatter).
2. `state.json` — source-of-truth для статусов и гейтов.
3. `00-checklist.md` содержит:
   - `Requirements (Delta)` (для behavioral)
   - General checks
   - Functional checks by agent
   - E2E scenarios
   - One-line gate verdicts
4. `log.md` содержит секции `Entries` и `Lessons Learned`.
5. Agent tasks следуют `NN-<agent>.md` naming и содержат `## Cross-Agent Context` (shared_files, owner, non-owner whitelist) И обязательную секцию `## ⛔ SELF-CHECK`.
6. `CRITIQUE.md` существует и содержит секции: Round B, Round C+D (у планов до 1.18.0 без `schema_rev: 2` — Round B, Round C, Round D).

## state.json Minimum Checks

- `version` (= "v3")
- `plan`, `status`, `branch`, `base_branch`, `created`, `updated`
- `proposal_path` (`null` или path к source proposal)
- `proposal_implementation_scope` (`full|partial|not_applicable|already_archived`)
- `flags.has_e2e` (boolean, ставится Test Strategist на Round A)
- `execution_mode` для новых планов:
  - `subagent_required` (default для новых планов)
  - `legacy_exempt` (только для open-планов, созданных до rollout; требует reason + audit fields)
  - `user_approved_same_context` (требует exact approval quote и запись в `log.md`)
- `execution_mode_set_by`, `execution_mode_set_at`
- `schema_rev` (`2` у планов из текущего шаблона; отсутствует у планов до 1.18.0)
- `rounds.round_a|round_b|round_cd.subagent_evidence` (у планов до 1.18.0 — `round_c` и `round_d` вместо `round_cd`)
- `agents[]` с `id`, `file`, `assignee`, `status`, `verification`
- `agents[].execution_evidence`
- `agents[].task_review` для новых планов из обновлённого `_template_v3/state.json`
- `agents[].task_review.subagent_evidence`
- `agents[].verification.round_log` — deprecated с 1.16.0, допускается `null` или отсутствие
- `gates.verification`, `gates.review`, `gates.spec_merge`
- `gates.proposal_archive`
- `gates.release_finalization` (`not_applicable` для `versioning.mode != release-train`; иначе `pending|pass|blocked`, обязателен `pass` перед ready-to-merge — см. `$release-lifecycle`)
- `gates.verification.subagent_evidence`, `gates.review.subagent_evidence`
- `metrics.fix_cycle_count`, `metrics.total_commits`, `metrics.verification_attempts`, `metrics.review_attempts`

## Execution Mode Validation

Новые планы должны проходить проверку:

```bash
jq -e '
  def nonempty_string: type == "string" and length > 0;
  def exact_approval:
    . == "разрешаю выполнить этот план без субагентов" or
    . == "execute this plan without subagents";
  (.execution_mode == "subagent_required" and (.execution_mode_set_by | nonempty_string) and (.execution_mode_set_at | nonempty_string))
  or
  (.execution_mode == "legacy_exempt" and (.execution_mode_reason | nonempty_string) and (.execution_mode_set_by | nonempty_string) and (.execution_mode_set_at | nonempty_string))
  or
  (.execution_mode == "user_approved_same_context" and (.execution_mode_approval_quote | exact_approval) and (.execution_mode_set_by | nonempty_string) and (.execution_mode_set_at | nonempty_string))
' agent-plans/<plan>/state.json
```

Если `execution_mode` отсутствует:

- Новый план: VALIDATION FAIL.
- Existing open plan: BLOCKED до решения пользователя (`subagent_required`, `legacy_exempt`, exact same-context approval).
- Closed plan: не мигрировать ретроактивно.

## Subagent Evidence Validation

Для `execution_mode = "subagent_required"` required evidence валиден только если:

- `required = true`
- `mode = "subagent"`
- `status = "completed"` для завершённых lifecycle steps
- `summary` — непустая строка
- `fallback_approved_by_user = false`

Поля для проверки:

- `rounds.*.subagent_evidence`
- `agents[].execution_evidence`
- `agents[].task_review.subagent_evidence`
- `gates.verification.subagent_evidence`
- `gates.review.subagent_evidence`

Missing/empty evidence блокирует `round complete`, `agents[].status = "done"` и `gates.*.status = "pass"`.

## Proposal Archive Validation

Если `proposal_path != null`, то:

- `proposal_implementation_scope` должен быть `full|partial|already_archived`;
- `gates.proposal_archive.status` должен быть `pending|pass|deferred|blocked` до close и `pass|deferred|not_applicable` после close;
- при `proposal_implementation_scope = "full"` proposal должен быть перенесён в `docs/proposals/implemented/` до ready-to-merge communication;
- при `partial` proposal остаётся активным, а `gates.proposal_archive.status = "deferred"` с notes.

Если `proposal_path = null`, `gates.proposal_archive.status = "not_applicable"`.

## SELF-CHECK Presence Check

Проверяются только task-файлы: `NN-<agent>.md` и `C<N>-NN-<agent>.md`. `00-overview.md` и `00-checklist.md` — не задачи, секции `SELF-CHECK` в них нет.

```bash
PLAN=agent-plans/<plan>
# Должно быть пусто (все task-файлы содержат SELF-CHECK)
for f in "$PLAN"/[0-9][0-9]-*.md "$PLAN"/C[0-9]*-[0-9][0-9]-*.md; do
  case "${f##*/}" in 00-*) continue ;; esac
  [ -e "$f" ] || continue
  grep -q "SELF-CHECK" "$f" || echo "$f"
done
```

Если цикл напечатал хоть один файл — VALIDATION FAIL.

## И7 — Plan Size Limit

**Правило:** базовых задач в плане не больше его лимита — `limits.max_tasks_per_plan` (сейчас 8) либо `state.json.task_budget.max_tasks`, если срезу выделен бюджет в handoff proposal (не выше 16). Fix cycles (`C<N>-NN-<agent>.md`) не считаются.

**Enforcement:** считает и сравнивает hook, своей копии лимита у навыка нет.

```bash
PLAN=agent-plans/<plan>
node scripts/mc-plan.mjs status <plan>                                   # строка «tasks: N/M» — задач и лимит
node .mission-control/hooks/validate-plan-artifacts.mjs --check "$PLAN"            # превышение — ошибка «И7»
# task-файлов столько же, сколько базовых задач в state.json (00-* — не задачи)
ls "$PLAN"/[0-9][0-9]-*.md 2>/dev/null | grep -vc '/00-[^/]*$'
```

Число task-файлов не совпало с N из `status` — VALIDATION FAIL (задача без файла или файл без записи в `agents[]`). Задан `task_budget` — проверь, что у него есть `reason` и `source` (путь к proposal с `Task budget` в handoff).

## Failure Policy

Если хоть один required файл или правило не выполнено:

- Помечай validation как FAIL
- Перечисли точные missing items
- Останови plan execution до исправления

## Output Format

```markdown
## Plan Structure Validation
- Result: PASS | FAIL
- Missing files: [...]
- Invalid fields: [...]
- Execution mode: PASS | FAIL | LEGACY_BLOCKED
- Subagent evidence: PASS | FAIL | NOT_REQUIRED
- Naming issues: [...]
- SELF-CHECK missing in: [...]
- И7 status: PASS | FAIL (count: N, limit: M; task budget: yes | no)
- Notes: [...]
- Уверенность валидации: (Уверенность: X/10)
```
