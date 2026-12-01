---
name: subagent-gate
description: Запуск именованных субагентов Codex и доказательства их выполнения для критики плана, задач исполнителей, Task Review, QA, Review Gate и циклов исправления.
---

# Subagent Gate

## Контракт

- При `execution_mode: subagent_required` запускай реального отдельного субагента Codex для каждой роли, требующей evidence. Передай имя зарегистрированного профиля, точный путь плана, роль, границы файлов, входные артефакты и формат результата.
- Запускай роли через инструменты субагентов текущей поверхности Codex. Передай зарегистрированное имя как `agent_type`, если схема запуска предоставляет этот параметр. Модель и параметры рассуждения наследуются от действующей конфигурации, если не настроены явно.
- Для Round A, B, C+D, Task Review, QA, Review Gate и Architect/CTO review назначай работу на чтение. Ревьюер возвращает отчёт текстом. Родитель запускает команды проверки, способные создать файлы, и обновляет артефакты. Субагенты наследуют разрешения родителя. Режим чтения здесь задаётся заданием роли.
- Исполнитель работает только в своей области. Отдельные ревью можно запускать параллельно. В одной рабочей копии запускай пишущие задачи с пересекающейся областью и операции со staging/коммитами последовательно.

## Execution Mode Routing

- `subagent_required` — режим новых планов.
- `legacy_exempt` — только для существующих открытых планов до появления поля. Заполни `execution_mode_reason`, `execution_mode_set_by`, `execution_mode_set_at`.
- `user_approved_same_context` — пользователь явно одобрил выполнение конкретного плана без субагентов. Запиши его дословную фразу «разрешаю выполнить этот план без субагентов» или «execute this plan without subagents» в `execution_mode_approval_quote` и применимые `approval_quote`.

Для существующего открытого плана без `execution_mode` запроси режим миграции до исполнения. При смене режима после Round A или старта исполнения запиши в `log.md` прежний и новый режим, источник решения, причину и применимую цитату. Для закрытых планов оставь исторические данные.

## Evidence Schema

| Этап | Поле | Профиль Codex |
|---|---|---|
| Round A | `rounds.round_a.subagent_evidence` | `test-strategist` |
| Round B | `rounds.round_b.subagent_evidence` | `strict-plan-reviewer` |
| Round C+D | `rounds.round_cd.subagent_evidence` | `task-executability-and-coherence` |
| Исполнение | `agents[].execution_evidence` | имя исполнителя |
| Task Review | `agents[].task_review.subagent_evidence` | `task-reviewer` |
| QA | `gates.verification.subagent_evidence` | `qa-engineer` |
| Review Gate | `gates.review.subagent_evidence` | `critique-reviewer` |

Для старых планов с раздельными Round C и D сверяй схему и `planning-rounds.md`. Сохраняй совместимый формат `state.json`.

```json
{
  "required": true,
  "mode": "subagent",
  "role": "task-reviewer",
  "subagent_type": "task-reviewer",
  "readonly": true,
  "status": "completed",
  "summary": "<отчёт вернувшегося субагента>",
  "fallback_approved_by_user": false,
  "approval_quote": null
}
```

Для `schema_rev: 2` валидатор сверяет завершённый evidence с записью хука в `<plan>/.subagent-audit.jsonl`. Дождись успешного завершения и вернувшегося отчёта, убедись в наличии записи и передай результат в `mc-plan`. При отсутствующей записи проверь доверие к проекту, состояние хуков и ветку плана. До устранения причины оставь evidence незавершённым. Идентификаторы и ссылки на транскрипты используй только для управления запуском. Журнал пишет хук.

## Prompt Templates

Начинай промт с `You are <role>.` и передавай путь к плану и соответствующему task-файлу. Имя профиля сопоставляется с аудитом; первая строка помогает распознать роль, если рантайм вернул описание вместо имени.

### Round A — Test Strategist

Use readonly Subagent:

```text
You are Test Strategist for workflow v3. Read plan folder <path>. Verify test coverage, E2E need, edge cases, missing test-writer task, and testability requirements. Return PASS/FAIL, missing scenarios, and required checklist/state changes. Do not edit files.
```

### Round B — Plan Critique

Use readonly Subagent:

```text
You are strict plan reviewer. Read <plan>/00-overview.md, 00-checklist.md, state.json, and task files. Find blockers, ambiguity, missing owners, missing verification, and cross-boundary risks. Check tasks against docs/ai-system/principles.md: flag concealment patterns (fallback-to-default on error, unbounded retry, swallowed errors, layers or helpers with no named problem they expose) by naming the violated line and a simplification; default severity MEDIUM. For every changed validator, schema, DTO, file format or public signature, check 00-overview.md § Blast-Radius Evidence: a repo-wide search for callers and data generators (scripts/, e2e/, fixtures, __tests__) and a decision per found ownership zone; a contract change without it is CRITICAL. Return findings by severity and exact plan patches needed. Do not edit files.
```

### Round C+D — Task Executability and Cross-Task Coherence

Wave 2: launch only after the Round A and Round B patches are committed. Use one readonly Subagent for all task files:

```text
You are Task Executability and Cross-Task Coherence reviewer. Read all task files of <plan> together, as patched after Round A and Round B. Part 1 — for each NN-<agent>.md, simulate execution and answer "can this task be executed without guessing?": identify missing context, impossible steps, wrong owner, unsafe commands, missing tests, dependency gaps, references that do not exist in the code; return one section per task file (or an explicit "no findings" with confidence). Part 2 — read the tasks as a system: shared files, dependency order, duplicate ownership, mismatched contracts and names, conflicting paths, orphan specs and acceptance criteria, inconsistent test ownership, has_e2e without a test-writer task. Return PASS/FAIL, findings by severity and required changes. Do not edit files.
```

Round A and Round B are wave 1: spawn two named profiles and wait for both reports, and apply their patches in one commit before wave 2.

### Task Execution

Use writable Subagent:

```text
You are <assignee>. Execute only <plan>/NN-<agent>.md. Follow task scope, run required checks, commit your work, return Self-Check Report (Pre-Brief, validation commands with exit codes, known limitations), changed files, commit hashes, commands with exit codes, and blockers. Do not close unrelated tasks.
Runtime rules:
- Commit your own work before you return: stage only the files of this task by explicit path (never `git add -A`, `git add .` or `git commit -a`), never plan files (leave your checklist and task-file edits uncommitted — Plan Executor commits them), one or more commits, a fix after Task Review is a new commit (no `--amend`). Leave no uncommitted changes in your files. If the pre-commit hook rejects the commit, fix the cause it names — never pass `--no-verify`.
- If you find someone else's uncommitted diff in your files, inspect it — do not overwrite it. Before committing, run `git log` to check that the same work has not already been committed by another instance.
- If an action asks for user approval and the approval does not come, stop: write to log.md what is waiting for approval and return with one question. Do not redo the same change through another tool (shell outside the sandbox, a different editor) — an approval prompt is the user's decision, not an obstacle.
- Do not install dependencies and do not use package-manager wrappers that may trigger an implicit install (`pnpm exec`/`pnpm run` after a manifest change, `npx`, `yarn dlx`); call tools via `./node_modules/.bin/<tool>` or the project's equivalent. If the task adds a dependency, edit the manifest and report it — Plan Executor runs the install. If a command is silent for 5 minutes or `node_modules/.bin` disappears — STOP and report.
- Before and after every long command (build, full test suite, E2E) write a one-line progress note so a silent run is not mistaken for a hang.
```

The parent Plan Executor must not edit task-owned product files while this subagent is running.

### Task Review

Use readonly Subagent after the assignee has committed the task and before status `done`:

```text
You are Task Reviewer. Read <plan>/NN-<agent>.md, relevant checklist entries and the current task diff (`git diff <agents[].base_commit>..HEAD`, plan directory excluded) first and form your findings; only then read the assignee summary/Self-Check Report and compare it with what you found. Use Роль task-reviewer:. Return PASS/NEEDS_FIX/BLOCKED, findings by severity, required assignee actions, and evidence checked. Do not write any files (including tmp/) or redirect output to files, update review.md, set gate verdicts, or create fix cycles — return everything as text.
```

### QA / Verification Gate

Use readonly Subagent:

```text
You are QA Engineer. Verify plan evidence, run or inspect required checks as allowed, confirm Subagent evidence exists for rounds and agents, and return structured VG result: verdict PASS/FAIL/INCOMPLETE, confidence, passed/failed scenarios, missing evidence, suspected owner task, affected requirements, and recommended root-cause investigation. Do not create fix cycles or launch Review Gate. Do not write any files (including tmp/) or redirect output to files — return everything as text.
```

### Review Gate

Use readonly Subagent in clean context:

```text
You are Critique Reviewer. Perform Phase 1 spec compliance and Phase 2 code quality review. Do not fix code. Review mode: if every state.json.agents[].task_review.verdict is "pass", review the branch as a whole (git diff <state.json.base_branch>...HEAD against Requirements Delta — or, when the plan has no Delta, against the Definition of Done in 00-overview.md and the task acceptance criteria — plus cross-module seams and leftover temporary code) instead of re-checking each task; otherwise review task by task. Blind diff review: do not read executors' Self-Check Reports; use the spec, the diff, facts from log.md and VG results. Return structured result: verdict PASS/FAIL/INCOMPLETE, confidence, phase_1, phase_2, findings with stable ids/severity/context/risk/recommended_fix/owner_task/confidence, fix_cycle_recommendation, and evidence_checked. Do not write any files (including review.md, state.json, tmp/) or redirect output to files — return everything as text.

Scope of BLOCKER/HIGH: only violations of requirements stated in the plan spec (00-overview.md, 00-checklist.md, task files) or reproducible functional defects; name the violated requirement in each finding. Threat model: an adversary with fewer rights than someone who can already write to the repo / run code locally — attacks requiring those rights are MEDIUM/LOW "out of threat model". Requirements absent from the spec are suggestions (MEDIUM/LOW), not blockers. Do not review framework-installed code outside the plan diff (.mission-control/hooks/**, scripts/release/**, .agents/skills/**). Previous fix cycles: <list closed finding ids>; if you raise a new HIGH on the same lines, say so explicitly.
```

### Fix-Cycle Creation Handoff

Use Orchestrator Subagent when Plan Executor has structured failure evidence:

```text
You are Governor Orchestrator in scoped fix-cycle mode. Read existing plan <path> and failure payload. Do not create a new plan and do not execute product-code fixes. If root cause confidence is >=7/10, create C<N>-NN-<agent>.md task files, append/update state.json.agents[], increment metrics.fix_cycle_count, invalidate affected gates, and return status=created with created files and next executor action. If evidence is insufficient, return needs_investigation with missing evidence.
```

## Join & Waiting

Дождись агента штатным механизмом ожидания Codex. При истечении интервала спроси состояние или направь уточнение через инструмент управления агентом, если запуск ещё активен. Учитывай его подтверждённые изменения, статус и отчёт. Перед повторным запуском пишущей роли подтверди завершение предыдущей и передай оставленные ею файлы, diff и результаты.

К концу шага у каждого обязательного агента должен быть возвращённый отчёт либо конкретный блокер. При недоступности инструментов субагентов, остановке агента без отчёта или сбое аудита держи гейт открытым. Зафиксируй причину в `log.md` и верни управление пользователю, если без его решения продвижение невозможно.

## Artifact Updates

Принимай результат через `$plan-artifacts-updater`. Свяжи summary с нужной ролью, обнови чеклист и `log.md` командой `mc-plan`, затем проверь план валидатором. У ревьюера остаётся право на независимый вердикт, а родитель отвечает за запись и переход.
