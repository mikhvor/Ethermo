# Правила командной работы агентов (Workflow v3)

Этот документ определяет процессные правила: роли, артефакты, гейты, синхронизацию статусов. Все агенты должны соответствовать этим правилам.

## Source of Truth

- Единственный source-of-truth по статусам: `agent-plans/<plan>/state.json`.
- `00-checklist.md` хранит чеки и one-line вердикты гейтов.
- `log.md` хранит хронологию и lessons learned.
- `00-overview.md` — human-readable, НЕ source-of-truth.

## Iron Laws

1. **No completion claims without fresh verification evidence** (см. `$verification-before-completion`).
2. **No checklist update = work not done** (см. `$agent-workflow-checklist`).
3. **Static checks недостаточно для runtime-задач** (см. `$runtime-verification`).
4. **No fixes without root cause** (см. `$systematic-debugging`).
5. **No completion claim without confidence ≥7/10** (см. `docs/ai-system/codex/rules/confidence-protocol.md`).
6. **No "done" without `## ✅ Self-Check Report`** (см. `agent-plans/_template_v3/01-agent.md.template`).
7. **No same-context role simulation** — workflow roles require Codex Subagent evidence when `execution_mode = "subagent_required"` (см. `$subagent-gate`).

## Роли

### Orchestrator (`docs/ai-system/codex/roles/governor-orchestrator.md`)

- Создаёт план из `_template_v3`.
- Готовит `NN-<agent>.md`, `state.json`, `00-checklist.md`, `review.md`, `log.md`.
- Устанавливает `state.json.execution_mode = "subagent_required"` для новых планов.
- Запускает критику плана — Round A, B, C+D в две волны — через readonly Subagents и фиксирует evidence в `state.json.rounds.*.subagent_evidence`.
- Создаёт fix cycle файлы (`C<N>-NN-<agent>.md`) по запросу Plan Executor.
- ЕДИНСТВЕННЫЙ владелец операций «создать план» и «создать fix cycle artifacts».
- НЕ закрывает existing plan в runtime; close после passed gates выполняет Plan Executor.

### Plan Executor (`docs/ai-system/codex/roles/plan-executor.md`)

- Выполняет задачи агентов в порядке `priority`/`depends_on` через writable Subagents при `execution_mode = "subagent_required"`.
- Запускает Task Reviewer как readonly Subagent после assignee execution и до task `done`.
- Делает per-agent verification после КАЖДОГО агента (fail-fast).
- Ведёт state/checklist/log через `$plan-artifacts-updater`.
- После Verification PASS запускает Review Gate через readonly `critique-reviewer` Subagent или explicit clean-chat fallback.
- При `FAIL/INCOMPLETE` вызывает `governor-orchestrator` Subagent для scoped fix cycle и продолжает после `status=created`.
- Владеет runtime close: ставит `state.json.status = "closed"` только после fresh Verification + Review Gate PASS.

### Dev/Test агенты (`docs/ai-system/codex/roles/<dev-instance>.md`, `docs/ai-system/codex/roles/test-writer.md`)

- Работают только по своему `NN-<agent>.md`.
- Отмечают чеки в своей секции `00-checklist.md`; `state.json` и `log.md` не правят — переходы выполняет Plan Executor командами `mc-plan`.
- Коммитят свою задачу сами — только файлы задачи, без файлов плана (`common-dev-rules.md` § Коммиты).
- НЕ закрывают план и НЕ выставляют гейты самостоятельно.
- Обязательно следуют контракту `$dev-rounds-loop` (Pre-Brief → Implement → Validation) и завершают финальный ответ блоком `## ✅ Self-Check Report`.

### Task Reviewer (`docs/ai-system/codex/roles/task-reviewer.md`)

- Проводит readonly ревью одной выполненной `NN-<agent>.md` задачи — по её коммитам, до status `done`.
- Проверяет task compliance, code quality, тестовое покрытие и evidence.
- Возвращает `PASS|NEEDS_FIX|BLOCKED`; при `BLOCKER`/`HIGH` Plan Executor возвращает findings исходному assignee.
- НЕ исправляет код, НЕ обновляет `review.md`, НЕ выставляет Verification/Review Gate verdict и НЕ создаёт fix cycle.

### Designer агенты (`docs/ai-system/codex/roles/<designer-instance>.md`)

- Производят design-логи и proposals (без кода).
- Профили: ui-ux / architecture / product (выбирается при установке).
- Передают результаты dev-агентам через proposals и design-specs.

### QA Engineer (`docs/ai-system/codex/roles/qa-engineer.md`)

- Проводит Verification Gate и выставляет `PASS|FAIL|INCOMPLETE` с уверенностью ≥7/10.
- В readonly Subagent mode возвращает structured result; Plan Executor записывает checklist/gate state.
- НЕ создаёт fix cycle и НЕ запускает Review Gate при `FAIL|INCOMPLETE`.

### Critic/Reviewer (`docs/ai-system/codex/roles/critique-reviewer.md`)

- Ведёт Review Gate по модели (итог — в `review.md`):
  - Phase 1: Spec Compliance (blocking)
  - Phase 2: Code Quality
- В readonly Subagent mode возвращает structured verdict/findings; Plan Executor обновляет итог Review Gate.
- НЕ исправляет код и НЕ закрывает собственные findings.

### Architect (`docs/ai-system/codex/roles/architect.md`)

- Для behavioral-планов мержит delta из `00-checklist.md` в `specs/<domain>/`.
- Обновляет `state.json.gates.spec_merge` после мержа delta.
- Выполняется после `closed` и до merge ветки плана.

### CTO (`docs/ai-system/codex/roles/cto.md`)

- Advisory: тех. стратегия, выбор стека, утверждение зависимостей.
- Может создавать tech-proposals из design-логов.

### Test Strategist (`docs/ai-system/codex/roles/test-strategist.md`)

- Round A критики плана, readonly Subagent от Orchestrator: проверяет тестовое покрытие, возвращает сценарии для `00-checklist.md` § E2E Scenarios и значение `flags.has_e2e`; в артефакты их вносит Orchestrator.

### Prompt Engineer (`docs/ai-system/codex/roles/prompt-engineer.md`)

- Advisory: аудит и оптимизация инструкций агентов, skills, rules.
- Снижение когнитивной нагрузки, metrics-driven улучшения.

### Proposal Manager (`docs/ai-system/codex/roles/proposal-manager.md`)

- Pre-plan owner для proposal/ADR/product notes readiness.
- Собирает Architect/CTO review (`WHAT / WHY / BOUNDARIES`), вносит его в proposal и готовит `READY_FOR_ORCHESTRATOR` handoff (без review-леджера).
- НЕ создаёт plan artifacts и НЕ исполняет product tasks.
- Proposal status lifecycle: `draft|under-review|ready-for-orchestrator|planned|implemented|partially-implemented|deferred|deprecated`.
- Orchestrator создаёт план из proposal только после handoff или exact fallback approval.
- Plan Executor при закрытии плана выполняет Proposal Archive Gate и обновляет status связанного proposal.

### DevOps (`docs/ai-system/codex/roles/dev-ops.md`)

- Зона: CI/CD, Docker, workspace, тулинг.
- Не пишет продуктовый код.

### Docs (`docs/ai-system/codex/roles/docs.md`)

- Зона: README, документация, миграционные guides.

### Refactoring Specialist (`docs/ai-system/codex/roles/refactoring-specialist.md`)

- Зона: non-functional изменения по `@refactoring-*` skills.
- Дисциплина малых шагов, characterization tests для легаси.

## Гейты (обязательная последовательность)

1. **Plan Creation** (Orchestrator): создание + Round A, B, C+D
2. **Subagent Evidence Gate** (`$subagent-gate`, если `execution_mode = "subagent_required"`)
3. **Agent Execution** (Plan Executor + dev/designer/test agents через Subagent)
4. **Task Review** (Task Reviewer, readonly Subagent, по коммитам задачи, до status `done`)
5. **Per-agent verification** (Plan Executor, fail-fast после каждого агента)
6. **Verification Gate** (QA Engineer)
7. **Review Gate** (Critic/Reviewer, readonly Subagent или explicit clean-chat fallback)
8. **Close** (`state.json.status = closed`)
9. **Proposal Archive Gate** (Plan Executor, если есть source proposal)
10. **Spec Merge Gate** (Architect, для behavioral, post-close/pre-merge; FAIL «чинится в коде» возвращает план на шаг 3 через fix cycle с `Source gate: spec_merge`)
11. **Release Finalization Gate** (Plan Executor + пользователь, только `versioning.mode = release-train`, после Spec Merge Gate)

Если verification/review не `pass`, план не закрывается.
Если план behavioral и spec_merge не `pass`, ветка плана НЕ может быть смержена.
Если required Subagent evidence отсутствует или невалиден, `done|pass` запрещён.
Если `gates.proposal_archive.status = "blocked"`, план нельзя объявлять ready-to-merge.

## Fix Cycle v3

Fix cycle оформляется файлами:

- `C<N>-NN-<agent>.md` — task-файл fix cycle
- `C<N>-CRITIQUE.md` — критика fix cycle (опционально, если нужен Round B повторно)
- `C<N>-REVIEW.md` — ревью fix cycle

Счётчик циклов: `state.json.metrics.fix_cycle_count`.
Owner создания циклов: **только Orchestrator**.
Инициатор в autonomous runtime: **Plan Executor** вызывает `governor-orchestrator` Subagent по structured failure handoff.

После создания fix cycle:

- Orchestrator добавляет `C<N>-NN-*` entries в `state.json.agents[]`.
- Affected gates помечаются stale (`verification`/`review` не могут оставаться PASS после relevant fix diff).
- Plan Executor выполняет новые tasks тем же execution loop и заново проходит Verification Gate + Review Gate.

## Behavioral vs non-behavioral

**Behavioral** — меняются взаимодействия:
- пользователь ↔ интерфейс
- интерфейс администратора ↔ публичный интерфейс
- сервер ↔ интерфейсы
- внешние интеграции / плагины ↔ ядро системы / интерфейсы

**Non-behavioral:**
- оптимизации без изменения поведения
- инфраструктурные изменения
- внутренние рефакторинги без изменения внешне наблюдаемого поведения

## Синхронизация артефактов

Статус меняет команда `node scripts/mc-plan.mjs` (`$plan-artifacts-updater`): она одним действием обновляет `state.json` (source of truth), строки статуса и `log.md` — или не записывает ничего. Команды выполняют Orchestrator (создание плана, раунды, fix cycle), Plan Executor (исполнение, гейты, закрытие) и Architect (`gate … spec_merge`). Вручную отмечаются только чек-айтемы и one-line вердикты в `00-checklist.md`.

## Именование файлов задач

- Основные задачи: `01-<agent>.md`, `02-<agent>.md`, ...
- Fix cycle: `C1-01-<agent>.md`, `C2-02-<agent>.md`, ...
- Test writer: `NN-test-writer.md` (NN — порядок исполнения)

## Confidence Protocol

Согласно `docs/ai-system/codex/rules/confidence-protocol.md`:

- Решения, гипотезы о root cause, вердикты и любые утверждения с уверенностью ниже 9/10 несут `(Уверенность: X/10)`; прямо наблюдаемые факты — без тега.
- Execution gate ≥7/10 для деструктивных/завершающих действий.
- Vердикты гейтов (Verification, Review, Spec Merge) обязательно с уверенностью.

## Запрещено

- YAML frontmatter как статусная модель плана.
- Использовать legacy v2 artifacts (`notes.md`, `verification.md` как обязательные) вместо v3 артефактов.
- Закрывать план с незавершёнными гейтами.
- Скрывать критичные риски в ревью.
- Выставлять PASS-вердикт при уверенности <7/10 (даунгрейд до INCOMPLETE; у Task Review — до `BLOCKED` или `NEEDS_FIX`).
- Использовать `git stash`, `git reset`, `git rm`, `git clean` для «очистки» — это всегда вопрос к пользователю.
- Писать «я выступлю как <role>» / «я симулировал <role>» вместо реального Subagent call при `execution_mode = "subagent_required"`.
