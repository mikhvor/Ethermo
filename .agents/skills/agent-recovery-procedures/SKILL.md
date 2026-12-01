---
name: agent-recovery-procedures
description: Agent deadlock detection, timeout handling, and escalation procedures. Use when agent stuck, infinite loop detected, or circular dependencies found. CRITICAL SAFETY SKILL.
---

# Agent Recovery Procedures

**CRITICAL:** Процедуры обработки failure-ов, deadlocks, timeouts, эскалаций.

## Failure Modes

1. **Stuck/Hung** — агент не прогрессирует
2. **Infinite Loop** — агент повторяет одно и то же действие
3. **Deadlock** — циклическая зависимость между агентами
4. **Timeout** — агент превышает time limit
5. **Invalid Output** — агент производит broken results
6. **Resource Exhaustion** — агент крашит систему

---

## Timeout Policies

| Operation | Warning | Hard Timeout | Action |
|---|---|---|---|
| Агент Codex | — | таймаут штатного ожидания | Проверь статус и журнал по `$subagent-gate` |
| Fix Cycle | 2 часа | 4 часа | Escalate to Orchestrator |
| Verification Gate | 45 min | 90 min | Abort, manual review |
| E2E test suite | 30 min | 60 min | Abort tests, investigate |
| Single E2E test | 2 min | 5 min | Abort test, investigate (flaky protocol — `$e2e-test-patterns`); `skip` не ставится |

### Progress Monitoring

Агент должен показывать прогресс каждые 10 минут:
- Checklist update
- Commit
- Terminal output
- File changes

При таймауте ожидания сверь состояние агента и рабочей копии по `$subagent-gate`. Перед запуском замены подтверди завершение прежнего агента.

---

## Detection

### Stuck Agent

**Indicators:**
1. No checklist updates >30 min
2. No commits >45 min
3. No file changes (`git status` unchanged)
4. Repeated error (same error 3+ times)
5. High CPU but no output

### Infinite Loop

```bash
git log --oneline codex/<plan-id> | head -20
```

Pattern oscillation:
```
abc1234 refactor(<scope>): change approach
def5678 refactor(<scope>): revert to original
ghi9012 refactor(<scope>): change approach again
↑ INFINITE LOOP
```

### Deadlock

```markdown
## A.md → Dependencies: B (waiting)
## B.md → Dependencies: A (waiting)
↑ DEADLOCK
```

---

## Recovery Procedures

### Procedure 1: Manual Interruption

1. Stop agent execution (Ctrl+C или cancel)
2. Check state: `git status`, `git diff`
3. Check checklist: что было последним шагом?
4. Decision tree:
   ```
   Есть частичная работа → агент-продолжатель с ней и диагностикой (`$subagent-gate` § Join & Waiting);
                           Plan Executor product-код сам не дописывает
   Работы нет или она идёт не туда → вернуть задачу Orchestrator: упростить или переназначить
   ```

### Procedure 2: Timeout Abort

```markdown
⏱️ Agent Timeout: <agent-name>

Сторож вернул TIMEOUT / STALL, тишина подтверждена.

Progress at timeout:
- Checklist: X% complete
- Last update: <timestamp>
- Last commit: <hash>

Options:
1. Агент-продолжатель с частичной работой
2. Abort, reassign task
3. Abort entire plan

User decision required.
```

### Procedure 3: Infinite Loop Breaking

1. **Stop** current attempt
2. **Analyze pattern** (см. detection выше)
3. **Root cause analysis** — обязательно через `$systematic-debugging`:
   - Trace bug **backward** от failure site → caller → data source → trigger
   - Document: «Root cause: X because Y (evidence: Z)» с уверенностью ≥7/10
4. **Defense in depth** (после фикса root cause):
   - Entry point validation
   - Business logic invariants
   - Environment guards
5. **Different approach** (НЕ повторяй ту же стратегию):
   - Используй `$local-history-management` чтобы найти стабильную версию
   - Rollback к checkpoint до loop (откат выполняет пользователь, см. Checkpoints)
   - Совершенно другое решение based on root cause
6. **Escalate** если не можешь сломать loop после 2 попыток

### Procedure 4: Deadlock Resolution

**Strategy A: Sequence (One First)**
- Один агент создаёт API spec FIRST (на основе допущений)
- Второй использует spec
- Iterate если нужно

**Strategy B: Mock/Stub**
- Web-агент создаёт UI с mock API responses
- Server-агент создаёт реальный API matching mocks
- Integration testing verifies match

**Strategy C: Simplify Dependencies**
- Identify минимально требуемое от каждого агента
- Каждый предоставляет минимум upfront
- Оба продолжают параллельно
- Полная интеграция позже

---

## Escalation Levels

### Level 1: Self-Recovery (0–30 min)

Агент сам:
- Перечитывает task
- Проверяет dependencies
- Ревьюит previous work
- Пытается другой подход

### Level 2: Plan Executor Intervention (30–60 min)

- Detect stuck/timeout
- Suggest checkpoint rollback
- Offer to simplify task
- Propose agent skip

### Level 3: Orchestrator Re-planning (60 min – 4 hours)

- Review entire plan
- Reassign agents
- Break task differently
- Create new sub-plan

### Level 4: Manual User Intervention (>4 hours)

- Review всех попыток
- Architectural decision
- Abort plan если нужно
- Hotfix если urgent

Формулировка вопроса пользователю (любой уровень): опции не расширяют scope
текущего плана. Всегда предлагай **«вывести компонент из scope»** (закрыть план
без него, компонент — следующим планом или через `$framework-feedback`, если
это код фреймворка) рядом с «ещё одна попытка» и «остановить». Если недостаёт
инструмента/режима фреймворка (release CLI, `versioning.mode`) — опция
«пользователь правит `.install-config.yml` и запускает `install.mjs --upgrade`,
план продолжается», а не «построим внутри плана».

### Level 5: Emergency Bypass (production)

См. `$emergency-response-workflow`.

---

## Decision Matrix

| Situation | Duration | Action | Escalate To |
|---|---|---|---|
| Agent no progress | до `STALL` / `TIMEOUT` сторожа | Wait | None |
| Сторож: `TIMEOUT` (агент жив) | — | Строка пользователю, перезапуск сторожа | Plan Executor |
| Сторож: `STALL`, тишина подтверждена | — | Продолжатель с частичной работой или reassign | Plan Executor → Orchestrator |
| Fix Cycle #1-2 | Any | Continue normal | None |
| Fix cycle сверх `limits.max_fix_cycles` | Any | Block autonomous loop, analyze pattern | Plan Executor + human |
| Deadlock detected | Any | Break dependency | Orchestrator |
| Plan fundamentally flawed | Any | Abort plan | User |
| Production incident | Any | Emergency hotfix | Emergency Response |

---

## Prevention

### Task Sizing

- Agent task: 30–45 min completion
- Break large tasks into smaller steps
- Каждый шаг verifiable (checkpoint)

**Антипаттерны:**
- «Refactor entire module» (слишком большой)
- «Fix all E2E tests» (unbounded)
- «Implement feature X» (слишком vague)

**Хорошие паттерны:**
- «Add <Component> with props X/Y/Z»
- «Create <endpoint> with validation»
- «Fix E2E test: <feature>.spec.ts timeout»

### Checkpoints

```bash
# Перед risky work
git tag checkpoint-before-refactor-$(date +%Y%m%d-%H%M)

```

Если stuck — откат к checkpoint выполняет пользователь: назови ему тег и что будет потеряно. Агенту `git reset --hard` запрещён безусловно — хук `git-guard` блокирует команду и при наличии разрешения в чате.

---

## Recovery Checklists

### Agent Stuck

- [ ] Check progress (checklist, commits, files)
- [ ] Determine completion %
- [ ] Есть частичная работа → агент-продолжатель (`$subagent-gate` § Join & Waiting)
- [ ] Работы нет или она идёт не туда → abort, reassign через Orchestrator
- [ ] Document, что пошло не так
- [ ] Update task для будущих случаев (simplify)

### Infinite Loop

- [ ] Identify loop pattern
- [ ] Stop current attempt
- [ ] Root cause через `$systematic-debugging` (Phase 1 mandatory)
- [ ] Different approach OR
- [ ] Rollback к checkpoint OR
- [ ] Escalate to Orchestrator

### Deadlock

- [ ] Identify circular dependency
- [ ] Choose strategy (Sequence / Mock / Simplify)
- [ ] Update task files
- [ ] Resume agents
- [ ] Verify нет нового deadlock

### Timeout

- [ ] Review что было completed
- [ ] Assess completeness (<30%, 30-70%, >70%)
- [ ] Decide: continue, abort, или simplify
- [ ] Update task sizing guidelines
- [ ] Complete или reassign

---

## Safety Rules

### Никогда (даже когда stuck)

- Commit broken code чтобы unblock
- Skip typecheck/build чтобы «двинуться вперёд»
- Merge план с known failures
- Удалять тесты, чтобы они «прошли»
- Bypass security checks для скорости

### Всегда

- Document, что пошло не так
- Update task sizing для будущих
- Save lessons learned
- Create checkpoint перед risky work
- Escalate, когда сторож вернул `STALL` / `TIMEOUT` и тишина подтверждена

---

## Дополнительные ресурсы

- Systematic Debugging: `$systematic-debugging` (root cause first, 4-phase process, tracing)
- Plan Lifecycle: `$plan-lifecycle-management` (Plan Abortion)
- Emergency Response: `$emergency-response-workflow` (Hotfix Procedures)
- Fix Cycle Creation: `$fix-cycle-creation`
- Local History: `$local-history-management` (rollback)
