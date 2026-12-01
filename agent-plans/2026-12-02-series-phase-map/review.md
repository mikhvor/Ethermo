# Review Gate

**Reviewer:** Critic/Reviewer
**Дата:** YYYY-MM-DD
**Plan:** <YYYY-MM-DD-short-description>

> Запускается только после Verification Gate = PASS, через readonly `critique-reviewer` Subagent или explicit clean-chat fallback.
> Двухфазный формат: Phase 1 (Spec Compliance) — blocking; Phase 2 (Code Quality) — после Phase 1 PASS.

---

## Phase 1: Spec Compliance (blocking)

Сверка реализации с task-файлами агентов (`NN-<agent>.md`).

| Agent Task | Compliant | Заметки |
|---|---|---|
| 01-<agent>.md | [ ] | - |
| 02-<agent>.md | [ ] | - |

**Phase 1 Verdict:** PASS | FAIL
**Уверенность:** (Уверенность: X/10, <обоснование>)

> Если Phase 1 = FAIL — Phase 2 не запускается. Финальный вердикт = FAIL. Возврат в Fix Cycle.

---

## Phase 2: Code Quality (только если Phase 1 = PASS)

### BLOCKER
- **RG-001** `<описание проблемы; ссылка на файл:строку; риск; предлагаемое исправление; owner task; уверенность>`

### HIGH
- <описание>

### MEDIUM
- <описание>

### LOW
- <описание>

**Phase 2 Verdict:** PASS | FAIL
**Уверенность:** (Уверенность: X/10, <обоснование>)

> BLOCKER в Phase 2 = FAIL. HIGH без обоснованного откладывания = FAIL. MEDIUM/LOW допустимы как техдолг.

---

## Финальный Review Verdict

**Verdict:** PASS | FAIL | INCOMPLETE
**Уверенность:** (Уверенность: X/10, <обоснование>)
**Subagent evidence:** `state.json.gates.review.subagent_evidence`
**Open BLOCKER/HIGH:** `<N>/<N>`
**Fix-cycle recommendation:** required | not_required | needs_investigation

**Действия для исполнителей:**
- См. `.agents/skills/receiving-code-review/SKILL.md` для обработки замечаний.
- Если verdict `FAIL|INCOMPLETE`, Plan Executor передаёт structured findings в `governor-orchestrator` для fix-cycle creation.
