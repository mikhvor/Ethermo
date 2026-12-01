---
name: receiving-code-review
description: How to handle review feedback in workflow v3 with Phase 1/2 review model and evidence-based responses.
---

# Receiving Code Review (v3)

Отвечай на review findings техническим evidence, не performative agreement.

## Review Model

Ревью — двухфазное:

1. **Phase 1: Spec Compliance** (blocking)
2. **Phase 2: Code Quality** (BLOCKER / HIGH / MEDIUM / LOW), только после Phase 1 PASS

Основные артефакты:

- `review.md` — основное ревью плана
- `CRITIQUE.md` — критика плана (до исполнения)
- `C<N>-CRITIQUE.md` / `C<N>-REVIEW.md` — fix cycles

## Response Protocol

Для каждого замечания:

1. **Понять** точный concern и затронутый scope.
2. **Выбрать действие:**
   - Accept and fix
   - Accept concern, fix differently with rationale
   - Push back with evidence
3. **Verify** свежим output (тесты / команды / runtime checks).
4. **Document** разрешение в соответствующем review артефакте.

## Evidence Standard

- Включай command/test evidence для каждого resolved критичного issue.
- Используй current-session verification evidence (см. `$verification-before-completion`).
- Избегай generic claims вроде «всё хорошо» без specifics.
- Каждый ответ заканчивай уверенностью: `(Уверенность: X/10, <обоснование>)`.

## Pushback Rules

Push back только с техническим обоснованием:

- Цитируй conflicting spec behavior
- Покажи failing/passing output
- Предложи safer alternative

**Запрещено:**
- Push back без evidence («не согласен» без объяснения)
- Игнорировать BLOCKER замечания
- Защищать код «по умолчанию» (review — это helpful feedback, не атака)

## Формат ответа на ревью

В `review.md` (или комментарием к PR):

```markdown
## Response to Review

### BLOCKER #1: <краткое описание замечания ревьюера>
- **Action:** Fixed
- **Commit:** <hash>
- **Evidence:**
  - "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error: exit 0
  - <runtime check если применимо>
- **Уверенность:** (Уверенность: 9/10, прошёл свежий test suite)

### HIGH #2: <краткое описание>
- **Action:** Push back
- **Rationale:** <почему не согласен / есть другой подход>
- **Evidence:** <ссылка на spec / failing alternative>
- **Уверенность:** (Уверенность: 8/10, по docs/specs/<X>)

### MEDIUM #3: <краткое описание>
- **Action:** Accepted as tech debt
- **Tracked:** <ссылка на issue или log.md секцию Improvements>
- **Уверенность:** (Уверенность: 7/10, текущий scope не позволяет)
```

## Integration

- Для post-review фиксов в autonomous workflow Plan Executor вызывает Orchestrator Subagent по `$fix-cycle-creation`; assignee выполняет только назначенный `C<N>-NN-*` task.
- Используй `$verification-before-completion` перед claim closure.
- Все BLOCKER/HIGH должны быть resolved с evidence перед обновлением `state.json.gates.review.status = "pass"`.

## Gate Status Update

Исполнитель не закрывает Review Gate самостоятельно после исправлений:

- Если Review Gate уже `fail`, исправления идут через Orchestrator fix cycle или явно назначенный Executor flow.
- После исправления BLOCKER/HIGH нужен fresh Verification Gate при code/behavior changes и повторный Review Gate через `critique-reviewer` Subagent/clean context.
- Assignee может обновить response/evidence в `review.md`, но не выставляет `gates.review.status = "pass"`.
- Если reviewer finding оказался неверным, assignee пишет pushback с evidence; финальное решение всё равно принимает reviewer/human через Review Gate.

## Autonomous Fix-Cycle Response

Когда задача является `C<N>-NN-*`:

1. Ссылайся на stable finding id (`RG-001`, `VG-001`, ...).
2. Исправляй только scope fix-cycle task.
3. В Self-Check Report покажи команду, которая воспроизводила failure, и свежий PASS.
4. Не меняй `gates.review` или `gates.verification` сам; Plan Executor перезапустит gates после task review/per-agent verification.
