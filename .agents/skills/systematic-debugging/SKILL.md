---
name: systematic-debugging
description: Four-phase debugging process with root cause first. Use when fixing bugs, analyzing Fix Cycle failures, or breaking infinite loops. Iron Law: NO FIXES WITHOUT ROOT CAUSE INVESTIGATION FIRST.
---

# Systematic Debugging

Структурированный процесс поиска и исправления багов. **Не предлагай и не реализуй фиксы, пока root cause не определён.**

## Iron Laws

**NO FIXES WITHOUT ROOT CAUSE INVESTIGATION FIRST.**

Ты должен пройти Phase 1 (опционально Phase 2–3) перед написанием любого фикса. Предложение фикса «попробовать» или «который может сработать» без evidence root cause нарушает это правило.

**3-CYCLE LIMIT WITHOUT CODE EXECUTION.**

Если ты прошёл 3 цикла рассуждений (читал код, строил гипотезы, планировал) без запуска хотя бы одной команды — СТОП. Обязательный следующий шаг: гипотеза → минимальный тест → запуск. Бесконечные рассуждения без выполнения кода = признак зависания.

Перед выдвижением гипотезы: сначала `grep`/`glob` фактическое сообщение об ошибке в коде. Не смешивай разные сообщения об ошибке в одну гипотезу.

---

## Rationalizations (and Counters)

| Rationalization | Counter |
|---|---|
| «Давайте просто попробуем этот фикс» | Случайные фиксы тратят время и могут ввести новые баги. Investigate first. |
| «Это, вероятно, исправит» | «Вероятно» — не evidence. Trace failure to root cause. |
| «Я видел эту ошибку раньше» | Контекст отличается. Confirm root cause для *этого* падения. |
| «Сообщение об ошибке говорит, что не так» | Сообщения часто указывают на симптомы. Trace backward к триггеру. |
| «Я исправлю и посмотрю, пройдут ли тесты» | Это debugging by trial. Сформируй гипотезу и протестируй её минимально first. |
| «Нет времени на investigation» | Фикс без root cause ведёт к рецидиву и большей потере времени. |
| «Дай мне ещё подумать про эти 1400 строк» | 3 циклов без запуска кода — СТОП. Запусти минимальный тест прямо сейчас. |
| «Я знаю ошибку, не нужен grep» | Сначала `grep '<error message>'` в коде — убедись, что ищешь нужное место. |

---

## Red Flag Thoughts

Если ты ловишь себя на одной из этих мыслей, **остановись и переключись на investigation**:

- «Давайте просто попробуем…»
- «Это должно исправить»
- «Я применю фикс и запущу тесты»
- «Stack trace достаточно, я знаю что делать»
- «Я уже знаю проблему» (без re-reading логов/evidence)
- «Ещё один фикс и сработает»

---

## Four-Phase Process

### Phase 1: Root Cause Investigation (MANDATORY)

**Goal:** собрать evidence. Никаких фиксов пока.

1. **Reproduce** — запусти failing команду или сценарий. Зафиксируй полный output.
2. **Read the error** — полное сообщение, stack trace, file:line. Не скимай.
3. **Trace backward** — от error site следуй call stack или data flow к оригинальному триггеру. См. [Root Cause Tracing](#root-cause-tracing) ниже.
4. **Gather evidence** — логи, env state, input data, который вызвал падение.
5. **Document** — запиши: «Root cause: X because Y (evidence: Z).»

**Output:** чёткое заявление root cause с evidence и (Уверенность: ≥7/10). Только тогда proceed.

### Phase 2: Pattern Analysis (RECOMMENDED)

**Goal:** классифицировать падение и проверить known patterns.

1. **Classify** — config error / logic error / integration error / environment error.
2. **Similar issues** — проверь `docs/lessons-learned.md`, или Fix Cycle history для похожих падений.
3. **Scope** — это влияет на один path или много? Один сервис или multiple?

**Output:** classification и любые релевантные предыдущие уроки.

### Phase 3: Hypothesis and Testing (RECOMMENDED)

**Goal:** валидировать root cause минимальными изменениями перед full fix.

1. **Hypothesis** — «Если root cause — X, то Y должно изменить behavior как Z.»
2. **Minimal test** — добавь log, guard, или мелкое assertion. Запусти failing сценарий.
3. **Confirm or reject** — если результат соответствует Z, root cause подтверждён. Если нет, вернись к Phase 1.

**Output:** confirmed root cause (или revised hypothesis).

### Phase 4: Implementation (ПОСЛЕ Phases 1–3)

**Goal:** исправить root cause, не симптом.

1. **Fix at the source** — обработай root cause там, где он originates.
2. **Defense in depth (опционально)** — добавь validation на entry point, business logic, или environment по необходимости. См. [Defense in Depth](#defense-in-depth).
3. **Verify** — перезапусти failing команду и связанные тесты. Дай fresh output как evidence.
4. **Document** — в `log.md` plan-а или Fix Cycle: что было root cause и как исправлено.

---

## Root Cause Tracing

Trace bug **назад** от падения к оригинальному триггеру:

1. **Failure site** — где manifestируется ошибка? (exception line, failed assertion.)
2. **Caller** — что вызвало этот код? С какими аргументами?
3. **Data source** — откуда пришли эти аргументы/данные? (API, DB, user input, env.)
4. **Trigger** — какое действие или условие первым ввело bad state? (отсутствующий env var, неправильный type passed in.)

**Пример:**

- Error: `Cannot read property 'id' of undefined` at `<file>:42`.
- Caller: `<Component>` получил `<entity>` как prop.
- Data source: Parent грузит `<entity>` из `GET /api/<entities>/:id`.
- Trigger: API возвращает 200 с `{}` когда entity удалён; client не handle-ит empty.

**Root cause:** Server возвращает 200 с empty body для удалённой entity; client допускает, что всегда есть `entity.id`. Fix at source: API должен возвращать 404 для удалённой entity, или client должен handle missing entity. (Уверенность: 9/10, репрод стабильный)

---

## Defense in Depth

После нахождения root cause, можешь добавить validation на нескольких слоях, чтобы тот же класс багов было сложнее reintroduce:

| Layer | Пример |
|---|---|
| **Entry point** | Validate request body/query в API handler. |
| **Business logic** | Check invariants перед apply state change. |
| **Environment** | Guard на required env vars at startup. |
| **Debug instrumentation** | Log или assert when entering invalid state (dev only). |

Не добавляй слои **вместо** исправления root cause. Сначала fix cause, затем добавляй guards если полезно.

---

## Когда использовать этот skill

- **Fix Cycle создан** — при исправлении проблемы из Fix Cycle используй этот процесс. См. `$fix-cycle-creation`.
- **Infinite loop (та же ошибка повторяется)** — когда та же ошибка появляется после «фиксов», остановись и сделай полный Phase 1–3. См. `$agent-recovery-procedures`.
- **Любой нетривиальный баг** — когда падение не очевидно из сообщения об ошибке.

---

## Integration

- **Fix Cycle:** при создании или исполнении Fix Cycle, агенты следуют systematic debugging перед реализацией фиксов. Ссылка на этот skill в Fix Cycle инструкциях.
- **Recovery:** при breaking infinite loop, используй root cause tracing и этот 4-фазный процесс вместо очередного ad-hoc фикса.
- **Common Dev Rules:** Debugging секция в `docs/ai-system/codex/roles/common-dev-rules.md` ссылается на этот skill.

## Additional Resources

- Fix Cycle: `$fix-cycle-creation`
- Recovery: `$agent-recovery-procedures`
- Verification: `$runtime-verification`, `$verification-before-completion`
- Confidence: `docs/ai-system/codex/rules/confidence-protocol.md`
