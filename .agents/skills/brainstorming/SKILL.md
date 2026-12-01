---
name: brainstorming
description: Structured approach for design and planning discussions. Use when exploring options, creating plans, or making design decisions. Ask one question at a time, explore 2-3 approaches, validate in small sections.
---

# Brainstorming

Структурированный подход для design-обсуждений и создания планов. Снижает неопределённость и избегает прыжков к реализации до валидации дизайна.

## Принципы

1. **One question at a time** — задавай один чёткий вопрос и жди ответа. Не объединяй несколько design-выборов в одно сообщение.
2. **Explore 2–3 approaches** — перед коммитом к решению, кратко обозначь 2–3 варианта (например, A: do X, B: do Y, C: do Z) с pros/cons. Затем выбери или сузь.
3. **Present design in small, validated sections** — разбивай дизайн на малые части. Презентуй одну часть, получи подтверждение или коррекцию, переходи к следующей. Не дампи полный дизайн за один раз.
4. **No implementation before validation** — не начинай писать tasks или код, пока релевантная часть дизайна не согласована или не валидирована (с пользователем или с success criteria плана).
5. **Confidence на каждом решении** — оценивай свою уверенность по выбору и явно отмечай, что требует подтверждения.

## When to Use

- **Orchestrator creating a plan** — при анализе запроса пользователя и декомпозиции на задачи: уточняй один аспект за раз, рассматривай несколько high-level подходов, фиксируй структуру плана малыми шагами.
- **Architect discussing design** — при предложении архитектуры или API изменений, презентуй малыми секциями и валидируй каждую перед движением дальше.
- **CTO discussing tech choices** — при выборе зависимости / стека: обязательно 2–3 альтернативы с trade-offs.
- **Любой агент исследующий опции** — когда есть несколько валидных способов реализации, перечисли 2–3 подхода с trade-offs перед коммитом.

## Output format для brainstorming session

```markdown
## Brainstorm: <topic>

### Вопрос 1: <конкретный вопрос>

**Контекст:** <почему этот вопрос важен>

**Опции:**

#### Option A: <название>
- **Описание:** <что это>
- **Pros:** ...
- **Cons:** ...
- **Уверенность в работоспособности:** (Уверенность: X/10)

#### Option B: <название>
... (аналогично)

#### Option C: <название>
... (аналогично)

**Жду твой выбор перед переходом к следующему вопросу.**
```

После ответа пользователя — переходи к следующему вопросу.

## Anti-patterns

- Asking multiple unrelated questions in one message.
- Proposing a single solution without considering alternatives.
- Writing a long design document without intermediate checkpoints.
- Starting implementation (or task breakdown) before the design for that part is validated.
- Заявлять «лучший вариант» без сравнения с (Уверенностью: X/10).

## Integration

- **Governor/Orchestrator** — во время создания плана (анализ, декомпозиция, task assignment).
- **Designer agents** — во время дизайн-сессий (см. `designer-agent.template.md`).

## Additional Resources

- Orchestrator: `docs/ai-system/codex/roles/governor-orchestrator.md`
- Workflow: `docs/ai-system/workflow.md`
- Principles (критерий допуска сложности при сравнении вариантов): `docs/ai-system/principles.md`
- Confidence: `docs/ai-system/codex/rules/confidence-protocol.md`
