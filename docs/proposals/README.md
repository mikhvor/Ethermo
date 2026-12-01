# Proposals

Папка для предложений (architecture / tech / ui-ux / product). После approval план создаётся через Orchestrator из утверждённого proposal.

## Структура имён

`<type>-<topic>.md` — например, `tech-redis-migration.md`, `ui-game-result-modal.md`.

## Lifecycle

1. `draft` → создан, обсуждается
2. `under-review` → готов к ревью (Critic / CTO / Architect)
3. `approved` → утверждён, можно создавать план
4. `implemented` → план закрыт, переносится в `implemented/`

## Связь с design log

Каждый proposal ссылается на породивший его design log (если был):

```markdown
**Related design log:** docs/design-log/YYYY-MM-DD-<topic>.md
```

## См. также

- `framework/skills/proposal-writing/SKILL.md` (если установлен)
- `framework/agents/cto.md` § Tech Proposal формат
- `framework/agents/architect.md` § Architecture proposal формат
