---
name: git-commit-conventions
description: Git commit message format and conventions for the project. Use when creating commits. Defines types, scopes, and structured format with Agent, Plan, Changes, and Verified sections.
---

# Git Commit Conventions

Стандартный формат commit-сообщений в проекте.

## Quick Format

```
<type>(<scope>): <краткое описание>

Agent: <agent-name>
Plan: <plan-id>
Stage: <N>/<total>

Changes:
- <файл1>: <что сделано>
- <файл2>: <что сделано>

Verified:
- [x] typecheck (exit 0)
- [x] runtime (curl ...)
- Уверенность: (Уверенность: X/10, <обоснование>)
```

## Полный пример

```
feat(<scope>): add <feature description>

Agent: <Dev-Instance-Name>
Plan: 2026-04-22-<plan-id>
Stage: 2/5

Changes:
- <path/to/file1>: <что сделано>
- <path/to/file2>: <что сделано>

Verified:
- [x] typecheck (echo "N/A — commands.typecheck не задан в .install-config.yml": exit 0)
- [x] build ("C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release: exit 0)
- [x] runtime (curl  → 200)
- Уверенность: (Уверенность: 9/10, full validation passed)
```

## Структура commit message

### Line 1: Subject

**Format:** `<type>(<scope>): <краткое описание>`

**Rules:**
- Max 72 символа
- Lowercase (кроме proper nouns)
- Без точки в конце
- Imperative mood: «add», не «added»

### Types

| Type | Когда использовать |
|---|---|
| `feat` | Новая фича |
| `fix` | Bug fix |
| `refactor` | Code restructuring (без изменения поведения) |
| `docs` | Только документация |
| `test` | Добавление или обновление тестов |
| `chore` | Maintenance (deps, config, тулинг) |
| `perf` | Performance improvement |
| `style` | Code style/formatting (без изменения логики) |
| `plan` | Plan operations (init, close, fix cycle, gate updates) |

### Scopes

Зависят от структуры проекта (определяется при установке системы). Примеры:

- `web`, `server`, `admin` — apps
- `engine`, `db`, `shared` — пакеты
- `e2e` — E2E tests
- `devops` — CI, Docker, тулинг
- `ai-system` — изменения в `docs/ai-system/codex/roles/`, `.agents/skills/`, `docs/ai-system/codex/rules/`

**Несколько scopes:** `feat(web,admin): add status badge`

**Без scope (project-wide):** `chore: update Node.js to v18.20`

### Agent

Имя агента, который сделал commit:

- `Plan-Executor`
- `Orchestrator`
- `<Dev-Agent-Name>` (например, `Dev-Server`, `Dev-Web`)
- `<Designer-Agent-Name>` (например, `Designer-UI-UX`)
- `QA-Engineer`, `Critique-Reviewer`, `Test-Writer`
- `DevOps`, `Docs`, `Architect`, `CTO`

### Plan

```
Plan: 2026-04-22-feature-name
```

**Special cases:**
- `Plan: none` — если не часть плана (hotfix, exploration)
- `Plan: 2026-04-22-<id> (Fix Cycle #2)` — если часть Fix Cycle

### Stage

```
Stage: 2/5
```

**Special cases:**
- `Stage: -` — не применимо (например, Orchestrator initial commit)

### Changes

**Rules:**
- Bullet list с `-`
- Format: `<file-path>: <что-changed>`
- Используй relative paths от repo root (НЕ absolute)
- Будь конкретным, но кратким
- Сначала самые важные файлы

### Verified

**Standard checks:**
- `[x] typecheck (exit 0)` или `[ ] typecheck (FAILED: <error>)`
- `[x] lint (exit 0)`
- `[x] build (exit 0)`
- `[x] unit tests (N passed, M failed)`
- `[x] runtime (curl ... → 200)` (для runtime-задач)
- `Уверенность: (Уверенность: X/10, <обоснование>)`

## Коммит ревью proposal

Исключение из Quick Format для раунда ревью proposal (`Роль proposal-manager:` § Review без леджера): без `Agent/Plan/Stage`, `Changes`, `Verified`.

```
docs(proposal): apply review round <N> to <topic>

Decisions:
- <решение>: <почему> (<владелец решения: Product | Architect | CTO | роль>)
- rejected <finding>: <evidence>
```

- `Decisions` — не больше 5 строк, каждая в одну строку.
- Только неочевидное «почему» и отклонённые BLOCKER/HIGH (отклонённые — обязательно).
- Без ID findings, без перечня правок — что поменялось, показывает diff.

## Кто создаёт commits

### Исполнитель задачи (assignee)

Коммитит свою задачу сам, до возврата Plan Executor: только файлы задачи, явными путями, без файлов плана; исправление после Task Review — новый коммит (`common-dev-rules.md` § Коммиты).

```bash
git add <файл задачи> <файл задачи>   # не `git add -A`: он захватит чужие изменения и файлы плана
git commit -m "$(cat <<'EOF'
feat(<scope>): add <feature>

Agent: <Agent-Name>
Plan: <plan-id>
Stage: 2/5

Changes:
- <file>: <description>

Verified:
- [x] echo "N/A — commands.typecheck не задан в .install-config.yml": exit 0
- [x] runtime: <curl output>
- Уверенность: 9/10 (свежий test pass)
EOF
)"
```

### Plan Executor

- Plan-артефакты — `plan: …` (команды `mc-plan … --git-commit`), отдельно от продуктовых файлов.
- Изменения, появившиеся после его собственных команд (проверки, установка зависимостей): `chore(<scope>): <что> после <команда>`, с перечнем файлов в `log.md`.
- Работу исполнителя за него не коммитит.

### Orchestrator

При создании плана: `chore(plan): init <plan-name>` или `plan: initialize <plan-id>`.

## Best Practices

### Frequency

- Commit — законченный логический шаг задачи; несколько коммитов на задачу допустимы
- Вся работа задачи закоммичена до возврата Plan Executor
- Commit перед switch контекста

**Запрещено:**
- One massive commit в конце дня
- Committing untested код
- Committing с failing typecheck

### Atomicity

- One logical change per commit
- Связанные изменения вместе
- Несвязанные изменения — раздельно

### Message Quality

**Хорошо:** `fix(server): prevent race condition in entity creation` + Changes + Verified
**Плохо:** `fix: bug fix` + `Changes: Updated files`

## Common Mistakes

### Missing newlines

```
❌ Bad:
feat(web): add component
Agent: Web-Dev

✅ Good:
feat(web): add component

Agent: Web-Dev
```

### Wrong type

```
❌ Bad: update(web): add new feature  # "update" не type
✅ Good: feat(web): add new feature
```

### Absolute paths

```
❌ Bad: /Users/me/dev/<repo>/src/components/page.tsx: ...
✅ Good: src/components/page.tsx: ...
```

### No verification

```
❌ Bad: Verified: - [ ] typecheck  # Не проверено!
✅ Good: Verified: - [x] typecheck (exit 0)
```

### Vague changes

```
❌ Bad: - Updated files
✅ Good: - src/server/routes/<resource>.ts: Add error handling
```

## Verification Checklist (перед commit)

- [ ] All changes related to same logical goal
- [ ] Subject line < 72 chars
- [ ] Type и scope корректные
- [ ] Agent name корректный
- [ ] Plan ID совпадает с current plan
- [ ] Stage номер корректный
- [ ] Changes list complete (все modified files)
- [ ] Verified section показывает что было проверено
- [ ] typecheck passed (если code changes)
- [ ] runtime check passed (если применимо)
- [ ] tests passed (если test changes)
- [ ] Уверенность ≥7/10 в claim «работает»

## Integration

### Plan Executor

После каждого agent:
1. Verify `00-checklist.md` updated
2. Verify «Git commit» отмечен [x]
3. Создай commit с standard format
4. Используй agent name, plan ID, stage из контекста

### For Verification

Git history становится audit trail:

```bash
# Commits для плана
git log --oneline --grep "Plan: 2026-04-22-feature"

# Commits по агенту
git log --oneline --grep "Agent: Dev-Server"

# Что было verified
git log --grep "Verified:" --format="%h %s%n%b" | grep -A5 "Verified:"
```
