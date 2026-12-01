---
name: framework-feedback
description: Use when a lesson or prompt fix in an installed repo should be evaluated for back-port into the Mission Control framework source.
---

# Framework Feedback

## Contract

- Trigger: после записи урока в `docs/lessons-learned.md`; после правики `.codex/**, .agents/**` или `docs/ai-system/**`, которая выглядит общесистемной; когда пользователь просит «вернуть урок наверх» / back-port.
- Inputs: путь изменённого файла, текст правила/урока, `.install-config.yml`, опционально `install.mjs --audit-local`.
- Output: классификация `Scope: project | framework`, отчёт пользователю с upstream path и маршрутом триажа.
- Scope: классификация и отчёт; не коммитит в upstream-репо без явного approval.
- Forbidden: копировать project-specific доточку стабов Phase 3 как общесистемное правило; писать upstream без триажа.

## Iron Rules

1. **Rule owner один** — этот skill; агенты дают ссылку `$framework-feedback`, не копируют протокол.
2. **Scope: framework — проверяемо.** Оба условия: (a) файл в install inventory (путь совпадает с рендером установщика); (b) текст правила не содержит идентификаторов из `.install-config.yml` (`project.name`, `commands.*`, имена dev/designer из `agents.dev`/`agents.designer`, пути приложений).
3. **Машинная страховка.** При сомнении запусти `node scripts/install.mjs --target <repo> --audit-local` из upstream-репо Mission Control; `kept-local` + совпадение с формулировкой урока усиливает `Scope: framework`.
4. **Триаж по размеру.** Только текст в существующих upstream `.md` под деревом agents/skills/docs → прямой коммит + CHANGELOG; новый skill/hook/schema/install.mjs → proposal → релиз (maintainer doc в upstream-репо).
5. **Не дублируй rule owner.** Если правило уже есть в другом skill/agent — ссылка, не копия (Iron Rule 3 `docs/ai-system/codex/roles/prompt-engineer.md`).
6. **Новый механизм называет проблему.** Proposal на новый skill/hook/gate/schema-поле содержит строку «делает видимым: `<класс проблем>`» (`docs/ai-system/principles.md` § Критерий допуска сложности). Без неё триаж возвращает proposal автору — фреймворк не принимает сложность «для надёжности».

## Классификация Scope

| Признак | Scope |
|---|---|
| Файл не из install inventory (plans/, product code, domain-principles) | `project` |
| Текст содержит project.name, command paths, dev/designer instance names | `project` |
| Общее правило Codex/runtime + файл из inventory + нет project ids | `framework` |

## Формат урока (Scope: framework)

При записи в `docs/lessons-learned.md` добавь к стандартному формату (`lessons-learned-loop.md`):

```markdown
**Scope:** framework
**Rule owner:** `.agents/skills/subagent-gate/SKILL.md` § Join & Waiting
**Framework source:** `<upstream-repo>/skills/subagent-gate/SKILL.md` (путь в репо mission-control-ai)
**Evidence:** <транскрипт, коммит, hook-probe log>
```

## Процедура back-port (maintainer)

1. Прочитай урок / diff установленного файла.
2. Классифицируй Scope по таблице выше.
3. Если `framework`: определи маршрут (прямой коммит vs proposal) по maintainer doc в upstream-репо.
4. Адаптируй под структуру апстримного файла (якоря могут отличаться от установленной копии).
5. `--validate-only` + `--self-test-validation` перед коммитом в upstream-репо.

## Anti-rationalization

| Отговорка | Контрмера |
|---|---|
| «Правка только в docs/ai-system/codex/roles — значит локальная» | Проверь inventory: core agents рендерятся установщиком из upstream |
| «Раз работает в одном репо — сразу upstream» | Scope + триаж; structural drift (750 vs 256 строк) требует адаптации |
| «audit-local не нужен, diff виден» | Без манifesta режим `no-baseline` — diff не отличит кастомизацию от устаревания upstream |
