# План: <YYYY-MM-DD-short-description>

**Статус:** DRAFT
**Plan ID:** <YYYY-MM-DD-short-description>
**Ветка:** `codex/<YYYY-MM-DD-short-description>`
**Базовая ветка:** `master`
**Версия:** <base → current, например `1.4.2 → 1.5.0`; для планов без изменения кода — `не бампается`>

---

## Команды запуска

### Выполнить задачу конкретного агента

```text
Роль <agent>: выполни задачу из @agent-plans/<plan>/NN-<agent>.md
Включи блок ✅ Self-Check Report из секции ⛔ SELF-CHECK в свой финальный ответ.
```

### Выполнить план целиком

```text
Роль plan-executor: выполни план <plan>
```

### Запустить Verification Gate

```text
Роль qa-engineer: проверь план @agent-plans/<plan>/00-checklist.md
```

### Review Gate

```text
Plan Executor запускает Роль critique-reviewer: как readonly Subagent после Verification Gate PASS.
Ручной fallback: отдельный clean chat с командой Роль critique-reviewer: проведи ревью @agent-plans/<plan>/review.md
```

---

## Цель

<Что меняет этот план и зачем — 1–3 предложения, outcome-oriented, не steps.>

## Out of Scope

<Что план намеренно не делает — явным списком. «Сделаем заодно» сюда не попадает: расширение scope — решение пользователя с записью в `log.md` § Deviations.>

## Confidence baseline

> Обязательная секция. Plan Executor на Шаге 0 проверяет: если хотя бы одна оценка <7/10, исполнение блокируется и план возвращается в design-loop.
> Каждая оценка — с микро-обоснованием в 2–8 слов (требование «7/10 requires a reason»).

- **Понимание scope:** (Уверенность: X/10, <обоснование>)
- **Декомпозиция на агентов:** (Уверенность: X/10, <обоснование>)
- **Reference implementation найден:** (Уверенность: X/10, <обоснование, ссылка на путь>)
- **Контракты между задачами зафиксированы:** (Уверенность: X/10, <обоснование>)
- **Риски учтены:** (Уверенность: X/10, <обоснование>)

## Definition of Done

- [ ] Все обязательные agent-задачи выполнены (`state.json.agents[].status = "done"`)
- [ ] Verification Gate = PASS
- [ ] Review Gate = PASS
- [ ] Proposal Archive Gate = PASS / DEFERRED / NOT_APPLICABLE
- [ ] Spec Merge Gate = PASS (или NOT_APPLICABLE для non-behavioral)
- [ ] Статус плана CLOSED в `state.json`

## Blast-Radius Evidence

<!-- Обязательно, если задачи меняют валидатор, схему, DTO, формат файла или публичную сигнатуру. Иначе: N/A — контракты не меняются. -->

| Изменяемый контракт | Команда поиска | Найдено вне зоны задачи | Решение |
|---|---|---|---|
| `<функция/схема/формат>` | `rg -n "<имя>" .` | `scripts/ci/__tests__/x.test.ts` | задача `NN-<agent>` / не затронуто, потому что … |

## Порядок исполнения

1. `01-<agent>.md`
2. `02-<agent>.md`
3. ...

## Ссылки на контекст

- `docs/architecture/`
- `docs/lessons-learned.md`
- Proposal: `docs/proposals/<type>-<topic>.md` или `N/A — no source proposal`
- Proposal implementation scope: `full | partial | not_applicable | already_archived`
- Proposal handoff: `READY_FOR_ORCHESTRATOR` evidence или fallback approval quote

## Заметки

- Этот файл — только human-readable.
- Source-of-truth по статусам — `state.json`.
- Behavioral classification: `<behavioral | non-behavioral>` (см. `docs/ai-system/workflow.md` § Что значит «behavioral»).
