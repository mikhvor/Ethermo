---
name: plan-lifecycle-management
description: Plan lifecycle operations - abortion, pause, resume, and safe cleanup. Use when need to cancel plan, temporarily pause work, or safely rollback partial changes. CRITICAL SAFETY SKILL.
---

# Plan Lifecycle Management

Безопасные операции над планом: pause, resume, abort, cleanup.

## Pause план

Используется для временной приостановки (например, нужно срочно сделать другой план).

```bash
node scripts/mc-plan.mjs pause <plan> --reason "<причина>" --git-commit
# статус paused (прежний запоминается), причина, время, строки статуса и log.md — одной командой
```

После этого:
- НЕ делай checkout другой ветки без подтверждения пользователя
- Если нужно переключиться: убедись, что `git status --porcelain` пуст
- Запиши в `log.md` причину паузы

## Resume план

```bash
node scripts/mc-plan.mjs resume <plan> --git-commit
# возвращает статус, который был до паузы
```

После resume:
- Проверь, что ветка совпадает с `state.json.branch`
- Перечитай `log.md` (что было сделано до паузы)
- Перезапусти Plan Executor

## Abort план (отмена без merge)

КРИТИЧНОЕ действие. Требует явного подтверждения пользователя.

```text
⚠️ Подтверди abort плана <plan-id>:
- Все наработки в ветке `<branch>` останутся в git-истории
- Ветка не будет смержена в master
- state.json.status станет "blocked" с полями abort_reason / aborted_at (статуса "aborted" в словаре нет)
- Можно ли продолжить?
```

После подтверждения:

```bash
node scripts/mc-plan.mjs abort <plan> --reason "<причина>" \
  --user-quote "<дословное подтверждение пользователя>" --git-commit
# status = blocked, abort_reason, aborted_at, abort_approval_quote; без --user-quote команда не выполняется

# Lessons Learned обязательно — почему план был abort'ed
# (заполняется отдельной правкой log.md)

# Возврат в base branch (с подтверждением пользователя)
echo "Можно вернуться в master? (Подтверди: git checkout master)"
```

**Lessons Learned обязательно** — почему план был abort'ed, какие гипотезы оказались неверными.

## Safe cleanup (после abort)

ЗАПРЕЩЕНО:
- `git branch -D <plan-branch>` без подтверждения (теряем историю)
- `git push origin --delete <plan-branch>` без подтверждения
- `rm -rf agent-plans/<plan>/` (план должен остаться для уроков)

РАЗРЕШЕНО (с подтверждением):
- Закрыть PR без merge с комментарием о причине abort
- Архивировать план: `mv agent-plans/<plan> agent-plans/archived/<plan>`

## Recovery после crash / forced restart

Если работа была прервана (crash, network, etc.):

1. Прочитай `state.json` — на каком этапе остановились
2. Прочитай последние записи в `log.md`
3. Проверь `git log` — какие коммиты были сделаны
4. Сравни `agents[].status` со статусами в `00-checklist.md` (запусти И11 sync check)
5. Если рассинхрон — синхронизируй вручную через `$plan-artifacts-updater`
6. Перезапусти соответствующего агента из последней consistent точки

## Запрещено

- Менять `state.json.status` на `closed` без прохождения всех гейтов
- Удалять папку плана без архивации (теряем lessons learned)
- Force-push в plan-ветку без явного подтверждения пользователя
- Использовать `git stash`/`reset`/`rm`/`clean` для «очистки» perplex состояния — всегда вопрос к пользователю
- Возврат в base branch при непустом `git status --porcelain`
