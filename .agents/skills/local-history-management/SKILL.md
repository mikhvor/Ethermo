---
name: local-history-management
description: Manage IDE Local History through MCP to recover unsaved changes, analyze file evolution, and restore previous versions. Use when recovering lost code, debugging file changes, analyzing Fix Cycles, investigating flaky tests.
---

# Local History Management

Работа с IDE Local History через MCP сервер для восстановления потерянных изменений и анализа эволюции файлов.

**Требования:** в проекте установлен MCP сервер `user-local-history` (или эквивалент).

## Когда использовать

- **Emergency:** случайно удалили код, перезаписали файл, потеряли незакоммиченные изменения
- **Debugging:** нужно понять, когда тест стал flaky или код сломался
- **Fix Cycles:** откат неудачного «исправления» к предыдущей версии
- **Analysis:** анализ истории изменений между коммитами

## Базовые операции

Найди реальные средства истории, предоставленные MCP-сервером текущей сессии. Вызови их по доступным схемам, обычно `list_history_files`, `get_file_history`, `get_history_entry`, `search_history_content` и `restore_from_history`. Передай абсолютный путь и заданный индекс версии. Перед восстановлением сохрани резервную копию текущей версии.

Если MCP-сервера нет, сначала проверь Git, доступные снимки рабочей копии и историю редактора. В отчёте уточни, какие источники доступны и какую версию удалось найти.

## Workflow паттерны

### Паттерн 1: Emergency Recovery

Ситуация: агент случайно удалил код, сохранил файл, через час выяснилось — нужно вернуть.

1. `list_history_files` → найти путь к файлу
2. `get_file_history` → получить список версий с timestamps
3. `get_history_entry` (проверить версии 2, 3, 4...)
4. `restore_from_history` с `createBackup: true`

### Паттерн 2: Fix Cycle Rollback

Ситуация: Fix Cycle #2 сломал больше, чем починил, нужно вернуться к версии из Fix Cycle #1.

1. `get_file_history` → посмотреть timestamps
2. `git log --oneline` → найти коммит Fix Cycle #1
3. `get_history_entry` для версий вокруг времени коммита
4. `restore_from_history`

### Паттерн 3: Flaky Test Investigation (QA Engineer)

Ситуация: E2E тест стал flaky, нужно понять КОГДА это началось.

1. `get_file_history` для тест-файла
2. `get_history_entry` для старых версий — найти последнюю стабильную
3. Анализ: что менялось между стабильной и текущей?
4. Документировать в `log.md` плана

### Паттерн 4: Поиск удалённого кода

Ситуация: нужна функция, удалённая месяц назад, не помним в каком файле.

1. `search_history_content "<function_signature>"`
2. Результат: файл, версия, timestamp
3. `get_history_entry` → скопировать нужный фрагмент

## Интеграция с Plan Executor

Это необязательные приёмы: шагов «History Checkpoint» и «History Gate» в алгоритме `plan-executor.md` нет, гейтами плана они не являются и в `state.json` не записываются.

### History Checkpoint (перед работой агента)

Plan Executor может создавать checkpoint:

```markdown
### History Checkpoint

ПЕРЕД началом работы агента:
1. Запиши snapshot: list_history_files + get_history_stats
2. В случае провала Verification Gate:
   - Сравни с checkpoint
   - Покажи какие файлы изменились
   - Предложи восстановление
```

### Анализ истории после повторного fix cycle

Анализ:

```markdown
- Файл X изменялся 15 раз между коммитами
- Файл Y имеет «зацикливание» (одни и те же строки туда-сюда)

Рекомендация: REVIEW_NEEDED для файлов с >10 изменениями
```

## Важные замечания

### Абсолютные пути обязательны

```
❌ filePath: "src/components/page.tsx"
✅ filePath: "/Users/<user>/dev/<repo>/src/components/page.tsx"
```

Используй `process.cwd()` или полный путь из workspace.

### Local History ≠ Git

- Local History сохраняет КАЖДОЕ сохранение файла (Cmd+S)
- Git сохраняет только коммиты
- Local History НЕ синхронизируется между машинами
- Local History имеет ограничение по времени хранения

### `createBackup: true` — всегда

При восстановлении ВСЕГДА `createBackup: true`:
- Создаст резервную копию текущей версии
- Можно вернуться, если восстановление было ошибочным

## Troubleshooting

### «File not found in history»

Возможные причины:
1. Файл не сохранялся (не было Cmd+S)
2. Файл в `.gitignore` (Local History не отслеживает игнорируемые файлы — зависит от настроек)
3. Файл слишком старый (вышел за пределы retention)

### «entryIndex out of range»

```javascript
const history = await get_file_history(filePath);
console.log(`Available entries: 0 to ${history.length - 1}`);
```

### Медленный поиск по содержимому

`search_history_content` ищет по ВСЕЙ истории всех файлов. Сужай:
- Более специфичный `searchTerm`
- Используй `get_file_history` для известного файла
- Комбинируй с `list_history_files` для фильтрации

## Метрики для log.md

После использования Local History:

```markdown
## История изменений (из Local History)

| Файл | Версий | Период | Событие |
|---|---|---|---|
| <file>.tsx | 23 | 2ч 15мин | Fix Cycle #2 |
| <other>.ts | 8 | 45мин | Рефакторинг |

**Восстановления:**
- <file>.tsx: версия #12 → #8 (откат после неудачного фикса)
```

## Команды для других агентов

### Для агента в Fix Cycle

```text
$local-history-management проверь историю файла <путь>
и покажи последние 5 версий с timestamps
```

### Для QA Engineer при flaky тестах

```text
$local-history-management найди когда тест <e2e/scenarios/<feature>/<test>.spec> стал нестабилен.
Проверь последние 20 версий.
```

### Для Plan Executor после провала Verification Gate

```text
$local-history-management создай отчёт об изменениях файлов за последний час.
Покажи сколько раз каждый файл менялся.
```

## Notes

- Если в проекте нет MCP сервера для local history — этот skill не применим. Заменяй на `git reflog` для recovery недавних коммитов или явные backup-стратегии.
- Никогда не используй local history восстановление для отмены коммитов — для этого `git revert` или `git reset` (с явным разрешением пользователя).
