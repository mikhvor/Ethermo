---
name: runtime-verification
description: Runtime verification patterns for checking live services. Use when verifying code changes, debugging issues, or ensuring services work correctly. Covers curl checks, browser testing, log analysis, and smoke tests.
---

# Runtime Verification

Static checks (typecheck/build/lint) НЕ доказывают работоспособность runtime-функционала. Этот skill описывает паттерны runtime-верификации.

## Iron Law

**Static checks недостаточно для runtime-задач.**

Если задача про API/UI/integration/networking/persistence — verification обязательно включает runtime check (curl, browser action, integration test, или log analysis).

## Phase 1 — Smoke check (минимальный)

Перед глубокой проверкой убедись, что сервис вообще работает:

```bash
# HTTP smoke
curl -sf 

# Process smoke (если применимо)
ps aux | grep ''

# Container smoke (если применимо)
docker compose ps
```

Если smoke падает — runtime-верификация невозможна, разрешай env сначала.

## Portion-Scoped Verification

Для runtime-задач проверяй маленькими порциями, а не только в конце:

- 1 endpoint / 1 component / 1 integration boundary / 50-100 строк = одна порция.
- После порции запусти минимальный smoke: health check, focused API call, browser action, или relevant unit/integration test.
- Если smoke падает, останови дальнейшую реализацию и найди root cause до следующей порции.

## Phase 2 — Functional check

Проверь конкретное поведение задачи:

### HTTP API

```bash
# Happy path
curl -X POST /api/<endpoint> -H "Content-Type: application/json" -d '<payload>' | jq .

# Edge case (например, 404)
curl -i /api/<endpoint>/nonexistent

# Error case
curl -X POST /api/<endpoint> -H "Content-Type: application/json" -d '<invalid payload>'
```

### UI

- Открой `N/A — urls.web не задан` в браузере
- Выполни user flow вручную
- Проверь Network tab DevTools на ошибки
- Проверь Console на errors/warnings
- Для UI/E2E-поведения проверь, что стабильные selectors/test ids существуют в source, а не добавляются DOM-hack через runtime script.

(Для агентских воркфлоу часто заменяется E2E тестом.)

#### Проверка UI в Codex

Используй доступный в текущей сессии браузер или согласованный E2E-раннер проекта. Для интерактивного сценария проверь фактические действия, состояние страницы после них и, где есть доступ, ошибки сети и консоли. Отдельно проверь клавиатуру, фокус и reduced motion, если это часть требований.

Скриншоты подтверждают визуал и reflow. Для поведения, которое не видно в доступном браузере, запусти целевой E2E-сценарий (например, Playwright) против того же сервера и сохрани результат. При расхождении сравни URL, окружение, шаги и ввод перед фиксом.

### Database

```bash
# Подключись к БД, проверь schema актуален
 <connection> "SELECT * FROM <table> LIMIT 1"

# Проверь, что миграция применилась
 status
```

### Background jobs / Queues

```bash
# Положи задачу в очередь
<command to enqueue>

# Проверь, что обработалась
<command to check status>
```

## Phase 3 — Log analysis

```bash
# Логи сервиса за последние N секунд после действия
docker compose logs --tail 100 <service> 2>&1 | grep -E "ERROR|FATAL|WARN"

# Или application logs
tail -100 <log_file> | grep -E "ERROR|FATAL"
```

**Что искать:**
- ERROR / FATAL — критичные проблемы
- WARNING — может указывать на скрытые баги
- Stack traces — запомни line numbers и connect с твоим diff
- Repeated patterns — может быть retry storm или infinite loop

## Phase 4 — Integration check

Если задача меняет интеграцию двух сервисов:

```bash
# Trigger flow от service A → service B
<command in A>

# Проверь side effect в B
<command in B>
```

Часто заменяется integration test (`"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` с тегом `--integration` или подобным).

## End-User Observable Check

Перед completion ответь на вопрос: какое поведение увидит пользователь, оператор, API consumer или downstream service?

- Runtime/API/UI change: нужен curl/browser/integration evidence.
- Pure internal refactor: допустимо `N/A — no externally observable behavior`, но только при зелёных checks.
- Infrastructure change: нужен config/build/deploy smoke или documented CI evidence.

Этот результат должен попасть в `## ✅ Self-Check Report`.

## Output format (для Self-Check Report)

```
## Runtime Verification

- Smoke:  → 200 OK | failed (<error>)
- Functional:
  - <endpoint 1>: <expected> → <actual> ✅ | ❌
  - <endpoint 2>: ✅
- Logs (last 100 lines): clean | found ERROR: <…>
- Integration: <если применимо> ✅
- Уверенность runtime: (Уверенность: X/10, <обоснование>)
```

## Запрещено

- Заявлять «работает в runtime» без явного выполнения runtime-команд
- Игнорировать ERROR/FATAL в логах под предлогом «не моя ошибка» (без явного root cause)
- Использовать кешированный вывод от предыдущей сессии (см. `$verification-before-completion`)
- Подменять runtime-проверку только static checks для runtime-задач
- Подменять Verification Gate PASS focused smoke-прогоном; smoke — ранний сигнал, VG требует полный gate evidence
