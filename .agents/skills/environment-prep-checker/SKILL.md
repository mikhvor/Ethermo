---
name: environment-prep-checker
description: Canonical pre-flight checks before agent work, verification gate, or E2E execution.
---

# Environment Prep Checker

Запускай pre-flight перед implementation или verification.

## Pre-flight Checklist

Адаптируй под стек твоего проекта; ниже — обобщённый шаблон.

### 1. Runtime + package manager

```bash
# Версия runtime (Node/Go/Python/Rust)
     # например: node -v / go version / python --version / cargo --version

# Версия package manager
other -v       # например: pnpm -v / npm -v / yarn -v
```

Если в проекте есть version manager (`.nvmrc`, `.python-version`, `rust-toolchain.toml`, и т.д.) — переключись:

```bash
  # например: nvm use, pyenv local, ...
```

### 2. Зависимости

Установку запускает только Plan Executor (или пользователь) — вне sandbox:

```bash
echo "N/A — commands.install не задан в .install-config.yml"
```

Субагент (исполнитель задачи, QA) установку не запускает: проверяет, что зависимости на месте, и при их отсутствии — STOP с сообщением Plan Executor (§ Неявная установка зависимостей).

### 3. Инфраструктура (если применимо)

```bash
docker ps
echo "N/A — commands.infra_start не задан в .install-config.yml"    # например: docker compose up -d, make infra-up
```

### 4. Database readiness (если применимо)

```bash
            # например: pnpm prisma generate, sqlx prepare
             # например: pnpm prisma migrate deploy, alembic upgrade head
                # если применимо
```

### 5. App runtime

```bash
echo "N/A — commands.dev_start не задан в .install-config.yml"      # например: pnpm dev, make run, cargo run
curl -sf 
```

## E2E-specific Checks

Если в плане есть E2E (`flags.has_e2e=true`):

```bash
# E2E runner доступен и поднят
       # например: docker compose -f docker-compose.e2e.yml ps

# Browser binaries (для Playwright)
 # например: PLAYWRIGHT_BROWSERS_PATH в .env

# Затронутые модули пересобраны (И4)
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
```

Платформо-специфичные patches (например, DNS для `*.localhost` на macOS) — задокументируй в `docs/ai-system/project-profile.md`.

### Песочница и браузеры Playwright

Проверь наличие нужного браузерного бинарника в текущей среде запуска. Если проект задаёт `PLAYWRIGHT_BROWSERS_PATH`, убедись, что агент может прочесть этот путь. Для `CI=1` проверь именно используемый headless-бинарник.

Если браузер отсутствует или заблокирован средой, установи причину на pre-flight и запиши её отдельно от результатов тестов. При необходимости используй штатный запрос разрешений текущей сессии.

### Неявная установка зависимостей

Некоторые package-manager обёртки (`pnpm exec` / `pnpm run` после правки `package.json`, `npx`, `yarn dlx`) перед запуском сверяют манифесты и сами запускают установку. В sandbox субагента такая установка может очистить `node_modules` и повиснуть без сетевой активности.

- После правки манифеста зависимостей установку выполняет Plan Executor вне sandbox с frozen lockfile до следующего writable-субагента.
- Субагенты вызывают инструменты напрямую (`./node_modules/.bin/<tool>` или эквивалент проекта), не запускают установку.
- Команда молчит 5 минут или пропал `node_modules/.bin` — STOP: убить зависший процесс установки, переустановить вне sandbox, затем повторить.

## Output Contract

```markdown
## Environment Pre-flight

- Runtime/PM: PASS | FAIL ()
- Dependencies: PASS | FAIL (echo "N/A — commands.install не задан в .install-config.yml")
- Infra (docker/local): PASS | FAIL | N/A
- DB: PASS | FAIL | N/A
- Runtime endpoints: PASS | FAIL ( → 200)
- E2E readiness: PASS | FAIL | N/A

Уверенность: (Уверенность: X/10, <обоснование>)
```

Если хотя бы один blocking item падает — НЕ продолжай исполнение до исправления.

## Common failure modes

| Симптом | Возможная причина | Действие |
|---|---|---|
| `Cannot connect to Docker daemon` | Docker Desktop не запущен | Запустить Docker Desktop |
| Port already allocated | Конфликтует другой процесс | `lsof -i :<port>` → остановить процесс |
| Wrong Node/runtime version | Не выполнен `nvm use` (или эквивалент) | `` |
| `Connection refused` на health URL | Сервис не запущен | Проверь `echo "N/A — commands.dev_start не задан в .install-config.yml"` логи |
| DB migration error | Миграции не применены или БД не готова | `` |
| Бинарник браузера отсутствует | Недоступен кэш Playwright | Проверь `PLAYWRIGHT_BROWSERS_PATH` и установку браузера в рабочей среде |
| Пропал `node_modules`, команда молчит | Неявная автоустановка в sandbox | § Неявная установка зависимостей |

## Integration

- **Plan Executor (Шаг 0, п. 6):** запускает этот pre-flight целиком, включая установку, перед началом исполнения плана.
- **Dev/Test агенты:** запускают перед началом задачи — без установки зависимостей (§ 2).
- **QA Engineer:** запускает перед Verification Gate — без установки зависимостей (§ 2).
