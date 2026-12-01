---
name: dev-environment-setup
description: Complete guide for setting up and checking development environment. Use when starting work, checking prerequisites, or debugging environment issues.
---

# Development Environment Setup

Полный гайд по настройке dev-окружения. Адаптируй под свой стек.

## Quick Start

```bash
# 1. Проверка ветки
git branch --show-current

# 2. Переключение runtime версии (если есть version manager)


# 3. Запуск инфраструктуры (если применимо)
echo "N/A — commands.infra_start не задан в .install-config.yml"

# 4. Подготовка БД (если применимо)




# 5. Запуск сервисов
echo "N/A — commands.dev_start не задан в .install-config.yml"

# 6. Smoke test
curl -sf 
```

## Prerequisites Check [BLOCKER]

⚠️ **Без верификации prerequisites нельзя начинать работу!**

### Для всех агентов

```bash
# Текущая ветка должна совпадать с state.json.branch плана
git branch --show-current

# Версия runtime


# Если применимо — Docker daemon
docker ps
```

### Для backend/db агентов

- Инфраструктура поднята (`docker ps` показывает БД, кеш, очереди)
- Сервер отвечает на `curl -sf `

### Для test агентов

- Тест-runner может стартовать
- Платформо-специфичные patches применены (см. project-profile)

## Runtime version management

### Зачем

System default может отличаться от того, что требует проект. ВСЕГДА переключайся через version manager перед командами package manager.

### Workflow

```bash
# Проверь текущую версию


# Проверь требуемую (из .nvmrc / .python-version / rust-toolchain.toml)
cat .nvmrc  # или эквивалент

# Переключись


# Verify

```

## Service URLs (заполняется при установке)

| Service | URL | Назначение |
|---|---|---|
| Web | N/A — urls.web не задан | Публичный интерфейс |
| Admin | N/A — urls.admin не задан | Интерфейс администратора |
| Server / API |  | Backend API |
| Health |  | Health check |

## Database Setup

### После изменений schema

```bash



```

### После git pull (если кто-то изменил schema)

```bash
git pull



echo "N/A — commands.dev_restart не задан в .install-config.yml"
```

### Database reset (DEV ONLY)

```bash

```

⚠️ НИКОГДА не используй в production.

## Environment Variables

```
.env.local           # Локальные overrides (gitignored)
.env.development     # Dev defaults (committed)
.env.production      # Prod defaults (committed)
```

Не коммить секреты. Используй `.env.example` как шаблон.

## Verification Workflow

### Перед стартом работы [BLOCKER]

```bash
# 1. Prerequisites
docker ps                       # Если применимо
git branch --show-current       # Совпадает с state.json.branch
          # Корректная версия

# 2. Окружение
      # Если нужно
echo "N/A — commands.infra_start не задан в .install-config.yml"         # Если применимо

# 3. Подготовка БД




# 4. Сервисы
echo "N/A — commands.dev_start не задан в .install-config.yml"           # В отдельном терминале

# 5. Verify
curl -sf 
```

### Во время работы

```bash
# После code changes
echo "N/A — commands.typecheck не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release

# После API changes — runtime check
curl -sf /<endpoint>

# После UI changes — browser check
# Открой N/A — urls.web не задан
```

### По завершении работы

Исполнитель задачи плана гоняет эти команды в пределах своего пакета или модуля (`$dev-rounds-loop` § Validation); полный прогон по репозиторию делает Plan Executor (`mc-plan verify-task`), полный E2E suite — QA Engineer на Verification Gate.

```bash
echo "N/A — commands.typecheck не задан в .install-config.yml"
echo "N/A — commands.lint не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release

# Если задача пишет E2E — свои сценарии
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error --grep "<FeatureName>"
```

## Troubleshooting

### Сервисы не стартуют

```bash
# 1. Проверь инфраструктуру
docker ps

# 2. Проверь порты
lsof -i :<port>

# 3. Логи
# Смотри в терминал с echo "N/A — commands.dev_start не задан в .install-config.yml"

# 4. Restart
# Ctrl+C затем echo "N/A — commands.dev_start не задан в .install-config.yml"
```

### Type errors после git pull

```bash
    # если изменилась schema
echo "N/A — commands.install не задан в .install-config.yml"
echo "N/A — commands.typecheck не задан в .install-config.yml"
```

### DB connection errors

```bash
docker ps | grep <db_image>
echo $DATABASE_URL
     # например: psql ... -c "SELECT 1"
```

### Package install fails

```bash

cat .nvmrc  # или эквивалент

echo "N/A — commands.install не задан в .install-config.yml"
```

## Platform-Specific Notes

### macOS

- Docker Desktop должен быть запущен
- Возможно нужны записи в `/etc/hosts` (если Caddy/Traefik для dev domains)
- Для E2E может потребоваться особая DNS-конфигурация

### Linux

- Docker может потребовать sudo (или `usermod -aG docker $USER` + relogin)
- `/etc/hosts` записи если используешь dev domains

### Windows (WSL2)

- Используй WSL2 для разработки
- Docker Desktop с WSL2 integration
- `/etc/hosts` в WSL2 (отдельный от Windows hosts)

## Integration with Workflow

### Plan Executor

Перед исполнением плана:
1. Verify prerequisites
2. Запустить инфраструктуру если не запущена
3. Verify services отвечают
4. Только тогда переходить к agent tasks

### Dev/Designer/Test агенты

Перед началом работы:
1. Quick prerequisites checklist
2. Если что-то падает — fix before starting

## Дополнительные ресурсы

- Pre-flight: `$environment-prep-checker`
- Runtime checks: `$runtime-verification`
- Project-specific commands: `docs/ai-system/project-profile.md`
