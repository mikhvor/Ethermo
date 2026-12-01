# Task: 04-dev-ops

**Assignee:** dev-ops
**Status:** TODO
**Depends on:** 01-dev-app, 02-test-writer
**Plan:** `agent-plans/2026-12-01-equilibrium-foundation/`

## Goal and Scope

Ownership: `.install-config.yml, сгенерированные файлы Mission Control согласно установщику`. Настроить реальные build/test команды для доступного CMake/CTest и проверку кодов PowerShell, заново отрендерить систему через официальный install.mjs --upgrade если доступен. Проверить что изменения не затёрли чужую работу; при недоступности установщика сообщить блокер без подмены результатов. Запустить сборку и полный набор тестов.

## Context

`docs/research/source-inventory.md`; `trusov/31.pdf` и `trusov/32.pdf`; `docs/lessons-learned.md`. Existing product reference: none (greenfield, verified by rg).

## Cross-Agent Context

Единственный owner публичного контракта, CMake и src — 01. Остальные читают контракт после коммита 01; собственные зоны ниже не пересекаются. Изменения чужих файлов согласуются с Plan Executor.

**Shared files / owners:**

| Path | Owner | Non-owner allowed |
|---|---|---|
| `src/**`, `CMakeLists.txt`, `data/**` | 01-dev-app | read-only |
| `tests/**` | 02-test-writer | read-only |
| `README.md`, `docs/user/**` | 03-docs | read-only |
| `.install-config.yml`, установленные рендером файлы | 04-dev-ops | read-only |

## Verification

Команды с абсолютными путями и `--no-tests=error` — в `00-overview.md`; проверить каждый exit code. До наличия нужной задачи указывать конкретный N/A.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

GUI-тест запускать в доступной интерактивной Windows-сессии; при её недоступности отмечать INCOMPLETE с причиной, не PASS. Полная команда: `ctest --test-dir build -C Release --output-on-failure`; Windows GUI E2E тест не исключать из полного набора.

До upgrade сверить происхождение, версии и совместимость установленных framework и одного из обнаруженных внешних установщиков из 00-overview.md; проверить проектные изменения и используемые зависимости. Если совпадение не доказано — не выполнять upgrade и вернуть blocker с доказательствами, не считать N/A за PASS. Потребители config перечислены в Blast-Radius Evidence.

Факт поиска: install-manifest.json фиксирует frameworkVersion 1.20.0; CHANGELOG Mission control/mission-control-ai-main содержит 1.20.0 и Unreleased, а вариант АСТРА — 1.13.0 и не подходит. Сверка hashes ещё нужна.

## Исправление проверок Windows (Task Review)

Зона владельца 04 расширена на новые tools/build.ps1 и tools/test.ps1. Конфигурация должна вызываться одинаково из PowerShell и Node/cmd через powershell.exe -NoProfile -File; tools/test.ps1 перед CTest всегда конфигурирует и пересобирает проект и явно возвращает ненулевой код при сбое каждого шага. Без скрытого fallback. Проверить обе оболочки, чистую или отсутствующую сборку и поведение после изменения исходника. Рендер выполнить штатно; активный план в коммит продукта не включать.
