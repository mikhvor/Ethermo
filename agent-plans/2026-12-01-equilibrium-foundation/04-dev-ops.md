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

## Verification

Windows PowerShell: CMake из Visual Studio Build Tools, `cmake -S . -B build -G "Visual Studio 18 2026" -A x64`, `cmake --build build --config Release`, `ctest --test-dir build -C Release --output-on-failure`; проверить `$LASTEXITCODE` после каждой команды; до доступности приложения указать конкретный N/A. Не подменять настроенные реальные проверки заглушками.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

GUI-тест запускать в доступной интерактивной Windows-сессии; при её недоступности отмечать INCOMPLETE с причиной, не PASS. Полная команда: `ctest --test-dir build -C Release --output-on-failure`; Windows GUI E2E тест не исключать из полного набора.

До upgrade сверить происхождение, версии и совместимость установленных framework и одного из обнаруженных внешних установщиков из 00-overview.md; проверить проектные изменения и используемые зависимости. Если совпадение не доказано — не выполнять upgrade и вернуть blocker с доказательствами, не считать N/A за PASS. Потребители config перечислены в Blast-Radius Evidence.
