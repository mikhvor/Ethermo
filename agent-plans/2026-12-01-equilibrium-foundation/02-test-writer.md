# Task: 02-test-writer

**Assignee:** test-writer
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-01-equilibrium-foundation/`

## Goal and Scope

Ownership: `tests/**`. Создать содержательные CTest, включая аналитический случай равновесия, сохранение элементов и устойчивость конденсированной фазы, появление/исчезновение фаз, отсутствие и выход за диапазон данных, некорректный ввод и несходимость; сопоставить опубликованные независимые данные где доступны. GUI и CLI сквозная проверка одинакового расчёта; зафиксировать полную команду и фактическую доступность GUI.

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
