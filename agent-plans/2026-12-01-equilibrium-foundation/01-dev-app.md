# Task: 01-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** none
**Plan:** `agent-plans/2026-12-01-equilibrium-foundation/`

## Goal and Scope

Ownership: `src/**, CMakeLists.txt, data/**`. Реализовать ядро TP минимизации термодинамического потенциала для C/H/O/N идеального газа и чистых конденсированных фаз; CLI и Win32 GUI вызывают общее ядро. Проверь элементный баланс, неотрицательность, конечность, устойчивость присутствующих и отсутствующих фаз и статус сходимости. Данные NASA — только проверенные лицензированные записи с метаданными, диапазонами и единицами, по умолчанию не экстраполировать. Запрошенные вещества: доступность подтвердить индивидуально, смеси без источника не выдумывать. Реализовать явные ошибки и справку. Никаких заявлений о физической точности или скоростях процесса.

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
