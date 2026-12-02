# Task: 03-docs

**Assignee:** docs
**Status:** TODO
**Depends on:** 01-dev-app, 02-test-writer, 04-dev-ops
**Plan:** `agent-plans/2026-12-01-equilibrium-foundation/`

## Goal and Scope

Ownership: `README.md, CHANGELOG.md, docs/user/**, docs/research/source-inventory.md`. Документировать сборку Windows, CLI/GUI и примеры воспроизводимых входов, единицы, фазы, источники и версии конкретных записей, диапазоны и права, численные допуски и реальные ограничения. Перечислить недоступные запрошенные вещества и состояния, не выдавать заменители за реальные топлива, отдельно условное время кинетики статьи 32 и непроверенные функции.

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

Привести конкретный воспроизводимый пример перевода смеси 70% HNO3 / 30% N2O4 по массе в моли атомов, указать источник атомных масс и что результат не включает свойства жидкой смеси.

Исправить в docs/research/source-inventory.md NASA Svehla TM-4647 на https://ntrs.nasa.gov/citations/19950021761; 19950013764 соответствует RP-1311. Обновить список пользователя: боктан исключён, HNO3 70% + N2O4 30% по массе, формула РГ-1 C12.3H23.9 вместо предыдущей. Таблица пользовательских энтальпий не имеет установленной температуры, нулевого уровня и ряда фаз; не представлять её как подтверждённую базу. Указать открытый вопрос по ур. (9)/(19) статьи 32 и отсутствие валидированной физической шкалы времени.

Секция CHANGELOG.md версии 0.1.0 входит в зону 03 согласно роли docs; не объявлять неподтверждённые возможности реализованными.
