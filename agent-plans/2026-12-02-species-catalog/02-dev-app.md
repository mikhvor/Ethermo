# Task: 02-dev-app

**Assignee:** dev-app
**Status:** TODO
**Depends on:** 01-dev-app
**Plan:** `agent-plans/2026-12-02-species-catalog/`

## Goal and Scope

Ownership: src/command.hpp, src/command.cpp, src/cli.cpp, src/gui.cpp. Добавить --catalog, --materials и --thermo-file PATH для read-only preview и исключительно одиночных TP/HP, строго запретить сочетания с transport/relax/series/1D/2D до dispatch. Использовать catalog snapshot 01 на весь запрос, опциональный thermo_import JSON со всеми метаданными, точным byte SHA и предупреждениями об утверждениях пользователя/несовместимости NASA. Без флага все старые ответы и режимы прежние. Windows wmain/UTF-16 path и GUI W API; controls IDs 1035–1039, клавиатура и scroll, понятные ошибки; никаких auto-copy и сетевых запросов.

## Context

`00-overview.md`, `src/thermo.hpp`, `src/thermo.cpp`, `src/hp.cpp`, `src/material.cpp`, `src/command.cpp`, `src/cli.cpp`, `src/gui.cpp`, `data/PROVENANCE.md`, `tests/core_tests.cpp`, `tests/hp_tests.cpp`, `tests/gui_tests.cpp`, `docs/specs/tp-equilibrium/spec.md`, `docs/user/user-enthalpies.md`. Preserve old API/JSON where no import.

## Cross-Agent Context

| Path | Owner | Non-owner allowed |
|---|---|---|
| src/species_catalog.*, src/material.cpp, CMakeLists.txt | 01-dev-app | read-only после коммита |
| src/command.*, src/cli.cpp, src/gui.cpp | 02-dev-app | read-only после коммита |
| tests/** | 03-test-writer | read-only |
| README.md, docs/user/** | 04-docs | read-only |

01 публикует типизированный API snapshot/provenance и read-only материалы, CMake link; 02 владеет CLI/GUI, диспетчеризацией и JSON; 03 тесты. Если понадобится изменение чужой зоны, Plan Executor назначает fix cycle, не менять ownership молча.

## Verification

`cmd.exe /c tools\build.cmd` и `cmd.exe /c tools\test.cmd`; проверять `$LASTEXITCODE` после каждой команды. Незапускаемую часть до появления интерфейса маркировать конкретным N/A, не PASS. После 03 полный suite и GUI обязателен.

## ⛔ SELF-CHECK

Следуй `$dev-rounds-loop`: Pre-Brief, результаты команд с exit-кодами, проверка границ и изменённых файлов, end-user observable check, точные ограничения и `## ✅ Self-Check Report` с confidence ≥7/10. Коммить только свою зону явными путями; план-файлы не коммить.

## Deliverables and Definition of Done

Изменения только в зоне ownership, проверки exit 0 или явно обоснованный blocker, независимый Task Review и отдельный коммит исполнителя.

Round A/B: запрещено открывать UTF-8 через `std::filesystem::path(std::string)` на Windows; сохранять wide path либо использовать `std::filesystem::u8path`, проверить CreateProcessW с путём вне BMP.

Round B: schema catalog/materials/preview и режимы строго по overview; импорт+несовместимый режим и повтор пути отвергать до чтения. Для imported HP явно предупреждать, что единственность корня и физическая корректность не доказаны; JSON включать provenance/предупреждения, не изменяя old output.

Round A/B: preview >64 KiB отображать полностью или явно диагностировать невозможность отображения; в UI проверять реальный OpenFileNameW/wide path и не использовать ACP. Сетевые пути в этом срезе отклоняются до чтения; никаких внешних API и записи оригинала не производить.

Сетевые/UNC и device/pipe пути являются неподдерживаемыми в этом срезе; не пытаться читать и явно диагностировать пользователю.

Round C+D: GUI IDs 1035 каталог, 1036 материалы, 1037 wide путь, 1038 выбор GetOpenFileNameW, 1039 checkbox opt-in; точное поведение выбора/preview/TP/HP/неподдерживаемых режимов согласно overview. Выбор пути не означает согласие импортировать.

Round C+D: `--materials` schema atoms_or_mixture/enthalpy/phase/enthalpy_phase и `units`/`intervals_K` точно из overview; значение отсутствующей h равно null, фаза потока и фаза табличной h не смешиваются. Для 70/30 не предполагать теплоту смешения и не выводить h без явной гипотезы.

Round C+D: `wmain` только под `_WIN32`; сохранить обычный `main` для прочих платформ и их собираемость, не фальсифицировать SHA.
