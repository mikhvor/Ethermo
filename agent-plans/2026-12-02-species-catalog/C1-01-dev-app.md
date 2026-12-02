# Fix Cycle Task: C1-01-dev-app

**Cycle:** C1
**Task File:** C1-01-dev-app.md
**Assignee:** dev-app
**Priority:** HIGH
**Status:** TODO

## Problem

RG-001, Review Gate FAIL. Контракт overview требует отклонять Windows device paths до открытия. Независимый аудит без открытия устройства: `GetFileAttributesW` для локальных путей `COM¹`, `COM²`, `COM³`, `LPT¹` вернул `0x20`; существующий фильтр пропускает их к `CreateFileW(GENERIC_READ)`. Фактическое открытие устройства не проводилось. Microsoft относит COM¹/²/³ и LPT¹/²/³ к зарезервированным именам: https://learn.microsoft.com/en-us/windows/win32/fileio/naming-a-file.

## Root Cause

`src/species_catalog.cpp:60–71` распознаёт после COM/LPT только ASCII 1–9, но Windows также распознаёт U+00B9, U+00B2, U+00B3. Блокирование до вызова `GetFileAttributesW`/`CreateFileW` для таких компонентов отсутствует. Уверенность 9/10: код и безопасная проверка атрибутов совпадают.

## Scope of Fix

Владелец только `src/species_catalog.cpp` (и при доказанной необходимости соответствующий test-only seam в `src/species_catalog.hpp`). Тесты `tests/**` принадлежат C1-02-test-writer. Другие агенты в репозитории; не откатывать чужие изменения. Не открывать и не читать устройство при проверках. Не менять snapshot, SHA, обычные Unicode имена, парсер, NASA данные и публичную семантику остальных режимов.

## Acceptance Criteria

- [ ] Все COM/LPT с U+00B9/U+00B2/U+00B3 отклоняются на каждом компоненте пути до открытия файла, в вариантах ASCII регистра, расширений и конечных точек/пробелов Windows. Ошибка явно сообщает неподдерживаемое устройство, line=null.
- [ ] Сохраняются существующие запреты ASCII device names, UNC/device namespaces, потоков, reparse points и сетевых дисков; обычные локальные Unicode пути продолжают работать. Не утверждать защиту от привилегированных гонок.
- [ ] Добавить test-only управляемый pre-open guard: при включении увеличивает счётчик попытки и принудительно завершает её до `CreateFileW`; production API/поведение не меняется. Он исключает открытие устройства даже при регрессии фильтра.
- [ ] Временный test-only harness с включённым pre-open guard проверяет все шесть имён и варианты регистра/расширений со счётчиком `open_count=0`; не вызывать `CreateFileW`/ReadFile для устройств. Отдельно обычный Unicode файл импортируется. Постоянные регрессии — задача C1-02.
- [ ] `cmd.exe /c tools\test.cmd` и `cmd.exe /c tools\build.cmd` exit 0; lint/typecheck N/A если не настроены. Независимый Task Review обязателен.

## ⛔ SELF-CHECK

Следуй $dev-rounds-loop: Pre-Brief до правок, scope и diff, команды с кодами, edge cases, пользовательский эффект, ограничения, собственный коммит и `## ✅ Self-Check Report` с confidence ≥7/10. Плановые файлы не коммить. Не отключать хуки.
