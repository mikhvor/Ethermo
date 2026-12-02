# Fix Cycle Task: C1-02-test-writer

**Cycle:** C1
**Task File:** C1-02-test-writer.md
**Assignee:** test-writer
**Priority:** HIGH
**Status:** TODO

## Problem and Root Cause

RG-001: Windows распознаёт COM/LPT с надстрочными ¹/²/³ как device names; прежняя ASCII-only проверка допускала путь до CreateFileW. Уверенность 9/10, evidence в C1-01-dev-app.md.

## Scope of Fix

Владелец `tests/**`; продуктовые файлы не менять. Выполнять после C1-01. Другие агенты в репозитории; не откатывать их изменения. При FOUND_BUG остановиться, сохранить тесты и сообщить Plan Executor.

## Acceptance Criteria

- [ ] Постоянный regression включает test-only pre-open guard из C1-01 (он принудительно останавливает любую попытку до CreateFileW даже при дефекте) и через `catalog_test::reset_open_count/open_count` проверяет все шесть имён COM¹/²/³ и LPT¹/²/³, смешанный регистр, расширения и применимые завершающие пробелы/точки, включая имена как компоненты родительского пути; каждому соответствует `CatalogError` именно от лексической проверки (не от guard) до открытия (`open_count=0`, line=null), без прямого обращения к устройству.
- [ ] Положительный контроль guard на обычном локальном файле: guard включён → controlled guard error и `open_count=1` до CreateFileW; затем выключен → успешный импорт.
- [ ] Негативные проверки одновременно отлавливают отсутствие ошибки; сохраняются проверки ASCII devices/UNC/junction и успешного обычного пути с кириллицей и U+1F9EA при выключенном guard.
- [ ] `cmd.exe /c tools\test.cmd` и `cmd.exe /c tools\build.cmd` exit 0, полный GUI E2E; lint/typecheck N/A если не настроены. Независимый Task Review обязателен.

## ⛔ SELF-CHECK

Следуй $dev-rounds-loop: Pre-Brief до правок, scope и diff, команды с кодами, edge cases, пользовательский эффект, ограничения, собственный коммит и `## ✅ Self-Check Report` с confidence ≥7/10. Плановые файлы не коммить. Не отключать хуки.

Для неподтверждённых платформой вариантов не заявлять, что Windows их трактует как устройства: отделять документированные имена от консервативной проверки приложения.
