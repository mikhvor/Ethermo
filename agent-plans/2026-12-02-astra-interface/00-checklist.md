# Чеклист: 2026-12-02-astra-interface

**Статус:** in_progress

## 0. Requirements (Delta)

### ADDED
- GIVEN DOS-задание с поддержанным синтаксисом WHEN расчёт THEN отчёт с точным базисом и статусом.
- GIVEN ошибочные/неподдержанные команды WHEN ввод THEN диагностируемый отказ без частичного принятия.
- GIVEN новый Win32 GUI WHEN работа THEN две вкладки, читаемый DOS-отчёт, сохранение, дополнительные режимы.

### MODIFIED
- GUI вместо длинной единственной формы организован по ASTRA; доступ к прежним возможностям сохраняется.

### REMOVED
- N/A.

## 1. General Verification

- [ ] `cmd.exe /c tools\build.cmd` exit 0.
- [ ] `cmd.exe /c tools\test.cmd` exit 0.
- [ ] typecheck/lint N/A — не настроены.

## 2. Functional Checks by Agent

- [ ] 01 typed bridge, прежний JSON, однократный верхнеуровневый расчёт точки.
- [ ] 02 parser/renderer, 1kg и единицы, valid/invalid/series.
- [ ] 03 вкладки, отчёты, сохранить и прежние режимы.
- [ ] 04 E2E/численные/визуальные тесты.
- [ ] 05 документация и границы.

## 3. Task Review Evidence

Таблица и evidence по `state.json.agents[].task_review`.

## 4. Integration Gates

- [x] 01→02 typed result и snapshot JSON: `build\bridge-check\out\Release\bridge_check.exe`, exit 0 (`bridge check passed`).
- [x] 02→03 working parser/report и diagnostics: `python build/dos-check.py`, `python build/dos-fix-check.py`, `build/dos-harness/out/Release/dos_harness.exe` — exit 0.
- [x] 03→04 GUI: CTest 10/10; сохранены и осмотрены основные состояния, размеры 760×600 и 1280×900 при 96 DPI; другие DPI не проверены.

## 5. E2E Scenarios

| Сценарий | Шаги | Ожидается | Приоритет | Статус | Комментарий |
|---|---|---|---|---|---|
| Формула TP | Ввести состав и P/T | DOS-отчёт, баланс и предупреждения | HIGH | [ ] | - |
| DOS HP | Загрузить P/I и рассчитать | 1 kg отчёт, правильные единицы | HIGH | [ ] | - |
| Ошибка | `<Ion>` или нет `;` | Понятный отказ, нет устаревшего отчёта | HIGH | [ ] | - |
| Серия и карта | Выполнить старые сценарии | Статусы и экспорт сохранены | HIGH | [ ] | - |
| UI | narrow/wide, Tab, сохранить | Доступность, правильное сохранение | HIGH | [ ] | - |

### Test Coverage Notes

Сравнения значений typed/JSON/отчёт, линии CP866/UTF-8; UI screenshot evidence и проверка визуально, не только пиксели.

### Test Writer Results

Pending.

## Verification Gate

**Вердикт:** PENDING

## Review Gate

**Вердикт:** PENDING

## Proposal Archive Gate

NOT_APPLICABLE.

## Spec Merge Gate

APPLICABLE, PENDING.
