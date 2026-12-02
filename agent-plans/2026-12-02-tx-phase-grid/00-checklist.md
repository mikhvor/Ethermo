# Чеклист: двумерная дискретная T–x карта

**Статус:** closed

## 0. Requirements (Delta)
### ADDED
- GIVEN положительное p, оси T/x, два вектора A/B и кандидаты WHEN 2D карта THEN каждый узел имеет индексы, координаты, входной баланс и TP результат или ошибку.
- GIVEN выбранная чистая фаза WHEN GUI показывает карту THEN узлы и ошибки различимы цветом и формой, есть легенда и доступен полный структурированный экспорт.
- GIVEN ошибки отдельных узлов WHEN расчёт сетки THEN они сохраняются без интерполяции, CLI возвращает exit 3, остальные узлы рассчитываются.
### MODIFIED
- GIVEN существующие TP/HP/серии/1D/транспорт/релаксация WHEN новый режим не выбран THEN прежние интерфейсы и JSON сохраняются.
### REMOVED
- Нет.

## 1. General Verification
- [x] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0; полный CTest и GUI E2E.
- [x] Другой компилятор и DPI: NOT VERIFIED — в доступной среде не проверены.

## 2. Functional Checks by Agent
- [x] 01: 2D API, пределы, индексы, отдельные ошибки и TP.
- [x] 02: CLI/GUI, маркеры, легенда и экспорт.
- [x] 03: численные и интерфейсные проверки.
- [x] 04: описание и ограничения.
## 3. Task Review Evidence
- [x] Task Review PASS каждой задачи.
## 4. Integration Gates
- [x] Старые расчёты и форматы JSON без нового opt-in сохраняются.
## 5. E2E Scenarios
- [x] Каждая строка 1D, каждый узел отдельный TP, балансы/KKT; строка Cantera 1800 K.
- [x] Частичная/полная ошибка, endpoint x=0/1 и excluded_zero_balance, допустимые T/размер/overflow.
- [x] Цвет+форма+легенда+ошибки, выбранная фаза, GUI/CLI, размер/DPI и export JSON.
- [x] Несовместимые флаги, глобальные ошибки, новый расчёт очищает прошлый график.
## Verification Gate
**Вердикт:** PASS — QA 9/10, build exit 0, CTest 7/7 на HEAD a2534e6; визуальная проверка DPI 96, lint/typecheck не настроены.
## Review Gate
**Вердикт:** PASS — независимое ревью 9/10; BLOCKER/HIGH 0, findings 0.
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PASS — architect и независимый delta audit 9/10; спецификация соответствует реализации, другие DPI и компилятор не проверены.

- [x] Partial 250/300/350 K, x=0/.5/1: ok/error/error и две строки ok; all failed показывает кресты для C(gr).
- [x] Непредставимые дублированные координаты, overflow и максимальный размер; каждую точку сверить с TP/1D.
- [x] Scroll вниз/resize, grid↔HP/relax/transport, сохранение/отмена/ошибка и UTF-8 payload.
