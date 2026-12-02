# Чеклист: условная релаксация

**Статус:** draft

## 0. Requirements (Delta)
### ADDED
- GIVEN положительные начальные n, индивидуальные k, T,p и τ WHEN условная релаксация THEN траектория поддерживает балансы, положительность и невозрастание G с указанными численными допусками.
- GIVEN явный режим CLI/GUI WHEN обработка THEN условный τ и ограничения видимы; complete только при достигнутом целевом τ, иначе incomplete с причиной.
- GIVEN неверный состав, ранговый сбой, невалидные данные или численный предел WHEN обработка THEN явный отказ без скрытых следов и регуляризации.
### MODIFIED
- GIVEN старый TP/HP/серия/карта/transport WHEN запуск без нового opt-in THEN существующие результаты и формат не изменены.
### REMOVED
- Нет.

## 1. General Verification
- [ ] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [ ] Второй компилятор при наличии; иначе NOT VERIFIED с причиной.

## 2. Functional Checks by Agent
- [ ] 01: API, интегратор, строгий баланс/G/положительность и диагностика.
- [ ] 02: CLI/GUI и изоляция от остальных режимов.
- [ ] 03: тесты эталонов, допусков, rank и интерфейсов.
- [ ] 04: описание, источники и ограничения.
## 3. Task Review Evidence
- [ ] Task Review PASS для каждой задачи.
## 4. Integration Gates
- [ ] Старые расчёты и JSON без нового opt-in сохраняются.
## 5. E2E Scenarios
- [ ] Synthetic H2/H τ=.1,1,2 против Radau/DOP853; все принятые точки и невязки.
- [ ] Разные k, k×c при τ/c, малые k, перестановка, rank(A)=N, зависимые строки, вырождение и лимиты.
- [ ] CLI/GUI, предупреждение и incomplete, конфликты с HP/mass/element/series/transport, очистка предыдущего результата.
- [ ] Невалидные n/k/T/p, конденсат/ион, T вне диапазона, underflow/overflow и запрет автоматических следов.

## Verification Gate
**Вердикт:** PENDING
## Review Gate
**Вердикт:** PENDING
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PENDING
