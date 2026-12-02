# Чеклист: каталог и пользовательские NASA9

**Статус:** in_progress

## 0. Requirements (Delta)
### ADDED
- GIVEN встроенный каталог WHEN просмотр THEN NASA9 и материальные компоненты показываются отдельно с происхождением, диапазонами, единицами и неизвестными значениями.
- GIVEN явный UTF-8 файл формата версии 1 WHEN импорт в TP/HP THEN atomic snapshot содержит только валидные новые записи, точный SHA байтов, пользовательский provenance и предупреждения.
- GIVEN неподдерживаемый режим или испорченная запись WHEN импорт THEN явная ошибка без частичного принятия или подмены NASA.
### MODIFIED
- GIVEN старые формы без импорта WHEN запуск THEN результаты, API и JSON сохраняются.
### REMOVED
- Нет.

## 1. General Verification
- [ ] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [ ] Другой компилятор при наличии; иначе NOT VERIFIED с причиной.
## 2. Functional Checks by Agent
- [ ] 01: catalog API, parser, атомарность, SHA и границы.
- [ ] 02: CLI/GUI, Unicode пути, dispatch, provenance.
- [ ] 03: независимые тесты и визуальное evidence.
- [ ] 04: описание, примеры и правовые ограничения.
## 3. Task Review Evidence
- [ ] Task Review PASS каждой задачи.
## 4. Integration Gates
- [ ] Старые расчёты и JSON без opt-in сохраняются.
## 5. E2E Scenarios
- [ ] Просмотр NASA9 и materials отдельно, unknown значения не выдуманы.
- [ ] O2-копия с новым ID: Cp/H/S/G и TP/HP, SHA/provenance и предупреждения.
- [ ] Два блока, атомарный rollback при ошибке, общая граница/gap, неподдерживаемые режимы.
- [ ] Реальные пути кириллица и вне BMP, GUI/CLI и строгий UTF-8/locale/размер/число/charge/phase/права.
- [ ] Предыдущие TP/HP/серии/карты/transport/relax без изменений.
## Verification Gate
**Вердикт:** PENDING
## Review Gate
**Вердикт:** PENDING
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PENDING
