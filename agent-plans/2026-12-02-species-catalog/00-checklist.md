# Чеклист: каталог и пользовательские NASA9

**Статус:** closed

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
- [x] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [x] Другой компилятор при наличии; иначе NOT VERIFIED с причиной.
## 2. Functional Checks by Agent
- [x] 01: catalog API, parser, атомарность, SHA и границы.
- [x] 02: CLI/GUI, Unicode пути, dispatch, provenance.
- [x] 03: независимые тесты и визуальное evidence.
- [x] 04: описание, примеры и правовые ограничения.
## 3. Task Review Evidence
- [x] Task Review PASS каждой задачи.
## 4. Integration Gates
- [x] Старые расчёты и JSON без opt-in сохраняются.
## 5. E2E Scenarios
- [x] Просмотр NASA9 и materials отдельно, unknown значения не выдуманы.
- [x] O2-копия с новым ID: Cp/H/S/G и TP/HP, SHA/provenance и предупреждения.
- [x] Два блока, атомарный rollback при ошибке, общая граница/gap, неподдерживаемые режимы.
- [x] Реальные пути кириллица и вне BMP, GUI/CLI и строгий UTF-8/locale/размер/число/charge/phase/права.
- [x] Предыдущие TP/HP/серии/карты/transport/relax без изменений.
## Verification Gate
**Вердикт:** PASS — QA 9/10, build exit 0, CTest 8/8 на 3d58fae; DPI 96, другой DPI/compiler и mapped network volume NOT VERIFIED.
## Review Gate
**Вердикт:** PASS после C1 — независимое ревью 9/10, RG-001 закрыт; BLOCKER/HIGH 0.
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PASS — architect 9/10; independent delta audit PASS 9/10, spec updated.
