# Чеклист: транспорт газовой фазы

**Статус:** closed

## 0. Requirements (Delta)
### ADDED
- GIVEN T и заданный состав газовых видов WHEN транспортный API THEN индивидуальные/смесевые μ и λ_frozen с единицами, источниками и отдельными статусами.
- GIVEN явный transport opt-in WHEN одиночный TP/HP THEN отдельный transport-объект добавлен к успешному равновесному ответу, ошибки свойств явно обозначены.
- GIVEN отсутствующая пара WHEN estimate не выбран THEN отказ свойства; WHEN явно выбран и опубликованная оценка применима THEN отметить каждую оценку и ограничение.
- GIVEN конденсированные фазы WHEN расчёт газа THEN они исключены и есть предупреждение об отсутствии свойства всей системы.
### MODIFIED
- GIVEN старый TP/HP/серия/карта без transport WHEN запуск THEN прежний контракт и JSON сохранены.
### REMOVED
- Нет.

## 1. General Verification
- [x] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0; полный CTest и GUI E2E.
- [x] Второй компилятор: NOT VERIFIED — в доступном окружении не обнаружен.

## 2. Functional Checks by Agent
- [x] 01: данные, SHA, лицензия и парсер.
- [x] 02: API смеси, допущения и provenance.
- [x] 03: opt-in, CLI/GUI, старая совместимость.
- [x] 04: независимые тесты, эталоны, границы.
- [x] 05: документация, условия данных, невалидированные возможности.

## 3. Task Review Evidence
- [x] Task Review PASS для каждой задачи.
## 4. Integration Gates
- [x] Старые TP/HP/series JSON сохранены; transport отсутствует без флага.
## 5. E2E Scenarios
- [x] Pure O2 NASA/NIST, бинарный H2/O2 и покомпонентное сравнение с расчётом NASA.
- [x] TP и HP с transport и без него, GUI/CLI идентичность и предупреждения.
- [x] Индивидуальные/парные пропуски и границы, отсутствие экстраполяции, строгая/оценочная политика.
- [x] Графит, следовые/нулевые доли, перестановка состава, нормировка, чистый газ.
- [x] Недоступность свойств без потери равновесия и старых user enthalpy warnings.
- [x] Серия/карта с transport: явный отказ без молчаливого игнорирования.

## Verification Gate
**Вердикт:** PASS — QA 9/10; build exit 0, CTest 5/5, HEAD 6d4ff03. Второй компилятор и другой DPI не проверены; автоматического счётчика solve нет, вызов проверен по коду. Lint/typecheck не настроены.
## Review Gate
**Вердикт:** PASS — независимое ревью 9/10; BLOCKER/HIGH 0; LOW: верхняя граница разрыва синтетических интервалов, встроенные интервалы смежны.
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PASS — architect 9/10; canonical spec обновлена и сверена с кодом, ограничения и provenance описаны.

- [x] O2 300 K successful; H2O 300 K TP success и transport unavailable; HNO3 положительный след 1000 K — нет скрытого исключения.
- [x] H2/O2 250 K существующая пара вне диапазона: оба режима не экстраполируют. Отсутствующая пара в synthetic fixture — строгий отказ или явно маркированный Wilke.
- [x] Отсутствие V/C, JSON поля/null/reasons, повреждённые записи, фазы, дубликаты и переполнение; равновесие вычисляется единожды.

- [x] Synthetic чистый C-only газ: μ unavailable, λ=C; смесь двух положительных газов с тем же видом — μ и λ unavailable.
- [x] Synthetic смесь без пары/C, с полными V и массами: estimate μ с Wilke, λ unavailable.
- [x] Сырые байты NASA совпадают с SHA после checkout/архива; `git check-attr text` подтверждает -text.
