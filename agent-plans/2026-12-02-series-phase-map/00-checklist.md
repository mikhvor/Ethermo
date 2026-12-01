# Чеклист: серии и дискретная карта фаз

**Статус:** in_progress

## 0. Requirements (Delta)
### ADDED
- GIVEN допустимые ось, интервалы, N, состав и кандидаты WHEN серия TP или HP THEN каждый узел имеет точные координаты, отдельный статус и результат или ошибку.
- GIVEN два элементных вектора на базис 1 mol, диапазон x, T,p и кандидаты WHEN бинарная карта THEN выделены количества и состояния выбранных фаз на успешных узлах без интерполяции неуспехов.
- GIVEN идентичные данные CLI/GUI WHEN запуск серии или карты THEN возвращается одинаковая структура и численно согласованные результаты.
### MODIFIED
- GIVEN единичный TP или HP WHEN используется новый интерфейс THEN существующий контракт и JSON сохранены; проверки не зависят от побайтовых случайных разрядов floating point.
### REMOVED
- Нет.

## 1. General Verification
- [x] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [x] Cross compiler при доступности; недоступность и неподтверждённость записать.

## 2. Functional Checks by Agent
- [x] 01: серии, map, статусы, эквивалентность одиночным узлам.
- [x] 02: CLI/GUI, ошибки, units, сохранение единичного контракта.
- [x] 03: тесты, эталон Cantera, RG-003.
- [x] 04: описание и roadmap транспорта.

## 3. Task Review Evidence
- [x] Task Review PASS для каждой задачи.
## 4. Integration Gates
- [x] Одиночные TP/HP не изменены; GUI/CLI серии и карты согласованы.
## 5. E2E Scenarios
- [x] TP-T и TP-p; HP-p с фиксированными H/bracket, каждый узел сравнить с одиночным.
- [x] Дискретная карта CH4/O2, эталон .1–.9, невязки баланса/KKT и статусы фаз.
- [x] Частичный отказ, полный отказ, zero-balance исключение, HP конденсат и GUI/CLI статусы.
- [x] Ошибочные размеры, координаты, вектора, T/p, кандидаты и диапазоны.
- [x] Сохранение пользователя mass/provenance/warnings и TP/HP контрактов.
- [x] RG-003 структурное/численное сравнение и второй компилятор при наличии.

## Verification Gate
**Вердикт:** PASS — build exit 0, CTest 4/4, независимый QA 8/10; другой компилятор и DPI не проверены.
## Review Gate
**Вердикт:** PASS — Phase 1/2, независимое ревью 8/10; GUI 256 точек: JSON 155271 символ, разобран и совпадает с CLI.
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PENDING

- [x] 199/200/201 K H2 и 250/300/350 K CH4/H2/графит: error/ok/ok; failed 190–199 K сохраняет request.
- [x] Газовая фаза — сумма газовых видов; x=0 excluded_zero_balance; threshold 0.1 при x=.7/.8 даёт below_threshold/present.
- [x] Ошибка unknown candidate — global exit 2; HP C(gr) — failed point errors и exit 3; GUI хранит provenance.

## Fix Cycle C1: диагностика серий

- [x] Сверить диагностику каждой ошибочной точки H2, graphite и HP с одиночным расчётом и сериализацией.
- [x] Проверить неизвестного кандидата отдельным процессом CLI (exit 2, stderr, пустой stdout).
- [x] Провести Task Review и verification C1, затем повторную проверку незавершённой задачи 03 по всему диапазону.

Второй компилятор не найден (NOT VERIFIED); другой DPI не проверен. Срез одномерен по x при фиксированных T,p; сравнение с Cantera на общей NASA9 не является экспериментом. Lint/typecheck N/A.
