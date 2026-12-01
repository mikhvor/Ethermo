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
- [ ] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [ ] Cross compiler при доступности; недоступность и неподтверждённость записать.

## 2. Functional Checks by Agent
- [ ] 01: серии, map, статусы, эквивалентность одиночным узлам.
- [ ] 02: CLI/GUI, ошибки, units, сохранение единичного контракта.
- [ ] 03: тесты, эталон Cantera, RG-003.
- [ ] 04: описание и roadmap транспорта.

## 3. Task Review Evidence
- [ ] Task Review PASS для каждой задачи.
## 4. Integration Gates
- [ ] Одиночные TP/HP не изменены; GUI/CLI серии и карты согласованы.
## 5. E2E Scenarios
- [ ] TP-T и TP-p; HP-p с фиксированными H/bracket, каждый узел сравнить с одиночным.
- [ ] Дискретная карта CH4/O2, эталон .1–.9, невязки баланса/KKT и статусы фаз.
- [ ] Частичный отказ, полный отказ, zero-balance исключение, HP конденсат и GUI/CLI статусы.
- [ ] Ошибочные размеры, координаты, вектора, T/p, кандидаты и диапазоны.
- [ ] Сохранение пользователя mass/provenance/warnings и TP/HP контрактов.
- [ ] RG-003 структурное/численное сравнение и второй компилятор при наличии.

## Verification Gate
**Вердикт:** PENDING
## Review Gate
**Вердикт:** PENDING
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PENDING

- [ ] 199/200/201 K H2 и 250/300/350 K CH4/H2/графит: error/ok/ok; failed 190–199 K сохраняет request.
- [ ] Газовая фаза — сумма газовых видов; x=0 excluded_zero_balance; threshold 0.1 при x=.7/.8 даёт below_threshold/present.
- [ ] Ошибка unknown candidate — global exit 2; HP C(gr) — failed point errors и exit 3; GUI хранит provenance.

## Fix Cycle C1: диагностика серий

- [ ] Сверить диагностику каждой ошибочной точки H2, graphite и HP с одиночным расчётом и сериализацией.
- [ ] Проверить неизвестного кандидата отдельным процессом CLI (exit 2, stderr, пустой stdout).
- [ ] Провести Task Review и verification C1, затем повторную проверку незавершённой задачи 03 по всему диапазону.
