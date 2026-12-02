# Чеклист: условная релаксация

**Статус:** closed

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
- [x] `cmd.exe /c tools\build.cmd` exit 0; `cmd.exe /c tools\test.cmd` exit 0, полный CTest и GUI E2E.
- [x] Второй компилятор NOT VERIFIED: в PATH не обнаружен; другой DPI также не проверен.

## 2. Functional Checks by Agent
- [x] 01: API, интегратор, строгий баланс/G/положительность и диагностика.
- [x] 02: CLI/GUI и изоляция от остальных режимов.
- [x] 03: тесты эталонов, допусков, rank и интерфейсов.
- [x] 04: описание, источники и ограничения.
## 3. Task Review Evidence
- [x] Task Review PASS для каждой задачи.
## 4. Integration Gates
- [x] Старые расчёты и JSON без нового opt-in сохраняются.
## 5. E2E Scenarios
- [x] Synthetic H2/H τ=.1,1,2 против Radau/DOP853; все принятые точки и невязки.
- [x] Разные k, k×c при τ/c, малые k, перестановка, rank(A)=N, зависимые строки, вырождение и лимиты.
- [x] CLI/GUI, предупреждение и incomplete, конфликты с HP/mass/element/series/transport, очистка предыдущего результата.
- [x] Невалидные n/k/T/p, конденсат/ион, T вне диапазона, underflow/overflow и запрет автоматических следов.

## Verification Gate
**Вердикт:** PASS — QA 9/10, build exit 0, CTest 6/6 на HEAD 8e08de9; lint/typecheck не настроены.
## Review Gate
**Вердикт:** PASS — независимое ревью 9/10; BLOCKER/HIGH 0, findings 0.
## Proposal Archive Gate
**Вердикт:** NOT_APPLICABLE
## Spec Merge Gate
**Вердикт:** PASS — Architect 9/10; Delta audit 9/10; актуализирована docs/specs/tp-equilibrium/spec.md.

- [x] N=2–101 контрольных точек достигаются без интерполяции; incomplete сохраняет последнюю внутреннюю и маркирует unreached.
- [x] Масштаб системы 1e−20/1/1e20, атолерансы каждого вида, исходный масштаб D, rank(A)=N, k=1e−200.
- [x] Три отдельных SciPy эталона и допуски 2e−5/2e−6 mol; GUI JSON >64 KiB не обрезан молча.
