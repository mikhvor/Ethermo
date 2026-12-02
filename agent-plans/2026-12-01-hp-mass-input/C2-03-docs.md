# C2-03: документация provenance и потоков

**Cycle:** C2
**Assignee:** docs
**Priority:** HIGH
**Status:** TODO
**Depends on:** C2-02-test-writer

## Scope and root cause

RG-001/RG-002 выявили отсутствие видимой информации о потоках, массе и источниках. **Ownership:** README.md, docs/user/**, docs/research/source-inventory.md, CHANGELOG.md; код и tests только читать. (Уверенность: 9/10, Review Gate.)

## Acceptance criteria

- [ ] Документировать фактические новые JSON-поля и единицы, различие mass-only и общего баланса, отдельные потоки и named 70/30, явный opt-in и неизвестную теплоту смешения; не выдавать пользовательские исходные данные за подтверждённые NASA или проверенный физический прогноз.
- [ ] Сверить первичный [USAF Propellant Handbook AFRPL‑TR‑76‑76](https://rocketprops.readthedocs.io/en/latest/_static/AFRPL-TR_76-76_MON_propellants.pdf#page=79): пример HDA относится к иной смеси; его нельзя переносить как теплоту смешения 70/30. Не утверждать категорично реакцию в безводной смеси; условия и данные неизвестны.
- [ ] Обновить примеры, проверить их реальным запуском, сохранить разделение TP без mass и с mass, ограничения и версию 0.2.0; CTest exit 0. Зафиксировать непроверенное.

## ⛔ SELF-CHECK

`$dev-rounds-loop`: evidence с exit-кодами, собственный commit только документов, ограничения и Self-Check; не отменять чужую работу.

Объяснить, что phase=unknown относится к входному потоку, а user_enthalpy_phase — лишь атрибут неподтверждённой таблицы и не доказывает текущую фазу потока.
