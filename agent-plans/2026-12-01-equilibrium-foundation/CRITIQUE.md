# CRITIQUE: 2026-12-01-equilibrium-foundation

## Round B — strict-plan-reviewer

- [x] CRITICAL: Регистрация тестов и GUI автоматизация не определены. Fix: `01-dev-app.md`, `02-test-writer.md`, `04-dev-ops.md`, `00-overview.md`. Commit: da2208a. (Уверенность: 8/10, контракт записан).
- [x] CRITICAL: Не определены минимальные подтверждённые данные. Fix: `00-overview.md` и `01-dev-app.md`, конкретный список и blocker. Commit: da2208a. (Уверенность: 8/10, обязательные записи названы).
- [x] CRITICAL: Не было количественных критериев решения. Fix: `00-overview.md`, `01-dev-app.md`, `02-test-writer.md`. Commit: da2208a. (Уверенность: 7/10, масштаб и условия записаны; C+D проверяет исполнимость).
- [x] CRITICAL: Не исследованы потребители config. Fix: `00-overview.md`, `04-dev-ops.md`, реальный поиск и зоны изменений. Commit: da2208a. (Уверенность: 8/10, потребители перечислены).
- [x] HIGH: Нет точного CLI/GUI контракта. Fix: `00-overview.md`, `01-dev-app.md`, `02-test-writer.md`. Commit: da2208a. (Уверенность: 7/10, contract определён).
- [x] HIGH: Не установлен путь установщика. Fix: `00-overview.md`, `04-dev-ops.md`; найдены кандидаты, требуется проверка идентичности перед upgrade, иначе blocker. Commit: da2208a. (Уверенность: 8/10, безопасная проверка предусмотрена).
- [x] MEDIUM: Условная версия 0.0.0 не существовала. Fix: `00-overview.md` прямо указывает bootstrap. Commit: da2208a. (Уверенность: 8/10, версия 0.1.0 рекомендована bootstrap).

## Round C+D — Task Executability and Cross-Task Coherence

- [x] CRITICAL: Нет test seam синтетических данных. Fix: `00-overview.md`, `01-dev-app.md`, `02-test-writer.md`. Commit: 2beb015. (Уверенность: 8/10, API и seam описаны).
- [x] CRITICAL: Выбор кандидатов не определён. Fix: `00-overview.md`, `01-dev-app.md`, `02-test-writer.md`; выбор обязателен и результат условен набором. Commit: 2beb015. (Уверенность: 8/10, контроль явный).
- [x] CRITICAL: Малые балансы теряются при общем масштабе. Fix: `00-overview.md`, `02-test-writer.md`, поэлементные относительные критерии и минимум входа. Commit: 2beb015. (Уверенность: 8/10, границы заданы).
- [x] HIGH: Неполные JSON, GUI тест и API NASA9. Fix: `00-overview.md`, `01-dev-app.md`, `02-test-writer.md`. Commit: 2beb015. (Уверенность: 8/10, имена полей и IDs определены).
- [x] HIGH: docs не ожидала результаты тестов и окружения. Fix: `state.json`, `03-docs.md`; зависимости обновлены. Commit: 2beb015. (Уверенность: 9/10, DAG без цикла).
- [x] HIGH: CMake/CTest вне PATH, пустой CTest мог пройти. Fix: полные пути и `--no-tests=error`, `00-overview.md`, задачи. Commit: 2beb015. (Уверенность: 9/10, локальные пути обнаружены).
- Повторное ревью рекомендовало заменить ссылку NASA RP-1311: отклонено, NTRS по https://ntrs.nasa.gov/citations/19950013764 подтверждает название и номер NASA-RP-1311; TM-4647 имеет ID 19950021761. (Уверенность: 10/10, официальный каталог NASA).
- Повторное ревью отметило незаписанные результаты C+D в CRITIQUE; эта запись устраняет замечание.
- Рекомендация: max_kkt_residual — максимум |r| активных и max(0,−r) неактивных. Зафиксировано в 00-overview.md.

Повторная независимая проверка HEAD b044c1f: PASS, (Уверенность: 8/10, проверены исправления и элементный ввод). Рекомендация: пример перевода массовой смеси 70/30 в моли атомов добавлен в тесты и документацию.
