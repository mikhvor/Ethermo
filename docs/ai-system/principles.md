# Принципы проектирования (The Zen of Mission Control)

Это архитектурные принципы системы — и для кода, который пишут агенты, и для
самого фреймворка (ролей, гейтов, хуков, артефактов). Формат намеренно похож
на «The Zen of Python»: короткие строки, каждую из которых можно назвать в
критике плана, в ревью или в design-сессии.

Правило документа: **строка входит в мантру, только если за ней стоит
механизм** — гейт, хук, skill, правило или шаблон, который её исполняет.
Строка без механизма — лозунг, а лозунги здесь не нужны (см. «Hooks are
better than Good Intentions»).

## Мантра

```text
The Zen of Mission Control

Simple is better than Complex.
Complex is better than Complicated.
Simple enough that every flaw is obvious.
Never so complex that no flaw is obvious.
Composition is better than Aggregation.
Aggregation is better than Inheritance.

Process is better than Prompt.
Artifacts are better than Chat.
Explicit is better than Implied.
Visible is better than Hidden.
Loud Failure is better than Quiet Success.
Evidence is better than Claims.
Gates are better than Promises.
Hooks are better than Good Intentions.
Independent is better than Self-reviewed.
Scoped is better than Helpful.
Finite is better than Unbounded.
"I don't know" is better than a Confident Guess.
Not Configured is better than Falsely Passed.
A Fix Cycle is better than a Silent Patch.
A Lesson Written is better than a Mistake Remembered.

Errors should never pass silently.
Unless a gate marks them N/A explicitly.
Special cases aren't special enough to skip the gate.
Although a hotfix beats a ceremony.

Nothing is done until it is proven done.
```

Английские строки — канонические идентификаторы: по ним построена таблица
«строка → механизм» ниже, их называют в критике плана и в ревью. Русская
версия («Дзен Mission Control») — для людей, в README репозитория
Mission Control.

## Центральный принцип: система, на которой видны проблемы

Тони Хоар (Turing Award lecture, 1980): «Есть два способа спроектировать
систему. Первый — сделать её настолько простой, что в ней *очевидно нет*
недостатков. Второй — сделать её настолько сложной, что в ней *нет очевидных*
недостатков. Первый способ гораздо труднее».

Mission Control выбирает первый способ. Мы строим систему такой простой, что
проблемы на ней **видны сразу** — а не такой комплексной, что проблемы в ней
**прячутся**. Это касается:

- кода приложения — понятная структура, явные контракты, ошибки наружу;
- артефактов плана — плоский текст, `state.json` как единственный источник
  правды, ничего не «размазано» по истории чата;
- самого фреймворка — каждый гейт, хук и роль существуют, чтобы сделать
  какой-то класс проблем виднее, а не чтобы «сделать процесс надёжнее».

Из этого принципа прямо следуют строки `Visible is better than Hidden`,
`Loud Failure is better than Quiet Success`, `Explicit is better than
Implied` и `Errors should never pass silently`.

## Критерий допуска сложности

Mission Control — не простая система: много ролей, гейтов, хуков. Поэтому
принцип «Simple is better than Complex» формулируется не как «меньше
механизмов», а как **критерий допуска**:

> Каждый новый механизм (агент, гейт, хук, skill, слой абстракции, retry,
> fallback) обязан назвать класс проблем, который он делает *виднее*.
> Не может назвать — механизм не добавляется.

Чеклист перед добавлением механизма — в план приложения или во фреймворк:

- [ ] Какую проблему он делает видимой? (одно предложение, конкретный класс
      дефектов)
- [ ] Где эта проблема станет видна — в каком артефакте, выводе команды,
      exit code? Если «нигде, просто станет надёжнее» — это маскировка.
- [ ] Что произойдёт, если механизм убрать: проблема *спрячется* или просто
      *останется видимой без автоматики*? Во втором случае механизм не нужен.
- [ ] Не дублирует ли он уже существующий механизм (rule owner один — Iron
      Rule 3 `Роль prompt-engineer:`)?

Кто применяет критерий:

- **Orchestrator** — к декомпозиции и задачам плана (Шаг 2, Round B).
- **Architect / CTO** — к architecture/tech proposals (ось Complexity в
  trade-offs заполняется ответом «что становится видимым»).
- **Dev-агенты** — к защитному коду в своей задаче (Pre-Brief, `$dev-rounds-loop`).
- **Prompt Engineer / `$framework-feedback`** — к изменениям самого фреймворка:
  новый skill/hook/schema без названного класса проблем не проходит триаж.

## Паттерны сокрытия (что принцип запрещает)

Это «защитная» сложность, которая делает систему устойчивее ценой невидимости
сбоя. В ревью она называется по строке мантры, которую нарушает.

| Паттерн | Почему это сокрытие | Нарушает |
|---|---|---|
| `catch` без действия / голый `except` / проглоченный `Promise` | Ошибка была, следа нет | `Errors should never pass silently` |
| Retry без лимита, «пока не получится» | Сбой превращается в зависание; никто не узнает, что он был | `Finite is better than Unbounded` |
| Fallback на дефолт при ошибке (пустой список, `null`, «безопасное» значение) | Успех, которого не было | `Loud Failure is better than Quiet Success` |
| Дефолт, маскирующий отсутствие конфигурации | Непонятно, настроено или подставлено | `Not Configured is better than Falsely Passed` |
| Самовосстановление без записи в `log.md` / без эскалации | Инцидент исчез вместе с уроком | `A Lesson Written is better than a Mistake Remembered` |
| Слой абстракции, через который невозможно найти, где именно упало | Сложность стала укрытием | `Never so complex that no flaw is obvious` |
| Универсальное состояние `other` / `unknown` / `misc` в статусной модели | Неучтённый случай выглядит учтённым | `Explicit is better than Implied` |
| «Умное» слияние расходящихся источников правды | Расхождение — дефект, а не задача для merge | `Visible is better than Hidden` |
| Хелпер «на будущее», который никто не вызывает | Код без потребителя нельзя проверить; он прячет свои дефекты до первого использования | `Scoped is better than Helpful` |

Что **разрешено**, потому что делает проблему виднее, а не тише:

- recovery-процедуры, которые эскалируют и оставляют след
  (`$agent-recovery-procedures`, запись в `log.md`);
- ограниченный retry с явным лимитом и громким отказом после него;
- явный `N/A (not configured)` в гейте — это не молчание, а именованное
  состояние (см. `Unless a gate marks them N/A explicitly`);
- hotfix через `$emergency-response-workflow` — церемония уступает, но
  инцидент фиксируется и возвращается в цикл уроков.

## Откуда каждая строка

Строки первого блока — про структуру кода и артефактов. Строки второго —
про процесс. В третьем — противовесы, как «practicality beats purity».

| Строка | Смысл | Механизм-исполнитель |
|---|---|---|
| Simple > Complex > Complicated | Минимум частей; если частей много — они должны быть понятными по отдельности, а не переплетёнными | Round B (декомпозиция, scope), `$strict-code-review` § Maintainability, `$refactoring-diagnosis` |
| Simple enough that every flaw is obvious / Never so complex that no flaw is obvious | Центральный принцип (Хоар): сложность допускается, только если делает проблемы виднее | § Критерий допуска сложности; Round B; Architect/CTO trade-offs |
| Composition > Aggregation > Inheritance | Собирать поведение из независимых частей с явными контрактами; наследование — последний выбор | `$api-contract-discipline`, `$strict-code-review` (God objects), Architect proposals |
| Process > Prompt | Агенту мало хорошей инструкции — нужны шаги, роли и артефакты | Workflow v3 целиком: [workflow.md](workflow.md) |
| Artifacts > Chat | Состояние работы живёт в папке плана, не в истории чата | `state.json`, `00-checklist.md`, `log.md`; `$plan-artifacts-updater` |
| Explicit > Implied | Scope, Out of Scope, зависимости, статусы — записаны, а не подразумеваются | `00-overview.md` § Цель и `00-overview.md` § Out of Scope, `depends_on`, словарь статусов в `docs/ai-system/schemas/state.schema.json` |
| Visible > Hidden | Расхождение артефактов — видимый дефект, а не повод для тихого слияния | И11 (синхронизация `state.json` ↔ чеклист), hook `validate-plan-artifacts` |
| Loud Failure > Quiet Success | Блок лучше предупреждения; `FAIL` лучше пропущенного шага | Hooks `git-guard`, `validate-plan-artifacts`, `selfcheck-guard` и git-хук `pre-commit`; их собственный сбой — отказ с причиной, а не пропуск; exit-коды команд в гейтах; ожидание и проверка результата по `$subagent-gate` |
| Evidence > Claims | «Готово» не считается без доказательств | Self-Check Report, `$verification-before-completion`, `execution_evidence`, независимый прогон проверок контролёром `$proposal-pipeline` |
| Gates > Promises | Проверка — это гейт с вердиктом, а не обещание проверить | Verification Gate, Review Gate, Task Review, Spec Merge Gate (включая `rg`-проверку as-built спек по `$design-specifications`) |
| Hooks > Good Intentions | Что можно проверить кодом — проверяется кодом | Codex hooks (`.mission-control/hooks/`), `$agent-workflow-checklist` § И-gates |
| Independent > Self-reviewed | Проверяющий не работает в контексте исполнителя | `$subagent-gate`, hook `subagent-audit`, clean-context Critique Reviewer, ролевая изоляция контролёра `$proposal-pipeline` |
| Scoped > Helpful | Полезное вне scope — не подарок, а расширение плана | Orchestrator § Эскалации не расширяют scope; zone ownership dev-агентов |
| Finite > Unbounded | Любой цикл имеет предел и явную эскалацию после него | И7 (лимит задач плана; бюджет среза из proposal — с потолком), лимит fix-циклов → эскалация (значения — `limits.*` в `.install-config.yml`, исполняют hook и `mc-plan`), `task_review.max_attempts`, `Decisions:` ≤5 строк в коммите раунда proposal, ограниченные интервалы ожидания через `$subagent-gate` |
| "I don't know" > Confident Guess | Уверенность ниже порога — остановка и evidence-first, не утверждение | `docs/ai-system/codex/rules/confidence-protocol.md` (порог 7/10) |
| Not Configured > Falsely Passed | Незаданная команда — именованное `N/A`, не PASS и не FAIL | Рендер пустых `commands.*` как `N/A — не задан`; фиксация `N/A (not configured)` в гейтах |
| A Fix Cycle > A Silent Patch | Ошибка становится отдельной задачей с причиной и повторной проверкой | [fix-cycle-workflow.md](fix-cycle-workflow.md), `$fix-cycle-creation`, инвалидация гейтов |
| A Lesson Written > A Mistake Remembered | Урок записан туда, где его прочитает следующий Orchestrator | [lessons-learned-loop.md](lessons-learned-loop.md), `docs/lessons-learned.md`, Шаг 0 Orchestrator |
| Errors should never pass silently / Unless a gate marks them N/A explicitly | Единственная допустимая «тишина» — явно именованное состояние | Словарь `gates.*.status`, `not_applicable` как явный статус |
| Special cases aren't special enough to skip the gate / Although a hotfix beats a ceremony | Раунды и гейты не пропускаются «потому что план маленький»; исключение — инцидент, и он идёт своим протоколом | [planning-rounds.md](planning-rounds.md) § Антипаттерны; `$emergency-response-workflow` |
| Nothing is done until it is proven done | Iron Law: без свежих доказательств нет completion claim | `$verification-before-completion` |

## Как принципы применяются в ревью

Нарушение принципа — это **находка с названной строкой мантры и предложенным
упрощением**, а не самостоятельный блокер. Severity — по правилам loop-breakers
`Роль critique-reviewer:` Phase 2 и `$strict-code-review`
§ Границы атаки:

- **MEDIUM** по умолчанию: структурная сложность, лишний слой, аггрегация
  вместо композиции, хелпер без потребителя. Формат: «Нарушает `<строка>`;
  предлагаю `<упрощение>`».
- **HIGH** — только если паттерн сокрытия прячет сбой в сценарии, который план
  **обещает** (требование из `00-checklist.md` / task-файла): проглоченная
  ошибка на пути обещанного поведения, fallback, из-за которого требование
  «выглядит» выполненным.
- **BLOCKER** — по общим правилам (security, data loss, crash), не «за
  принцип».

Требование «упростить», которого нет в спеке плана, — предложение
(MEDIUM/LOW), кандидат в следующий план или в `$framework-feedback`, а не
повод для fix cycle.

## Чего принцип не значит

- Не «меньше механизмов любой ценой». У Mission Control много ролей — каждая
  отвечает за названный класс проблем. Убрать роль без ответа «что станет
  невидимым» — такое же нарушение, как добавить лишнюю.
- Не запрет абстракций. Запрет абстракций, через которые невозможно увидеть,
  где упало.
- Не «Less is More» как эстетика. `Less is More` означает: меньше мест, где
  проблема может спрятаться.

## Связанные документы

- [workflow.md](workflow.md) — жизненный цикл, в котором принципы исполняются
- [planning-rounds.md](planning-rounds.md) — Round B проверяет план по принципам
- [confidence-protocol.md](confidence-protocol.md) — `"I don't know" is better than a Confident Guess`
- [fix-cycle-workflow.md](fix-cycle-workflow.md) — `A Fix Cycle is better than a Silent Patch`
- [lessons-learned-loop.md](lessons-learned-loop.md) — `A Lesson Written is better than a Mistake Remembered`
- `docs/ai-system/domain-principles.md` — принципы *твоего* домена; они
  дополняют эти, не заменяют
