# CRITIQUE: <plan-id>

**Owner:** Governor-Orchestrator
**Plan:** `agent-plans/<plan-id>/`

> Единый артефакт раундов B и C+D критики плана. Round A (Test Strategist) обновляет
> `00-checklist.md` § E2E Scenarios и `state.json.flags.has_e2e`, а не CRITIQUE.md.
> Review Gate (`review.md`) — отдельный runtime-артефакт после Verification Gate, запускается Plan Executor через `critique-reviewer` Subagent.

---

## Формат (enforcement)

### 🔴 CRITICAL правило закрытия

Пункт `🔴 CRITICAL` может быть помечен **RESOLVED** только если содержит:

- **Fix (plan patch):** что изменено, в каких артефактах/файлах плана
- **Commit:** git commit hash, где сделано исправление
- **Уверенность:** оценка ≥7/10 с микро-обоснованием

Пример:
```markdown
- [x] 🔴 CRITICAL: <описание>
  - Fix: `01-<agent>.md:42` (added shared_files)
  - Commit: `a1b2c3d`
  - Уверенность: 9/10 (проверил grep по всем NN-*.md)
```

### Шкала severity

- **🔴 CRITICAL** — блокирует исполнение плана. Требует Fix + Commit + Уверенность для закрытия.
- **🟡 HIGH** — серьёзный риск. Должен быть исправлен в этом цикле; иначе явное обоснование откладывания.
- **🟠 MEDIUM** — желательно исправить. Можно зафиксировать как техдолг.
- **🟢 LOW** — по возможности. Допустимо оставить как known.

---

## Round B — strict-code-review (plan critique)

> Adversarial-ревью самого плана: декомпозиция, контракты, риски.
> Запускает readonly Subagent по `$subagent-gate` (шаблон Round B) в волне 1, параллельно с Round A.

### 🔴 CRITICAL
- _None yet._

### 🟡 HIGH
- _None yet._

### 🟠 MEDIUM
- _None yet._

### 🟢 LOW
- _None yet._

---

## Round C+D — Task Executability and Cross-Task Coherence

> Волна 2: один readonly Subagent (`$subagent-gate`, шаблон Round C+D) читает ВСЕ `NN-*.md`
> плана с патчами Round A и Round B. По каждой задаче он отвечает:
> - Можно ли выполнить эту задачу без угадывания?
> - Что не соответствует реальным API/паттернам?
> - Чего не хватает в DoD?
> - Какие edge cases пропущены в Verification?

### 01-<agent>

#### 🔴 CRITICAL
- _None yet._

#### 🟡 HIGH
- _None yet._

#### 🟠 MEDIUM
- _None yet._

#### 🟢 LOW
- _None yet._

### 02-<agent>

#### 🔴 CRITICAL
- _None yet._

#### 🟡 HIGH
- _None yet._

### Между задачами

> Тот же Subagent читает ВСЕ `NN-*.md` ОДНОВРЕМЕННО как систему и проверяет:
>
> - Конфликты ownership на shared_files
> - Несовпадение naming/paths между задачами
> - Orphan specs (вызывается в нескольких местах, нигде не определено)
> - Missing dependencies в `state.json.agents[].depends_on`
> - Несовместимые контракты (формы данных, поля API, селекторы)
> - `flags.has_e2e=true`, но нет задачи `NN-test-writer`
> - Структурное несоответствие: одна задача определяет X, другая передаёт Y
> - Orphan spec: тест описан в A, helper в B, совместимость не проверена

#### 🔴 CRITICAL
- _None yet._

#### 🟡 HIGH
- _None yet._

#### 🟠 MEDIUM
- _None yet._

#### 🟢 LOW
- _None yet._

---

## Закрытие критики

План готов к Plan Executor, когда:

- [ ] Round A выполнен (Test Strategist обновил `00-checklist.md` и `state.json.flags.has_e2e`)
- [ ] Round B выполнен (минимум 3 пункта в этом файле, все 🔴 закрыты с Fix+Commit+Уверенность)
- [ ] Round C+D выполнен по плану с патчами волны 1 (подсекция на каждую задачу или явное «без замечаний»; проверка по всем категориям «Между задачами»)
- [ ] Для `execution_mode = "subagent_required"` валиден `state.json.rounds.round_a|round_b|round_cd.subagent_evidence` (`status=completed`, `summary` непустой)
- [ ] Если `state.json.flags.has_e2e = true`, создан `NN-test-writer.md` и добавлен в `state.json.agents[]`; иначе Round C+D содержит 🔴 CRITICAL
- [ ] Не осталось незакрытых 🔴 CRITICAL
- [ ] Все закрытые 🔴 имеют Уверенность ≥7/10
