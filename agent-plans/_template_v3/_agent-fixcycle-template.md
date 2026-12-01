# Fix Cycle Task: C<N>-NN-<agent>

**Cycle:** C<N>
**Task File:** C<N>-NN-<agent>.md
**Assignee:** <agent>
**Priority:** BLOCKER | HIGH | MEDIUM
**Status:** TODO

> Fix Cycle создаётся Orchestrator-ом (НЕ Plan Executor) после падения per-agent verification, Task Review, Verification Gate, Review Gate, Spec Merge Gate или Release Finalization Gate.
> Каждый цикл инкрементирует `state.json.metrics.fix_cycle_count`.
> Файлы цикла: `C<N>-NN-<agent>.md`, `C<N>-CRITIQUE.md`, `C<N>-REVIEW.md`.

---

## Problem

- **Symptom:** <что именно сломалось>
- **Failing command:** <какая команда показала проблему>
- **Error output:**
  ```
  <вставить вывод ошибки>
  ```

## Root Cause

> Без root cause — нет фикса. См. `$systematic-debugging`.

- <что именно вызвало проблему: гипотеза → подтверждение>
- Уверенность: (Уверенность: X/10, <обоснование>)

## Scope of Fix

- **Files to change:**
  - `<path>`
- **Constraints:**
  - <не трогать X>, <не вводить регрессий в Y>

## Acceptance Criteria

- [ ] Конкретная проблема устранена
- [ ] Связанные регрессии не введены (см. Verification)
- [ ] Required checks pass

## Verification Commands

```bash
echo "N/A — commands.typecheck не задан в .install-config.yml"
echo "N/A — commands.lint не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
# Дополнительно — команда, которая воспроизводила баг (должна теперь пройти)
<commande>
```

---

## ⛔ SELF-CHECK — особенно важен в fix cycles (давление = больше ошибок)

### Шаг 1. Сверка с Root Cause и Pre-Brief

Pre-Brief фикса записывается до кода (`$dev-rounds-loop`): что меняется, какие
инварианты не трогаются, impact, нет ли паттерна сокрытия (фикс устраняет
причину, а не прячет симптом fallback-ом или проглоченной ошибкой). Сверь
`git diff` с ним и с **Scope of Fix**: изменено только заявленное. Расхождение
исправь или запиши в «Известные ограничения». Adversarial-ревью собственного
diff не требуется — критику ведёт независимый `task-reviewer`.

### Шаг 2. Технические проверки

```bash
git diff --stat
# Замени <changed-files> на пути из git diff --stat
echo "N/A — commands.typecheck не задан в .install-config.yml" && echo "N/A — commands.lint не задан в .install-config.yml" && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
```

Проверь escape-hatches в diff (язык-специфично):

- TypeScript: `as any`, `as unknown` (должно быть пусто или обосновано)
- Go: `interface{}`, panic в non-test коде
- Python: голый `except:`, `# type: ignore`
- Rust: `unsafe`, `unwrap()` в non-test коде

### Шаг 3. DoD-проверка

- [ ] Все файлы из **Scope of Fix** изменены корректно
- [ ] Изменения не выходят за **Scope of Fix** (нет регрессий)
- [ ] Нет неиспользуемых импортов / мёртвого кода
- [ ] Нет хардкодов (magic numbers, URL, порты без констант)

### Шаг 4. Edge cases (60 секунд)

Что будет если: входные данные null? массив пустой? два вызова одновременно?
Сетевой timeout? Частичный сбой посреди операции?

### Шаг 5. Confidence на завершении

Согласно `docs/ai-system/codex/rules/confidence-protocol.md`, claim «фикс готов» требует ≥7/10 с микро-обоснованием в 2–8 слов.

### Обязательный формат финального ответа — скопируй и заполни

```
## ✅ Self-Check Report (fix cycle C<N>-NN-<agent>)

- Root cause confirmed: <какой механизм + evidence>
- Pre-Brief: <what changes / invariants / impact / concealment check — 3–5 строк>
- git diff: <N files, M insertions, K deletions>
- typecheck: exit 0 | exit 1 (<ошибка>)
- lint: exit 0 | exit 1 (<ошибка>)
- unit tests: exit 0 | exit 1 (<ошибка>) | n/a
- build: exit 0 | exit 1 (<ошибка>)
- escape-hatches (as any / interface{} / except: / unsafe): не найдено | <file:line> (обоснование)
- Scope of Fix: в рамках задачи | регрессия: <описание>
- Edge cases: <что проверил>
- Команда, воспроизводившая баг, теперь pass: yes | no
- Известные ограничения: <что не сделано или не проверено | нет>
- End-User Observable Check: <curl/browser/integration evidence | N/A — no externally observable behavior>
- Уверенность завершения: (Уверенность: X/10, <2-8 слов обоснования>)
```

Ответ без `## ✅ Self-Check Report` НЕ считается завершением задачи.
