# Чеклист: <YYYY-MM-DD-short-description>

**Статус:** draft
**Последнее обновление:** YYYY-MM-DD HH:MM

---

## 0. Requirements (Delta)

> Обязательная секция для behavioral-планов. Baseline: `docs/specs/<domain>/spec.md` и затронутые `docs/design-specs/**` (если применимо). Целевое состояние — здесь и в proposal; в спеку оно попадает в ветке плана (`$design-specifications`).
> Для non-behavioral можно отметить `_не применимо для этого плана_`.

### ADDED
- <требование с GIVEN/WHEN/THEN>

### MODIFIED
- <изменение требования: было / стало>

### REMOVED
- <удалённое требование и причина>

---

## 1. General Verification

| Проверка | Статус | Комментарий |
|---|---|---|
| Установка зависимостей: `echo "N/A — commands.install не задан в .install-config.yml"` | [ ] | - |
| Проверка типов: `echo "N/A — commands.typecheck не задан в .install-config.yml"` | [ ] | - |
| Линт: `echo "N/A — commands.lint не задан в .install-config.yml"` | [ ] | - |
| Сборка: `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release` | [ ] | - |
| Запуск dev-окружения: `echo "N/A — commands.dev_start не задан в .install-config.yml"` | [ ] | - |
| Smoke-проверки (curl/browser): `` | [ ] | - |

---

## 2. Functional Checks by Agent

### 01-<agent>
| Проверка | Статус | Комментарий |
|---|---|---|
| <функциональная проверка 1> | [ ] | - |
| <функциональная проверка 2> | [ ] | - |

### 02-<agent>
| Проверка | Статус | Комментарий |
|---|---|---|
| <функциональная проверка 1> | [ ] | - |

---

## 3. Task Review Evidence

| Agent Task | Verdict | BLOCKER | HIGH | Attempts | Summary |
|---|---|---:|---:|---:|---|
| 01-<agent>.md | PENDING | 0 | 0 | 0 | `state.json.agents[0].task_review` |

---

## 4. Integration Gates

> Focused smoke checks between dependent agent tasks. These are early signals only and do NOT satisfy Verification Gate PASS evidence.

| Boundary | Trigger | Command / Check | Status | Notes |
|---|---|---|---|---|
| <01-backend> → <02-frontend> | Before dependent task starts | `<curl/browser/smoke command>` | [ ] | - |

---

## 5. E2E Scenarios

> Заполняется Test Strategist на Round A. `state.json.flags.has_e2e` должен быть синхронизирован.
> Для каждого HIGH-сценария требуется задача `NN-test-writer.md`.

| Сценарий | Steps | Expected | Приоритет | Статус | Комментарий |
|---|---|---|---|---|---|
| <критический путь> | <1-3 шага> | <наблюдаемый результат> | HIGH | [ ] | - |
| <вторичный путь> | <1-3 шага> | <наблюдаемый результат> | MEDIUM | [ ] | - |
| <edge-case> | <1-3 шага> | <наблюдаемый результат> | LOW | [ ] | - |

### Test Coverage Notes

- Missing unit/integration coverage: <none | details>
- Testability requirements added to dev tasks: <none | data-testid/API response shape/etc>
- Known gaps / deferrals: <none | details + reason>

### Test Writer Results

| Item | Status | Evidence |
|---|---|---|
| HIGH scenarios covered | [ ] | <test files> |
| `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` focused run | [ ] | exit <0|1> |
| Product bug found | [ ] | none | `<failing test + owner>` |

---

## Verification Gate

**Pre-VG проверки (И-gates):**
- [ ] И1: Debug-инструментация удалена (`git diff --cached` grep-проверка пуста)
- [ ] И4: Затронутые пакеты пересобраны перед E2E (`"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release` для изменённых модулей)
- [ ] И11: Статус в `00-checklist.md` совпадает с `state.json.status` (sync check exit 0)
- [ ] И13: VG commit hash зафиксирован в `state.json.gates.verification.commit`

**Вердикт:** PASS | FAIL | INCOMPLETE
**Уверенность вердикта:** (Уверенность: X/10, <обоснование>)
**Subagent evidence:** `state.json.gates.verification.subagent_evidence`
**VG commit:** `<hash from state.json.gates.verification.commit>`

**Проблемы (если есть):**
- <описание>
**Failure handoff:** `<suspected owner task / affected requirements / root-cause investigation>`

## Review Gate

**Mode:** readonly `critique-reviewer` Subagent | clean-chat fallback
**Subagent evidence:** `state.json.gates.review.subagent_evidence`
**Phase 1 (Spec Compliance):** PASS | FAIL | INCOMPLETE
**Phase 2 (Code Quality):** PASS | FAIL | INCOMPLETE | NOT_RUN
**Финальный вердикт:** PASS | FAIL | INCOMPLETE
**Уверенность:** (Уверенность: X/10, <обоснование>)
**Open BLOCKER/HIGH:** `<N>/<N>`
**Fix-cycle recommendation:** required | not_required | needs_investigation

## Proposal Archive Gate

**Source proposal:** `<path>` | NOT_APPLICABLE
**Implementation scope:** full | partial | not_applicable | already_archived
**Вердикт:** PASS | DEFERRED | BLOCKED | NOT_APPLICABLE
**Resulting proposal path:** `<new path>` | unchanged | n/a

## Spec Merge Gate

**Применимость:** APPLICABLE (behavioral) | NOT_APPLICABLE (non-behavioral)
**Owner:** Architect
**Вердикт:** PASS | PENDING | NOT_APPLICABLE
