---
name: verification-before-completion
description: No completion claims without fresh verification evidence. Use when claiming a task or gate is done. Iron Law: evidence must be from this session, not past output.
---

# Verification Before Completion

**Каждое утверждение, что работа «выполнена», должно быть подкреплено конкретным, свежим verification evidence.**

## Iron Law

**NO COMPLETION CLAIMS WITHOUT FRESH VERIFICATION EVIDENCE.**

Ты должен запустить verification команды в текущей сессии и включить их фактический вывод (или чёткое summary), когда заявляешь completion. Переиспользование вывода из предыдущего run или допущение «всё ещё работает» — запрещено.

---

## Rationalizations (and Counters)

| Rationalization | Counter |
|---|---|
| «Это работало раньше» | Код или окружение могли измениться. Перезапусти и зафиксируй вывод. |
| «Я только комментарий поменял» | Комментарии могут влиять на тулинг или docs; re-verify. |
| «Тесты те же» | Запусти их и вставь результат. Те же тесты могут провалиться в новом run-е. |
| «Typecheck прошёл» | Typecheck — статичен. Completion требует runtime evidence (curl, browser, или test output). |
| «Build успешен» | Build не доказывает correct behavior at runtime. |
| «Я не трогал тот код» | Другие изменения или env могут влиять. Verify то, что заявляешь готовым. |
| «Не нужно перепроверять» | Нужно. Свежий evidence требуется на каждое completion claim. |

---

## Red Flag Thoughts

Если ты ловишь себя на одной из этих мыслей, **запусти verification и вставь output** перед claim done:

- «Это всё ещё должно работать»
- «Не нужно перепроверять»
- «Я просто скажу, что готово»
- «Пользователь сам проверит»
- «В прошлый раз прошло»

---

## Что считается Fresh Evidence

**Required:**

- **Terminal output** — от команды, запущенной в этой сессии (`echo "N/A — commands.typecheck не задан в .install-config.yml"`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`, `curl ...`, и т.д.). Вставь релевантную часть или чёткое summary.
- **Runtime check** — для фич, которые работают в runtime: curl response, browser check, test run. Только static checks недостаточно для «done».
- **Timestamp/context** — evidence должен быть явно из текущей сессии («Just ran:», «Output below:»).

**Не allowed:**

- Ссылки на output из предыдущего разговора или сессии без re-run.
- Заявление «verified» без показа output.
- Только typecheck/build, когда задача про runtime поведение.

---

## Rules

1. **Каждое «done» claim** — подкрепи output-ом от verification команды, запущенной в этой сессии.
2. **Runtime matters** — если задача с runtime аспектом (API, UI, E2E), включи curl, browser, test output — не только typecheck/build.
3. **No copy-paste of old output** — перезапусти команду и используй новый результат.
4. **Gate completion** — при пометке Verification Gate или подобного PASS, evidence (test results, smoke output) должен быть из run-а, сделанного для этого гейта.
5. **Confidence ≥7/10** — claim done требует уверенности с обоснованием (см. `docs/ai-system/codex/rules/confidence-protocol.md`).
6. **Exit code, не «прошло»** — статус `done`/`pass` записывается только после явной проверки exit 0 каждой команды; прогон, совпавший по времени с работающим агентом в том же дереве, не evidence (ложный FAIL или ложный PASS) — повтори после его завершения.

---

## Отрицательные контроли (мутации)

Отрицательный контроль доказывает, что проверка ловит дефект: вносишь мутацию — целевой тест падает. По одному коду выхода это не доказано: мутация может сломать сборку (E2E-раннер вернёт exit 1 из-за `webServer`, а не из-за теста) или задеть соседнее поведение (упадёт другая проверка).

Для каждой мутации:

1. Diff мутации не пуст.
2. Мутированный код проходит typecheck и сборку (`echo "N/A — commands.typecheck не задан в .install-config.yml"`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`) — иначе контроль недействителен. Мутацию, ломающую сборку, переписывают условием, ложным только во время выполнения.
3. Падение ищется в логе по тексту ассерта / имени теста / номеру строки и сверяется с целевой проверкой — не по exit code.
4. Мутация меняет одно поведение: если падает соседняя проверка, мутация переписывается.
5. Откат — копией файла и `git diff --exit-code` (не `git stash`). Сводка контролей пишется в файл; каталог создаётся до `tee`.

## Скрытые входы тестов

Тест может читать файл, который по diff задачи выглядит «не кодом»: runbook с SQL, пример конфига, фикстуру вне каталогов приложения. Две ловушки:

- **Изменённый файл читает тест.** Docs-only проверка такого файла недостаточна. Для каждого изменённого файла вне кода: `rg -n "<имя файла>" <пути кода, тестов, скриптов>`; найденные тесты (включая интеграционные с БД) входят в per-agent verification задачи.
- **Тест читает файл вне Docker-контекста.** Тест, импортирующий или читающий файл (`import`, `readFile`, `new URL`) за пределами каталогов, попадающих в образ, зелёный на хосте и красный в тестовой стадии Docker-сборки (`.dockerignore` исключает файл). Если план с `flags.has_docker_runtime_gate = true` добавляет такой тест или фиксирует неизменность `.dockerignore`/`Dockerfile`, сборка тестовой стадии образа из чистого дерева (`git archive HEAD`) входит в verification задачи и в Docker Runtime Consistency Gate.

## Examples

**Bad:**

- «Verification Gate: PASS.» (нет output)
- «Я запустил тесты и они прошли.» (нет лога или summary)
- «Typecheck прошёл, значит всё хорошо.» (для фичи с API/UI)

**Good:**

- «Verification Gate: PASS. Уверенность: 9/10 (full E2E suite green).
  Evidence:
  - `echo "N/A — commands.typecheck не задан в .install-config.yml"` exit 0
  - `curl -s ` → `{"status":"ok"}`
  - E2E: 12 passed, 0 failed.»
- «Task done. Just ran: `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` — 45 passed, 0 failed.
  Output: [paste last 10 lines].
  Уверенность: 9/10 (свежий зелёный прогон).»

---

## И13 — VG Commit Tracking

**Когда заявляется Verification Gate PASS:**

1. Запиши текущий commit hash:
   ```bash
   git rev-parse HEAD
   ```
2. Запиши вердикт командой (не правкой `state.json`):
   ```bash
   node scripts/mc-plan.mjs gate <plan> verification --status pass --commit <hash из шага 1> --confidence <N> --summary-file <f>
   ```
   Команда ставит `gates.verification` (`status`, `commit`, `date`, `confidence`), считает попытку в `metrics.verification_attempts` и дописывает `log.md`.

**Re-verification required**, если какие-то из релевантных путей изменились после VG-коммита:

```bash
VG_COMMIT=$(jq -r '.gates.verification.commit' agent-plans/<plan>/state.json)
# Адаптируй паттерн под релевантные пути своего проекта
CHANGED=$(git diff "$VG_COMMIT"..HEAD --name-only | grep -E '<RELEVANT_PATH_PATTERN>')
if [ -n "$CHANGED" ]; then
  echo "VG INVALIDATED — re-run required:"
  echo "$CHANGED"
  exit 1
fi
```

**Rule:** VG PASS с null commit hash — невалиден. Запиши hash в момент объявления PASS, не позже.

При `versioning.mode = release-train` коммиты `release prepare`/`release finalize` (version-файлы, манифест, changelog) идут после VG/close и не входят в `<RELEVANT_PATH_PATTERN>` — они не должны триггерить re-verification (И13.1, `$agent-workflow-checklist`).

## Full Verification Gate Evidence

Verification Gate PASS требует совокупность свежих evidence:

- root static gate: `echo "N/A — commands.typecheck не задан в .install-config.yml"`, `echo "N/A — commands.lint не задан в .install-config.yml"`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`;
- runtime/service evidence для затронутых flows (`curl`, browser, logs, integration test);
- full domain E2E suite, если `state.json.flags.has_e2e = true`;
- `state.json.gates.verification.commit` на текущий HEAD;
- confidence ≥7/10.

Focused runs (`--grep`, one spec file, smoke tags) допустимы только как Integration Smoke во время execution. Они не заменяют full VG evidence.

## Flaky Test Protocol

Если тест падает интермиттентно:

- 3/3 fail → real bug/regression, VG не PASS.
- 2/3 pass → flaky bug, VG не PASS без фикса или documented pre-existing classification.
- 3/3 pass после единичного сбоя → допустимо только если причина сбоя понятна и записана в `log.md`.

## Integration

- **Plan Executor** — на Verification Gate (Шаг 2), требует fresh evidence для PASS. Ссылка на этот skill.
- **Per-agent verification** — после каждого agent task, запиши fresh verification evidence и синхронизируй `state.json.agents[].verification`.
- **Common Dev Rules** — в Runtime checks секция требует fresh verification перед completion.
- **Runtime Verification** — `$runtime-verification` описывает что запускать; этот skill enforces, что evidence свежий и показан при claim completion.
- **Integration Smoke** — focused smoke может ускорять feedback между задачами, но не закрывает Verification Gate.

## Additional Resources

- Runtime checks: `$runtime-verification`
- Plan Executor: `docs/ai-system/codex/roles/plan-executor.md` (Verification Gate)
- Confidence: `docs/ai-system/codex/rules/confidence-protocol.md`
