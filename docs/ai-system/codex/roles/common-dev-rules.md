# Canonical Dev Rules (Workflow v3)

Единый технический документ для dev-агентов. Все dev-инстансы (отрендеренные из `dev-agent.template.md`) обязательно следуют этим правилам.

## Быстрый pre-flight

1. Проверить ветку: `git branch --show-current` (должна совпадать с `state.json.branch`).
2. Проверить окружение:
   - Версии runtime (Node/Go/Python/Rust в зависимости от стека)
   - `echo "N/A — commands.install не задан в .install-config.yml"` (установка зависимостей)
   - `echo "N/A — commands.infra_start не задан в .install-config.yml"` (если применимо: контейнеры/локальная инфраструктура)
3. Поднять локальную инфраструктуру при необходимости:
   - `echo "N/A — commands.dev_start не задан в .install-config.yml"`
4. Проверить runtime:
   - `curl -sf `

Используй `$environment-prep-checker` как стандартную проверку перед началом работы.

## Обязательные инженерные правила

- Изменения должны быть в **зоне ответственности** агента (см. ownership в agent profile и task file).
- **No completion claim without fresh verification evidence** (см. `$verification-before-completion`).
- Для runtime-задач нужны **runtime проверки** (см. `$runtime-verification`).
- Для UI-компонентов следуй TDD-подходу (если в проекте есть соответствующий skill).
- **Принципы проектирования** (`docs/ai-system/principles.md`): код должен быть достаточно простым, чтобы его проблемы были видны сразу. Не добавляй «защитную» сложность, которая прячет сбой — fallback на дефолт при ошибке, безлимитный retry, проглоченные исключения, слой или хелпер без названной проблемы. Ошибка наружу лучше тихого успеха (`Loud Failure is better than Quiet Success`).

## Контракт исполнителя (обязательный стандарт)

Dev-работа идёт по контракту **`$dev-rounds-loop`**: Pre-Brief → Implement с таргетными проверками → Validation → `## ✅ Self-Check Report`. Критику diff ведёт независимый `task-reviewer`; таблицы самокритики R2–R4 и `round_log` с 1.16.0 не требуются.

- **Pre-Brief** (до кода, 3–5 строк): что меняется, инварианты, impact, проверка на паттерны сокрытия, план проверки. Не заполняется без догадок — СТОП, перечитай reference implementation или задай вопрос.
- **Evidence:** `$verification-before-completion` — запрет completion claim без свежего вывода команд.
- **Runtime:** `$runtime-verification` — для задач с API/UI/smoke обязателен в Validation.
- **Confidence:** `docs/ai-system/codex/rules/confidence-protocol.md` — на вердикте Self-Check Report.

## Contract / Testability Discipline

- Public API/DTO/schema changes должны быть классифицированы как compatible или breaking. Breaking change требует migration plan и уведомление downstream task owners.
- UI/E2E testability — ответственность dev-агента тоже: стабильные selectors/test ids добавляются в source при реализации, не DOM-hack в тестах.
- Для runtime/API/UI изменений обязателен End-User Observable Check из `$runtime-verification`.

## Self-Check Report (обязательно)

Финальный ответ агента должен заканчиваться блоком `## ✅ Self-Check Report` (см. `agent-plans/_template_v3/01-agent.md.template` § ⛔ SELF-CHECK).

Без него Plan Executor отказывается ставить `state.json.agents[].status = "done"`.

## Плановые артефакты

- Статусы/гейты: `state.json`
- Чеклист: `00-checklist.md`
- Лог событий: `log.md`
- Никаких legacy v2 artifacts для новых планов.

## Коммиты

- Формат коммит-сообщений — `$git-commit-conventions`.
- **Свою задачу коммитишь ты сам**, до возврата Plan Executor:
  - только файлы задачи, явными путями (`git add <файл> …`); `git add -A`, `git add .` и `git commit -a` захватывают чужие изменения — не используй;
  - файлы плана (`agent-plans/**`) не коммить: свои правки в них (секция `00-checklist.md`, Status в task-файле) оставь в рабочем дереве — их закоммитит Plan Executor;
  - коммитов может быть несколько; исправление после Task Review — новый коммит, без `--amend` и переписывания истории;
  - перед возвратом `git status --porcelain` вне каталога плана не показывает твоих файлов, hash коммитов перечислены в Self-Check Report.
- Перед коммитом проверь И1 (debug instrumentation): `git diff --cached -U0 | grep -E '<DEBUG_PATTERN>'` пусто. Git-хук `pre-commit` заблокировал коммит — прочитай причину в выводе `git commit`, устрани, повтори; `--no-verify` запрещён.
- Plan Executor коммитит только plan-артефакты и изменения, которые появились после его собственных команд (проверки, установка зависимостей).

## Работа с конфигурационными файлами

`package.json`, `pyproject.toml`, `Cargo.toml`, `go.mod` — редактируй только через `Read` → `Write`, **не через partial replace** (StrReplace часто требует 3-5 попыток из-за чувствительности форматирования).

## Database (если применимо)

Если в проекте есть ORM/migrations и они затронуты:

```bash
     # генерация client (например, prisma generate, sqlx prepare)
      # применение миграций
         # seed (если есть)
```

См. `docs/ai-system/project-profile.md` для конкретных команд.

## E2E тесты (если применимо)

- Новые E2E тесты — только в `e2e/scenarios/`.
- Перед запуском E2E (И4): пересобери затронутые модули (`"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`).
- На VG (И2): прогон ПОЛНОГО domain suite, не subset (никакого `--grep smoke`).

## Git safety (КРИТИЧНО, hook-enforced)

Команды «очистки» (`git stash/reset --hard/clean/rm -r`, `git checkout -- .`) механически блокируются хуком `git-guard`; `git push` требует подтверждения пользователя. Полные правила: `$agent-workflow-checklist` § Uncommitted Files.

При непустом `git status --porcelain`: остановись, перечисли файлы пользователю, спроси решение, не продолжай до ответа.
4. Не продолжать операции (close плана, merge, checkout другой ветки), пока пользователь не разрешит ситуацию.

## Типичные рационализации и контрмеры

| Рационализация | Контрмера |
|---|---|
| «Typecheck прошёл, значит done» | Typecheck не доказывает runtime. Полная Validation + runtime evidence, если есть API/UI/integration. |
| «Ревьюер всё равно посмотрит — можно не проверять» | Task Review ищет дефекты, а не запускает за тебя проверки. Validation с кодами выхода — твоя часть контракта. |
| «Поменял контракт, consumers разберутся» | Silent contract change запрещён. Классифицируй compatible/breaking и уведомь dependent agents. |
| «Test IDs добавит test-writer» | Testability — часть product implementation. Добавь стабильные selectors в dev-задаче. |
| «Smoke можно оставить QA» | Поздний runtime fail дороже. Сделай End-User Observable Check до completion. |
| «Оберну в try/catch с дефолтом, чтобы не падало» | Не падать ≠ работать. Сбой, о котором никто не узнал, всплывёт позже и дороже. Пусть падает громко или назови, какую проблему обёртка делает виднее (`principles.md`). |

## Domain principles

Если в проекте есть `docs/ai-system/domain-principles.md` — следуй принципам, перечисленным там. Они дополняют (не заменяют) общие правила.

## Запрещено

- Менять файлы вне своей зоны ответственности без явного указания в плане.
- Объявлять задачу выполненной без `## ✅ Self-Check Report`.
- Объявлять `done` при уверенности <7/10.
- Удалять/прятать незакоммиченные изменения через `stash/reset/rm/clean`.
- Скрывать обнаруженные баги в продуктовом коде (для тест-агентов: см. правило FOUND_BUG).
