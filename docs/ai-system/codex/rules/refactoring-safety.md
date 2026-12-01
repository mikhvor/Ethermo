# Refactoring Safety (Non-functional Changes)

При выполнении рефакторинга (только структура, **без изменения поведения**):

- **Нет feature work:** не добавлять новый функционал, не менять externally observable behavior.
- **Малые шаги:** одна refactoring-операция за шаг; крупный рефакторинг — несколько коммитов/PR.
- **Доказательство, а не утверждение:** запускай проверки и сообщай, что было запущено.

## Минимальные гейты

- `echo "N/A — commands.lint не задан в .install-config.yml"` exit 0
- `echo "N/A — commands.typecheck не задан в .install-config.yml"` exit 0
- `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error` exit 0

Если рефакторинг легаси с неясным поведением или отсутствующими тестами — сначала создай behavior-safety coverage (characterization tests) ПЕРЕД более глубокими изменениями. См. `$refactoring-legacy-safety`.

## Эскалация

Если в процессе рефакторинга ты ОБНАРУЖИЛ изменение поведения (даже мелкое) — СТОП:

1. Не коммить рефакторинг с поведенческим изменением вместе.
2. Уведоми пользователя: «Обнаружено поведенческое изменение в `<file:line>`: было `X`, стало `Y`. Это намеренно?»
3. Если намеренно — этот шаг превращается в behavioral-задачу с Requirements Delta.
4. Если ненамеренно — откати поведенческое изменение, оставь только структурный рефакторинг.

## См. также

- `$refactoring-diagnosis` — диагностика и план refactoring steps
- `$refactoring-gates` — Definition of Done для рефакторинга
- `$refactoring-legacy-safety` — безопасный рефакторинг легаси
