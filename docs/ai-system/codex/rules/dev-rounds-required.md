# Dev Task Evidence

Когда dev-agent task помечается как выполненная (в `00-checklist.md`, в чате или в `state.json`), финальный ответ агента содержит `## ✅ Self-Check Report` по `$dev-rounds-loop` (Pre-Brief → Implement → Validation → Self-Check):

- Pre-Brief (что меняется, инварианты, impact, проверка на паттерны сокрытия);
- команды валидации, **фактически запущенные** в этой сессии, с кодами выхода (`echo "N/A — commands.typecheck не задан в .install-config.yml"`, `echo "N/A — commands.lint не задан в .install-config.yml"`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error`, `"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release`);
- End-User Observable Check или `N/A — no externally observable behavior`;
- известные ограничения (что не сделано или не проверено);
- уверенность завершения `(Уверенность: X/10, <обоснование>)`.

Блок `## Round log` (R1–R5) и `state.json.agents[].verification.round_log` с 1.16.0 не требуются: критику diff ведёт независимый `task-reviewer`.

## Гейт принятия

Plan Executor НЕ ставит `state.json.agents[].status = "done"`, если в финальном ответе нет Self-Check Report, явных кодов выхода команд валидации или строки уверенности — задача возвращается агенту. Команды исполнитель гоняет таргетно по своему пакету; полный прогон — один раз у Plan Executor (Шаг 1.5, `mc-plan verify-task`). Он и Task Review остаются обязательными.
