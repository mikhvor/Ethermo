# Plan File Commit Instruction

- Когда пользователь просит закоммитить обновления plan-файлов, стейдж и коммить ТОЛЬКО plan-related файлы (`agent-plans/**`, plan verification файлы и связанная plan-документация) и избегай несвязанных изменений.
- Не смешивай plan-обновления с продуктовыми изменениями кода в одном коммите.
- Используй format коммитов из `$git-commit-conventions`.

## Типичный pattern

```bash
git add agent-plans/<plan-folder>/
git commit -m "plan: <action> for <plan-id>"
```

Примеры `<action>`:
- `initialize` — создание нового плана
- `update state.json` — обновление статусов
- `add fix cycle <N>` — добавление fix cycle
- `verification gate pass` — фиксация результата гейта
- `close` — закрытие плана
