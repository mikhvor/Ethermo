---
name: refactoring-gates
description: Use when you need refactoring Definition of Done and verification gates for safe incremental changes.
---

# Refactoring Gates (DoD)

## Goal

Сделать рефакторинг **проверяемым**: маленькие шаги + понятный diff + минимальный набор проверок, доказывающий «поведение не сломалось».

## Checklist

### 1) Ограничь размер изменения

- Если `git diff --stat` показывает **много файлов** или **много строк** — разбей на несколько PR/коммитов по независимым шагам.
- Сначала механика (rename / extract / seams), потом более глубокие перемещения логики.

### 2) Минимальные проверки проекта (repo-level)

Для большинства рефакторингов:

```bash
echo "N/A — commands.lint не задан в .install-config.yml"
echo "N/A — commands.typecheck не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error
```

Если менялся формат/стиль:

```bash
echo "N/A — commands.format_check не задан в .install-config.yml"  # или echo "N/A — commands.format не задан в .install-config.yml" + повторная проверка
```

### 3) Точечные проверки (модуль/пакет)

Если изменения локальны и нужен быстрый цикл — запусти проверки только для затронутого модуля (используй фильтр package manager-а: `pnpm --filter`, `cargo test -p`, `go test ./<package>`, и т.д.).

### 4) Доказательство «поведение не изменилось»

Выбери минимум одно:

- Существующие тесты покрывают изменённый участок и зелёные ДО и ПОСЛЕ
- Добавлены characterization tests (см. `$refactoring-legacy-safety`)
- Есть короткая runtime-проверка (curl / ручной сценарий), если это boundary-изменение

### 5) Артефакт в ответе (что писать пользователю/в PR)

```
## Verified

- [x] lint (echo "N/A — commands.lint не задан в .install-config.yml"): exit 0
- [x] typecheck (echo "N/A — commands.typecheck не задан в .install-config.yml"): exit 0
- [x] unit tests ("C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe" --test-dir build -C Release --output-on-failure --no-tests=error): exit 0
- [x] runtime (если применимо): <что именно проверено>
- Уверенность behavior preservation: (Уверенность: X/10, <2-8 слов>)
```

## Notes

- «Поведение не менялось» без проверок — это заявление без доказательств. Делай его проверяемым.
- См. `docs/ai-system/codex/rules/refactoring-safety.md` для пред-set правил.
- Если в diff обнаружено поведенческое изменение (даже мелкое) — эскалация по правилу из docs/ai-system/codex/rules/refactoring-safety.md.
