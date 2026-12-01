---
name: design-specifications
description: Формат дизайн-спецификаций для UI/UX и Architecture агентов. Code-first подход через TypeScript-токены, ASCII-аннотированные мокапы и component specs. Без Figma/Sketch.
---

# Design Specifications Format

**Для кого:** Designer-агенты (`designer-agent.template.md` с профилем `ui-ux` или `architecture`), Dev-агенты (потребители specs)

**Когда использовать:** при создании новых UI компонентов, страниц, фич; при описании архитектурных контрактов

## Проблема

В локальной AI-driven разработке **НЕТ Figma/Sketch**. Нужен формат спецификаций, который:

- Работает локально (всё в git)
- Machine-readable (AI агенты понимают)
- Human-readable (reviewable в PR)
- Testable (можно проверить в коде)
- Versioned (git history)

## Спека описывает текущее поведение (rule owner)

Спека (`docs/design-specs/**`, `docs/specs/**`) — фиксация того, как система работает **сейчас**. Агенты сверяются с ней «как должно быть». Спека не описывает, что надо сделать, и не хранит историю.

| Что | Где живёт |
|---|---|
| Поведение, контракты, инварианты, состояния, токены, layouts, селекторы, бюджеты | спека |
| Целевое состояние до реализации | proposal; `00-checklist.md` § Requirements (Delta) плана |
| Порядок исполнения, lifecycle серверов, установка, кто что тестирует, чеклисты handoff | план (`agent-plans/<plan>/`) и промты исполнителей |
| Прежний текст, кто и когда решил, ревью-провенанс | git (`git log`, `git show <sha>:<path>`), коммит-сообщение |

Спека правится **в ветке плана** (задача designer в Stage-0 или Spec Merge Gate) и попадает в `master` вместе с кодом. На `master` спека не обгоняет код.

Запрещено в спеке: пометки будущего состояния («вводится планом X»), цитаты старого текста («До мержа», «Прежний текст»), даты сверки («приведено к коду <дата>»), теги планов, execution order/lifecycle/installer, ревью-провенанс в тегах уверенности, секция `## Confidence`.

Проверка (Spec Merge Gate, `docs/ai-system/codex/roles/architect.md`; ненулевой exit = FAIL):

```bash
! rg -n "вводится план|До мержа|приведено к коду|Прежний текст" docs/specs docs/design-specs
```

## Структура

Каждый новый UI компонент / фича / архитектурный контракт получает design spec в формате Markdown + TypeScript:

```
docs/design-specs/
├── components/
│   ├── <component-1>.md
│   └── <component-2>.md
├── pages/
│   └── <page-name>.md
└── tokens/
    ├── colors.md
    ├── typography.md
    └── spacing.md
```

## Шаблон: Component Spec

```markdown
# Component: <ComponentName>

**Owner:** <designer-instance>
**Status:** Draft / Review / Approved
**Implements:** docs/proposals/<type>-<topic>.md
**Package:** <path/to/component/>

---

## Design Tokens

\`\`\`typescript
// <path>/tokens.ts

export const <componentName>Tokens = {
  layout: {
    desktop: { width: 480, padding: 32 },
    tablet: { width: 560, padding: 28 },
    mobile: { width: 'calc(100vw - 32px)', padding: 24 },
  },
  typography: {
    title: {
      desktop: { size: 32, weight: 700, lineHeight: 1.2 },
      mobile: { size: 24, weight: 700, lineHeight: 1.25 },
    },
  },
  colors: {
    primary: { background: '#10b981', text: '#ffffff' },
  },
  spacing: { titleToBody: 16, bodyToButtons: 24 },
  visual: { borderRadius: 16, boxShadow: '0 20px 40px rgba(0,0,0,0.3)' },
  animation: { enter: { duration: 300, easing: 'cubic-bezier(0.16, 1, 0.3, 1)' } },
} as const;
\`\`\`

---

## Visual States

### State 1: <название>

**Annotated Layout (Desktop):**

\`\`\`
              480px width
        ┌─────────────────────────┐
        │ [×]                ↑    │ ← Close: 32×32, top-right 16px
     32 │                    32   │
     px │       Icon         px   │ ← Icon: 64×64, centered
        │                    ↓    │
        │     Title               │ ← Title: 32px/700, centered
        │                         │
        │  Body text              │ ← Body: 18px/400
        │                         │
        │ [Action]   [Secondary]  │ ← Buttons: 48px height
        │                         │
        └─────────────────────────┘
\`\`\`

**Color palette:** ...
**Animations:** ...

### State 2: ...

---

## Responsive Breakpoints

| Breakpoint | Width | Modal Width | Title | Padding | Buttons |
|---|---|---|---|---|---|
| Mobile | 375-767 | calc(100vw - 32px) | 24px | 24px | Vertical |
| Tablet | 768-1023 | 560px | 28px | 28px | Horizontal |
| Desktop | 1024+ | 480px | 32px | 32px | Horizontal |

---

## Accessibility

### Color Contrast (WCAG AA)

| Element | Foreground | Background | Ratio | Pass |
|---|---|---|---|---|
| Title | #ffffff | #10b981 | 3.8:1 | Needs review |

### Keyboard navigation, screen reader support, reduced motion

(адаптируй под компонент)

---

## Component API

\`\`\`typescript
interface <ComponentName>Props {
  // Required
  prop1: string;
  // Optional
  prop2?: number;
  onAction?: () => void;
}
\`\`\`

---

## Testing Requirements

Component tests, E2E tests, visual regression.

---

## Dependencies

**Requires from <other agent>:** <type/event/contract>
**Provides to <consumer>:** <design tokens / component>

---

## Approval Checklist

- [ ] All design tokens defined with exact values
- [ ] All states (включая loading/error) специфицированы
- [ ] Responsive behavior для всех breakpoints
- [ ] Color contrast checked (WCAG AA)
- [ ] Keyboard navigation documented
- [ ] Reduced motion fallback defined
- [ ] Performance budget defined
- [ ] Edge cases handled
- [ ] Testing requirements listed
```

Чеклист и уверенность в спецификации — в ответе/коммите designer, не в файле спеки.

---

## Best Practices

### DO

1. **TypeScript для tokens** — machine-readable, type-safe.
2. **Аннотированные ASCII диаграммы** — точные пиксели.
3. **Документируй ВСЕ состояния** — loading, error, empty, success.
4. **Color contrast** — таблица с ratios.
5. **Responsive behavior** — для ВСЕХ breakpoints.
6. **Animation specs** — duration, easing, keyframes.
7. **i18n strategy** — text overflow, RTL, max lengths.
8. **Dependencies** — что нужно от других агентов.
9. **Acceptance criteria** — checklist для handoff.
10. **Versioning** — commit в git.

### DON'T

1. **Figma/Sketch** — недоступны AI-агентам.
2. **Vague terms** — «зелёный/золотой» → используй hex codes.
3. **Skip edge cases** — empty states, errors, timeouts.
4. **Skip accessibility** — WCAG compliance обязателен.
5. **Magic numbers** — `300ms` → почему? задокументируй reasoning.
6. **Desktop only** — mobile-first или mobile-aware.
7. **Skip loading states** — всегда показывай, что происходит.
8. **Hardcoded text** — используй i18n keys.
9. **Ignore performance** — define budgets upfront.
10. **Specs без approval** — получи sign-off перед implementation.

---

## Integration with Workflow

### Designer создаёт spec

1. Задачей в Stage-0 ветки плана создай/обнови spec в `docs/design-specs/` (целевое состояние берётся из proposal)
2. Define ALL tokens в TypeScript
3. Document ALL states
4. Check accessibility
5. Commit в ветку плана — спека попадёт в `master` вместе с кодом
6. Mark «Ready for Review»

### Dev-агент реализует

1. Прочитай design spec
2. Скопируй tokens в реализацию
3. Следуй annotated layouts точно
4. Напиши тесты по testing requirements
5. Если spec неясен — спроси Designer-а (НЕ гадай!)

### Reviewer проверяет

1. Сравни implementation со spec
2. Проверь, что все tokens используются (нет hardcoded values)
3. Verify все states реализованы
4. Run accessibility audit
5. Approve или request changes

---

## Notes

Полная развёрнутая версия spec может быть избыточна для простых компонентов — используй abbreviated формат (только ключевые tokens + states + tests).

Для архитектурных design specs (профиль `architecture`) фокус смещается с visual на API контракты, диаграммы потоков данных, integration patterns. ASCII диаграммы остаются актуальны для архитектурных контрактов.
