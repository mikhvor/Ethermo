---
name: visual-frontend-quality
description: Use when planning, implementing, or reviewing UI/visual work that needs saved design evidence.
---

# Visual Frontend Quality

## Contract

- Trigger: new UI, large visual changes, disputed visual quality, responsive/accessibility review.
- Output: saved evidence and acceptance criteria, not chat-only impressions.
- Scope: generic UI quality; project design systems add their own constraints.

## Checklist

- States covered: loading, empty, error, success, disabled.
- Breakpoints covered: narrow, typical, wide.
- Accessibility: keyboard path, focus, labels, contrast notes.
- Interaction: hover/focus/active, async transitions, error recovery.
- Data honesty: realistic long/empty values, not only perfect demo data.
- Testability: stable selectors or roles documented for E2E.

## Required Evidence

- `Design Decisions` block with alternatives and rationale.
- Saved artifact path (`docs/design-specs`, plan artifact, screenshot, or demo route).
- Confidence `(Уверенность: X/10)` with visual evidence basis.

## Forbidden

- Declaring visual PASS from chat-only memory.
- Adding a second UI stack or dependency without approval.
- Hiding accessibility or responsive gaps as "polish".
