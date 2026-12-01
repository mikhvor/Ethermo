---
name: e2e-test-patterns
description: Use when planning, writing, or reviewing E2E tests and selectors.
---

# E2E Test Patterns

## Rules

- Prefer user-visible roles/text and stable `data-testid` selectors from source.
- Do not use CSS classes or generated ids as primary selectors.
- Do not use fixed sleeps (`waitForTimeout`, `sleep`); use explicit waits and assertions.
- Tests must be independent and order-agnostic.
- A focused run is valid for development feedback, not Verification Gate PASS evidence.

## Skip / Fixme Discipline

- `test.fixme` or skip is forbidden for product bugs.
- Skip is allowed only for out-of-scope future work with:
  - reason;
  - unblock condition;
  - owner or tracking reference.

## FOUND_BUG

When an E2E test reveals a product bug:

1. Keep the failing test if it reliably reproduces the bug.
2. Stop writing remaining scenarios for that task.
3. Record owner and reproduction evidence.
4. Hand off through Plan Executor / Orchestrator fix-cycle flow.
