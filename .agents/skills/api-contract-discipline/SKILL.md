---
name: api-contract-discipline
description: Use when a task changes public API, DTO, schema, SDK, events, or cross-agent contracts.
---

# API Contract Discipline

## Goal

Prevent silent contract drift between backend, frontend, tests, SDKs, and downstream agents.

## Checklist

1. Identify the contract:
   - route/event/function/schema/DTO name;
   - producers and consumers;
   - task files that depend on it.
2. Classify the change:
   - compatible: additive optional field, new endpoint, widened accepted input;
   - breaking: removed/renamed field, changed meaning, stricter validation, changed status/error shape.
3. For breaking changes:
   - add migration plan;
   - update dependent tasks or create follow-up task;
   - notify downstream assignees in Cross-Agent Context;
   - add regression tests.
4. Verify consumers:
   - affected unit/integration tests exit 0;
   - consumer build/typecheck exit 0;
   - runtime/import smoke if applicable.

## Forbidden

- Changing public response shapes silently.
- Updating producer without consumer verification.
- Using tests to normalize a new contract that was not reflected in `00-checklist.md` / task files.
