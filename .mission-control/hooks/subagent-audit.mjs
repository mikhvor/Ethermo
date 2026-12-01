#!/usr/bin/env node
/**
 * Hook: subagentStart / subagentStop — независимый аудит-лог запусков субагентов.
 *
 * Пишет <активный план>/.subagent-audit.jsonl — sidecar-журнал, который ведёт
 * hook-процесс (не LLM). Контракт evidence (@subagent-gate): запись completed
 * subagent_evidence в state.json валидна, только если аудит-лог зафиксировал
 * реальный запуск/завершение субагента (сверку выполняет
 * lib/state-checks.mjs § validateEvidenceAgainstAudit: по роли запуска, а где роль
 * неизвестна — по числу).
 *
 * `prompt_head` — первые 200 символов промпта субагента; по нему определяется роль
 * («You are <Role>» либо ссылка на файл роли). Поле в payload рантаймы называют
 * по-разному, поэтому читаются `prompt`, `task`, `description`. `null` — промпт не
 * передан, роль запуска неизвестна.
 *
 * Поле `model` (1.15.0) — фактическая модель субагента, если рантайм передаёт её
 * в payload хука; `null` — «рантайм не сообщил», а не «совпадает». По нему
 * контролёр `/proposal-pipeline` проверяет, что ревьюеры запускались на модели
 * профиля `Reviewer`. validate-plan-artifacts поле не читает.
 *
 * Fail mode: fail open — аудит не должен останавливать работу при собственной
 * ошибке (деградация до поведения 1.5.0).
 */

import fs from 'node:fs';
import path from 'node:path';
import { readHookInput, loadHookConfig, workspaceRoot, findActivePlan } from './lib/hook-io.mjs';

function promptHead(input) {
  for (const key of ['prompt', 'task', 'description']) {
    if (typeof input[key] === 'string' && input[key].trim()) return input[key].trim().slice(0, 200);
  }
  return null;
}

try {
  const input = await readHookInput();
  if (input.__problem) throw new Error(input.__problem);
  const config = loadHookConfig();
  const root = workspaceRoot(input);

  const event = String(input.hook_event_name || input.event || (input.status ? 'subagentStop' : 'subagentStart'));

  const plan = findActivePlan(root, String(config.agentPlanPath || 'agent-plans'));
  if (plan) {
    const model = input.model || input.subagent_model || input.subagentModel || input.tool_input?.model || null;
    const entry = {
      event: event.includes('Stop') || event.includes('stop') ? 'subagentStop' : 'subagentStart',
      ts: new Date().toISOString(),
      subagent_type: input.subagent_type || input.subagentType || null,
      subagent_id: input.subagent_id || input.id || null,
      model: typeof model === 'string' && model.trim() !== '' ? model.trim() : null,
      status: input.status || null,
      // Первые 200 символов промпта — по ним валидатор определяет роль запуска.
      // Рантаймы называют поле по-разному: `prompt` (адаптер Claude Code), `task` (Cursor).
      // Пустая строка записывается как null: «промпт не передан» — отдельное состояние.
      prompt_head: promptHead(input),
    };
    fs.appendFileSync(path.join(plan.dir, '.subagent-audit.jsonl'), JSON.stringify(entry) + '\n');
  }
} catch (e) {
  // Хук аудиторный и запуск субагента не блокирует, но пропущенная запись не должна
  // быть тихой: без неё evidence в state.json позже не сойдётся с журналом.
  process.stderr.write(`subagent-audit: запись в журнал не сделана — ${e.message}\n`);
  process.stdout.write(JSON.stringify({}) + '\n');
  process.exit(1);
}

process.stdout.write(JSON.stringify({}) + '\n');
process.exit(0);
