#!/usr/bin/env node
/**
 * Hook: subagentStop — требование Self-Check Report у writable-исполнителей.
 *
 * Если завершившийся субагент выглядел как исполнитель задачи плана
 * (в промпте — task-файл NN-*.md / C<N>-NN-*.md), а финальный ответ не содержит
 * блока «## ✅ Self-Check Report» — возвращает followup_message с требованием
 * выполнить ⛔ SELF-CHECK. Плановый лимит повторов задаёт loop_limit в hooks.json.
 *
 * Fail mode: fail open.
 */

import { readHookInput } from './lib/hook-io.mjs';

const SELF_CHECK_MARKER = '## ✅ Self-Check Report';
const TASK_FILE_RE = /(C[0-9]+-)?[0-9]{2}-[a-z0-9-]+\.md/;
const READONLY_HINTS = /(readonly|read-only|task-reviewer|critique-reviewer|qa-engineer|test-strategist|explore|проверь задачу|проведи ревью)/i;
const READONLY_ROLES = new Set(['architect-reviewer', 'cto-reviewer', 'strict-plan-reviewer', 'task-executability-and-coherence']);

try {
  const input = await readHookInput();
  if (input.__problem) throw new Error(input.__problem);
  const prompt = typeof input.prompt === 'string' ? input.prompt : '';
  const output = typeof input.output === 'string'
    ? input.output
    : typeof input.final_message === 'string' ? input.final_message : '';

  const type = String(input.subagent_type || '').toLowerCase();
  const looksLikeExecutorTask = TASK_FILE_RE.test(prompt) && !READONLY_ROLES.has(type) && !READONLY_HINTS.test(`${type}\n${prompt}`);

  if (looksLikeExecutorTask && output && !output.includes(SELF_CHECK_MARKER)) {
    process.stdout.write(JSON.stringify({
      followup_message:
        'Hook selfcheck-guard: финальный ответ не содержит блока «## ✅ Self-Check Report». ' +
        'Прочитай секцию ⛔ SELF-CHECK в конце task-файла, выполни перечисленные проверки ' +
        '(с реальными exit codes) и заверши ответ блоком «## ✅ Self-Check Report».',
    }) + '\n');
    process.exit(0);
  }
} catch (e) {
  // Хук не блокирует, но о том, что проверка не состоялась, должно быть видно.
  process.stderr.write(`selfcheck-guard: ответ исполнителя не проверен — ${e.message}\n`);
  process.stdout.write(JSON.stringify({}) + '\n');
  process.exit(1);
}

process.stdout.write(JSON.stringify({}) + '\n');
process.exit(0);
