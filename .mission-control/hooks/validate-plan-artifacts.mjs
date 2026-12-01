#!/usr/bin/env node
/**
 * Hook: afterFileEdit — машинная валидация plan-артефактов.
 *
 * Срабатывает на правку state.json / 00-checklist.md внутри папки плана:
 *   - схема state.json v3 (словарь статусов, execution_mode, И7, инварианты close);
 *   - done только при Task Review pass и per-agent verification pass; in_progress|closed
 *     только при выполненных раундах критики плана;
 *   - И11: синхронизация статуса 00-checklist.md ↔ state.json;
 *   - кросс-проверка completed subagent_evidence против .subagent-audit.jsonl.
 *
 * Errors → exit 2 (блок) + agent_message с конкретикой.
 * Warnings → allow + agent_message.
 *
 * CLI-режим (для ручного прогона в целевом репо):
 *   node .cursor/hooks/validate-plan-artifacts.mjs --check <plan-dir | state.json>
 */

import path from 'node:path';
import { readHookInput, loadHookConfig, workspaceRoot, artifactsCheck } from './lib/hook-io.mjs';
import { validatePlanDir } from './lib/state-checks.mjs';

function respond(obj, exitCode) {
  process.stdout.write(JSON.stringify(obj) + '\n');
  process.exit(exitCode);
}

// ── CLI-режим ────────────────────────────────────────────────────────────────
if (process.argv[2] === '--check') {
  const target = path.resolve(process.argv[3] || '.');
  const dir = path.basename(target) === 'state.json' ? path.dirname(target) : target;
  let limits;
  try {
    limits = loadHookConfig().limits;
  } catch (e) {
    console.log(`[FAIL] ${e.message}`);
    console.log('1 error(s), 0 warning(s)');
    process.exit(1);
  }
  const { errors, warnings } = validatePlanDir(dir, { limits });
  for (const e of errors) console.log(`[FAIL] ${e}`);
  for (const w of warnings) console.log(`[WARN] ${w}`);
  console.log(`${errors.length} error(s), ${warnings.length} warning(s)`);
  process.exit(errors.length > 0 ? 1 : 0);
}

// ── Hook-режим ───────────────────────────────────────────────────────────────
const input = await readHookInput();
const root = workspaceRoot(input);

// Нет пути — нечего сопоставить с каталогом планов. Это отказ, а не «не plan-артефакт»:
// иначе хук, которому рантайм передаёт путь под другим ключом, молчал бы всегда.
const editedPath = String(input.file_path || input.filePath || input.path || input.file || '');
if (input.__problem || !editedPath) {
  const why = input.__problem || 'во входе нет пути файла (file_path)';
  respond({
    permission: 'deny',
    user_message: `Hook validate-plan-artifacts: путь файла не получен (${why}).`,
    agent_message: `validate-plan-artifacts не получил путь изменённого файла (${why}) и не может определить, plan-артефакт ли это. Проверь правку вручную: ${artifactsCheck} <plan-dir>; регистрацию хука — node <mission-control>/scripts/install.mjs --target . --verify.`,
  }, 2);
}

const rel = path.normalize(path.isAbsolute(editedPath) ? path.relative(root, editedPath) : editedPath).split(path.sep).join('/');
const base = path.basename(rel);

let config;
try {
  config = loadHookConfig();
} catch (e) {
  // Каталог планов неизвестен. Для файлов с именами plan-артефактов это отказ.
  if (base !== 'state.json' && base !== '00-checklist.md') respond({ permission: 'allow' }, 0);
  respond({
    permission: 'deny',
    user_message: 'Hook validate-plan-artifacts: конфиг хуков не читается — правка не проверена.',
    agent_message: `Правка ${rel} не проверена: ${e.message}`,
  }, 2);
}
const planRoot = String(config.agentPlanPath || 'agent-plans');

const isPlanArtifact =
  rel.startsWith(planRoot + '/') &&
  !rel.includes('_template') &&
  (base === 'state.json' || base === '00-checklist.md');

if (!isPlanArtifact) respond({ permission: 'allow' }, 0);

const planDir = path.join(root, path.dirname(rel));
const { errors, warnings } = validatePlanDir(planDir, { limits: config.limits });

if (errors.length > 0) {
  respond({
    permission: 'deny',
    user_message: `Hook validate-plan-artifacts: ${errors.length} ошибок в ${path.dirname(rel)}.`,
    agent_message:
      `Валидация plan-артефактов провалена (${path.dirname(rel)}):\n` +
      errors.map((e) => `- ${e}`).join('\n') +
      '\nИсправь артефакты согласно схеме docs/ai-system/schemas/state.schema.json. ' +
      `Ручная проверка: ${artifactsCheck} <plan-dir>.`,
  }, 2);
}

if (warnings.length > 0) {
  respond({
    permission: 'allow',
    agent_message:
      `Валидация plan-артефактов: warnings (${path.dirname(rel)}):\n` +
      warnings.map((w) => `- ${w}`).join('\n'),
  }, 0);
}

respond({ permission: 'allow' }, 0);
