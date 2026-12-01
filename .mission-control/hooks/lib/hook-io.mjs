/**
 * Общие утилиты hook-скриптов: чтение stdin JSON, ответы, конфиг.
 * Dependency-free (только node:*).
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';

const hookDir = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const runtime = path.basename(path.dirname(hookDir));
export const artifactsCheck = `node ${runtime === '.mission-control' ? runtime : '.cursor'}/hooks/validate-plan-artifacts.mjs --check`;

/**
 * Читает весь stdin и парсит JSON. Пустой или битый вход не превращается в «нечего
 * проверять»: возвращается объект с полем `__problem` (причина), и хук обязан на него
 * ответить — блокирующий отказом, аудиторный сообщением в stderr.
 */
export async function readHookInput() {
  const chunks = [];
  for await (const chunk of process.stdin) chunks.push(chunk);
  const raw = Buffer.concat(chunks).toString('utf8').trim();
  if (!raw) return { __problem: 'stdin пуст' };
  try {
    const parsed = JSON.parse(raw);
    return parsed && typeof parsed === 'object' && !Array.isArray(parsed) ? parsed : { __problem: 'stdin — не JSON-объект' };
  } catch (e) {
    return { __problem: `stdin — невалидный JSON (${e.message})` };
  }
}

export function allow() {
  process.stdout.write(JSON.stringify({ permission: 'allow' }) + '\n');
  process.exit(0);
}

export function deny(userMessage, agentMessage) {
  process.stdout.write(JSON.stringify({
    permission: 'deny',
    user_message: userMessage,
    agent_message: agentMessage || userMessage,
  }) + '\n');
  process.exit(2);
}

export function ask(userMessage, agentMessage) {
  process.stdout.write(JSON.stringify({
    permission: 'ask',
    user_message: userMessage,
    agent_message: agentMessage || userMessage,
  }) + '\n');
  process.exit(0);
}

/**
 * Загружает hooks-config.json (рендерится установщиком рядом со скриптами).
 * Формат: { "agentPlanPath": "plans", "baseBranch": "main", "debugOutputAllowlist": ["e2e/", "scripts/"] }
 *
 * Отсутствующий или битый файл — исключение с причиной, а не значения по умолчанию:
 * с дефолтами проверки версии, release-train и каталога планов исчезали бы молча.
 */
export function loadHookConfig() {
  const configPath = path.join(hookDir, 'hooks-config.json');
  const fix = 'Восстанови файл: node <mission-control>/scripts/install.mjs --target . --upgrade';
  let raw;
  try {
    raw = fs.readFileSync(configPath, 'utf8');
  } catch (e) {
    throw new Error(`конфиг хуков не прочитан (${configPath}: ${e.code || e.message}). ${fix}`);
  }
  try {
    const parsed = JSON.parse(raw);
    if (!parsed || typeof parsed !== 'object' || Array.isArray(parsed)) throw new Error('ожидался JSON-объект');
    return parsed;
  } catch (e) {
    throw new Error(`конфиг хуков невалиден (${configPath}: ${e.message}). ${fix}`);
  }
}

/** Корень workspace: из input (Cursor передаёт `workspace_roots[]`), env или cwd. */
export function workspaceRoot(input) {
  const roots = input.workspace_roots;
  if (Array.isArray(roots) && typeof roots[0] === 'string' && roots[0]) return roots[0];
  return input.workspace_root || input.cwd || process.env.CURSOR_WORKSPACE_ROOT || process.cwd();
}

/**
 * Находит активный план: state.json со status=in_progress (самый свежий updated),
 * иначе самый свежий draft. Возвращает { dir, state } или null.
 */
export function findActivePlan(root, agentPlanPath) {
  const plansRoot = path.join(root, agentPlanPath);
  if (!fs.existsSync(plansRoot)) return null;
  const candidates = [];
  for (const e of fs.readdirSync(plansRoot, { withFileTypes: true })) {
    if (!e.isDirectory() || e.name.startsWith('_template')) continue;
    const statePath = path.join(plansRoot, e.name, 'state.json');
    if (!fs.existsSync(statePath)) continue;
    try {
      const state = JSON.parse(fs.readFileSync(statePath, 'utf8'));
      candidates.push({ dir: path.join(plansRoot, e.name), state });
    } catch {
      // битый state.json пропускаем — его поймает validate-plan-artifacts
    }
  }
  const byUpdated = (a, b) => String(b.state.updated || '').localeCompare(String(a.state.updated || ''));
  const inProgress = candidates.filter((c) => c.state.status === 'in_progress').sort(byUpdated);
  if (inProgress.length > 0) return inProgress[0];
  const drafts = candidates.filter((c) => c.state.status === 'draft').sort(byUpdated);
  return drafts[0] || null;
}
