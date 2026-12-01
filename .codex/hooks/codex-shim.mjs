#!/usr/bin/env node
/** Map native Codex hooks to the shared Mission Control checks. */
import fs from 'node:fs';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { createInterface } from 'node:readline';
import { fileURLToPath } from 'node:url';

const mode = process.argv[2];
const events = {
  'pre-bash': 'PreToolUse',
  'post-patch': 'PostToolUse',
  'subagent-start': 'SubagentStart',
  'subagent-stop': 'SubagentStop',
};
const installRoot = path.resolve(path.dirname(fileURLToPath(import.meta.url)), '..', '..');
const hooksDir = path.join(installRoot, '.mission-control/hooks');

function gitRoot(cwd) {
  const result = spawnSync('git', ['-C', cwd, 'rev-parse', '--show-toplevel'], {
    encoding: 'utf8', timeout: 3000, windowsHide: true,
  });
  return result.status === 0 && result.stdout.trim() ? path.normalize(result.stdout.trim()) : null;
}

function rootFor(cwd, isGit = false) {
  const root = gitRoot(cwd);
  if (isGit) return root || cwd;
  // A project install can itself be in a subdirectory of a Git checkout.
  const relative = path.relative(installRoot, cwd);
  const insideInstall = !relative || (relative !== '..' && !relative.startsWith('..' + path.sep) && !path.isAbsolute(relative));
  if (!insideInstall) return root || cwd;
  if (root && root !== installRoot && root.startsWith(installRoot + path.sep)) return root;
  return installRoot;
}

function runCheck(name, payload, timeout) {
  const child = spawnSync(process.execPath, [path.join(hooksDir, name)], {
    cwd: installRoot,
    encoding: 'utf8',
    input: JSON.stringify(payload),
    timeout,
    windowsHide: true,
  });
  let answer;
  if (!child.error && (child.status === 0 || child.status === 2)) {
    try { answer = JSON.parse(child.stdout); } catch { /* report invalid output below */ }
  }
  if (!answer || typeof answer !== 'object' || Array.isArray(answer)) {
    throw new Error(`${name}: ${child.error?.message || child.stderr?.trim().slice(0, 400) || 'неверный ответ'}`);
  }
  if (child.status === 2 && answer.permission !== 'deny') {
    throw new Error(`${name}: код завершения 2 без отказа`);
  }
  return answer;
}

function checkedPermission(answer) {
  if (!['allow', 'deny', 'ask'].includes(answer.permission)) throw new Error('проверка не вернула разрешение');
  return answer.permission;
}

function denyCommand(reason) {
  return {
    hookSpecificOutput: {
      hookEventName: 'PreToolUse',
      permissionDecision: 'deny',
      permissionDecisionReason: reason,
    },
  };
}

function preBash(input, cwd) {
  const { command } = input.tool_input ?? {};
  if (typeof command !== 'string' || !command.trim()) throw new Error('нет tool_input.command');
  if (!/\bgit\b/i.test(command)) return;
  const result = runCheck('git-guard.mjs', {
    command, cwd, workspace_root: rootFor(cwd, true), hook_event_name: 'beforeShellExecution',
  }, 20000);
  switch (checkedPermission(result)) {
    case 'deny':
      return denyCommand(result.agent_message || result.user_message || 'Git-команда заблокирована');
    case 'ask':
      // PreToolUse cannot request approval in Codex. Keep the requirement actionable.
      return denyCommand(`${result.agent_message || result.user_message} Если операция нужна, её выполняет пользователь в своём терминале.`);
    default:
      return;
  }
}

function patchPaths(patch) {
  if (typeof patch !== 'string' || !patch.includes('*** Begin Patch')) {
    throw new Error('нет текста правки apply_patch в tool_input.command');
  }
  const matches = patch.matchAll(/^\*\*\* (?:(?:Add|Delete|Update) File|Move to): (.+)$/gm);
  const files = [...matches].map((match) => match[1].trimEnd());
  if (!files.length) throw new Error('нет путей к файлам в apply_patch');
  return files;
}

function postPatch(input, cwd) {
  const files = patchPaths(input.tool_input?.command);
  const artifacts = new Map();
  for (const file of files) {
    const absolute = path.resolve(cwd, file);
    if (['state.json', '00-checklist.md'].includes(path.basename(absolute))) {
      artifacts.set(path.dirname(absolute), absolute);
    }
  }
  const errors = [];
  const warnings = [];
  for (const file of artifacts.values()) {
    let dir = path.dirname(file);
    while (!fs.existsSync(dir) && path.dirname(dir) !== dir) dir = path.dirname(dir);
    const result = runCheck('validate-plan-artifacts.mjs', {
      cwd, file_path: file, workspace_root: rootFor(dir), hook_event_name: 'afterFileEdit',
    }, 10000);
    const permission = checkedPermission(result);
    const msg = result.agent_message || result.user_message;
    if (permission === 'deny') errors.push(msg || 'Правка плана требует исправления');
    else if (msg) warnings.push(msg);
  }
  if (errors.length) return { decision: 'block', reason: errors.join('\n\n') };
  if (warnings.length) {
    return { hookSpecificOutput: { hookEventName: 'PostToolUse', additionalContext: warnings.join('\n\n') } };
  }
}

// Rollout format is a best-effort fallback. Native event fields remain authoritative.
async function readLatestTask(transcript) {
  if (typeof transcript !== 'string' || !transcript) return '';
  const taskText = (text) => {
    if (typeof text !== 'string') return false;
    const value = text.trimStart();
    return value && !/^(?:<hook_prompt\b|<environment_context\b|# AGENTS\.md instructions for )/.test(value);
  };
  try {
    const lines = createInterface({ input: fs.createReadStream(transcript), crlfDelay: Infinity });
    let latest = '';
    for await (const line of lines) {
      let row;
      try { row = JSON.parse(line); } catch { continue; }
      const payload = row?.payload;
      let value;
      if (row?.type === 'event_msg' && payload?.type === 'user_message' && typeof payload.message === 'string') {
        value = payload.message;
      } else if (row?.type === 'response_item' && payload?.type === 'message' && payload.role === 'user' && Array.isArray(payload.content)) {
        value = payload.content.filter((part) => part?.type === 'input_text' && taskText(part.text)).map((part) => part.text).join('\n');
      }
      // Codex uses user messages for project context and hook follow-ups as well.
      if (taskText(value)) latest = value;
    }
    return latest;
  } catch {
    return '';
  }
}

async function subagent(input, cwd) {
  if (typeof input.agent_id !== 'string' || !input.agent_id || typeof input.agent_type !== 'string' || !input.agent_type) {
    throw new Error('нет agent_id или agent_type');
  }
  const stop = mode === 'subagent-stop';
  const prompt = stop ? await readLatestTask(input.agent_transcript_path) : '';
  const payload = {
    cwd,
    workspace_root: rootFor(cwd),
    hook_event_name: stop ? 'subagentStop' : 'subagentStart',
    subagent_type: input.agent_type,
    subagent_id: input.agent_id,
    model: input.model,
    prompt,
    status: stop ? 'completed' : null,
  };
  if (stop && prompt) {
    const result = runCheck('selfcheck-guard.mjs', { ...payload, output: input.last_assistant_message }, 10000);
    if (result.followup_message) {
      if (!input.stop_hook_active) return { decision: 'block', reason: result.followup_message };
      payload.status = 'failed';
    }
  }
  runCheck('subagent-audit.mjs', payload, 10000);
}

function reportFailure(error) {
  const reason = `Mission Control (${mode}): ${error.message}`;
  if (mode === 'pre-bash') return denyCommand(reason);
  if (mode === 'post-patch') return { decision: 'block', reason };
  return { systemMessage: reason };
}

async function main() {
  const chunks = [];
  for await (const chunk of process.stdin) chunks.push(chunk);
  const input = JSON.parse(Buffer.concat(chunks).toString('utf8'));
  if (!Object.hasOwn(events, mode) || !input || input.hook_event_name !== events[mode]) {
    throw new Error('неожиданное событие хука');
  }
  if (typeof input.cwd !== 'string' || !path.isAbsolute(input.cwd)) throw new Error('нет абсолютного пути cwd');
  const workdir = input.tool_input?.workdir;
  const cwd = typeof workdir === 'string' && workdir ? path.resolve(input.cwd, workdir) : input.cwd;
  if (mode === 'pre-bash') return preBash(input, cwd);
  if (mode === 'post-patch') return postPatch(input, cwd);
  return subagent(input, cwd);
}

try {
  const output = await main();
  if (output) process.stdout.write(JSON.stringify(output) + '\n');
} catch (error) {
  process.stdout.write(JSON.stringify(reportFailure(error)) + '\n');
}
