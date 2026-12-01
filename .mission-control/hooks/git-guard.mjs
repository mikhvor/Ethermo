#!/usr/bin/env node
/**
 * Hook: beforeShellExecution — git-команды, которые агенту запрещены или требуют
 * подтверждения пользователя.
 *
 * Правила (single source of truth — этот скрипт):
 *   1. Git safety: deny stash / reset --hard / clean / rm -r («очистка» запрещена,
 *      всегда вопрос к пользователю).
 *   2. Обход git-хука pre-commit: deny `git commit --no-verify` / `-n`, `core.hooksPath`,
 *      команд, трогающих `.git/hooks`.
 *   3. git push — только через подтверждение пользователя (ask).
 *   4. release-train (1.11.0): deny merge плана в base branch без gates.release_finalization
 *      = pass; deny `git tag v*` от агента (тег создаёт только `release finalize` в TTY
 *      пользователя).
 *   5. git commit в репозитории, где git-хук pre-commit не подключён, — ask: такой
 *      коммит никто не проверит.
 *
 * Сам коммит здесь не проверяется. Секрет-скан, И1, ветку плана, закрытие плана и
 * валидность state.json проверяет git-хук pre-commit (pre-commit.mjs →
 * lib/commit-checks.mjs): git вызывает его сам, по уже собранному индексу. Этот хук
 * видит только текст команды и индекс ДО её запуска, поэтому второй копии тех же
 * проверок в нём нет — у правила один владелец.
 *
 * Собственный сбой хука — отказ с причиной, а не «разрешено»: нет команды во входе, не
 * читается hooks-config.json (для правил, которым он нужен), не отвечает git.
 *
 * Вход (stdin JSON): { command, cwd, workspace_root, ... }
 * Выход: { permission: allow|deny|ask, user_message, agent_message }
 * Fail mode: failClosed (настроен в hooks.json).
 */

import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { readHookInput, allow, deny, ask, loadHookConfig, workspaceRoot } from './lib/hook-io.mjs';
import { preCommitHookState } from './lib/git-hook.mjs';

const input = await readHookInput();
if (input.__problem || typeof input.command !== 'string' || input.command.trim() === '') {
  const why = input.__problem || 'во входе нет поля command';
  deny(
    `Hook git-guard: команда не получена (${why}).`,
    `git-guard не смог прочитать команду (${why}) и поэтому не может её проверить. Команда заблокирована. Если это повторяется — проверь регистрацию хука: node <mission-control>/scripts/install.mjs --target . --verify.`
  );
}
const command = input.command;
const cwd = workspaceRoot(input);

// Не git-команда — не наша зона.
if (!/\bgit\b/i.test(command)) allow();

/** git, сбой которого — причина отказа, а не пустой ответ. */
function git(args, what) {
  try {
    return execFileSync('git', args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] });
  } catch (e) {
    const reason = String(e.stderr || e.message || '').trim().split('\n')[0];
    deny(
      `Hook git-guard: не удалось проверить ${what}.`,
      `git-guard не смог выполнить «git ${args.join(' ')}» (${reason || 'нет ответа'}) и поэтому не может проверить ${what}. Команда заблокирована: непроверенное не считается разрешённым.`
    );
    return '';
  }
}

// `git` и его глобальные опции перед подкомандой: `git -C <dir>`, `git -c k=v`, `git --no-pager`.
const GIT_EXE = '\\b[gG][iI][tT](?:\\.[eE][xX][eE])?';
const GIT_ARG = `(?:"[^"]+"|'[^']+'|\\S+)`;
const GIT = `${GIT_EXE}(?:\\s+(?:-[cC]\\s+${GIT_ARG}|--[a-z-]+(?:=${GIT_ARG})?))*\\s+`;
const sub = (rest) => new RegExp(GIT + rest);

// ── 1. Git safety: запрещённые «очистки» ────────────────────────────────────
const FORBIDDEN = [
  { re: sub('stash\\b'), name: 'git stash' },
  { re: sub('reset\\b[^&|;]*--hard\\b'), name: 'git reset --hard' },
  { re: sub('clean\\b'), name: 'git clean' },
  { re: sub('rm\\s+(-\\S*[rf]|--force)'), name: 'git rm -r/-f' },
  { re: sub('checkout\\s+--\\s+\\.'), name: 'git checkout -- .' },
  { re: sub('push\\s+[^&|;]*--force'), name: 'git push --force' },
];
for (const rule of FORBIDDEN) {
  if (rule.re.test(command)) {
    deny(
      `Hook git-guard: «${rule.name}» заблокирован.`,
      `Команда «${rule.name}» запрещена процессом (Iron Law: никакой «очистки» рабочей директории). Незакоммиченные изменения — всегда вопрос к пользователю. Спроси пользователя, что делать с текущим состоянием.`
    );
  }
}

// ── 2. Обход git-хука pre-commit ─────────────────────────────────────────────
// Кавычки вырезаются, чтобы `-n` или `--no-verify` в тексте сообщения не считались флагом.
const unquoted = command.replace(/'[^']*'|"(?:[^"\\]|\\.)*"/g, '""');
const BYPASS = [
  { re: sub('commit\\b[^&|;]*\\s(--no-verify|-[a-zA-Z]*n[a-zA-Z]*)(?=\\s|$)'), name: 'git commit --no-verify' },
  { re: /core\.hooksPath/i, name: 'core.hooksPath' },
  { re: /\.git[/\\]hooks\b/, name: '.git/hooks' },
];
for (const rule of BYPASS) {
  if (rule.re.test(unquoted)) {
    deny(
      `Hook git-guard: «${rule.name}» заблокирован — это обход git-хука pre-commit.`,
      `Проверки коммита (секрет-скан, И1, ветка плана, И13, валидность state.json) выполняет git-хук pre-commit. Команда с «${rule.name}» отключает его. Убери этот флаг или настройку; если хук блокирует коммит — прочитай причину и устрани её. Отключить хук может только пользователь.`
    );
  }
}

// ── 3. git push — подтверждение пользователя ────────────────────────────────
if (sub('push\\b').test(command)) {
  ask(
    'Hook git-guard: git push требует подтверждения.',
    'Push в remote выполняется только с явного подтверждения пользователя.'
  );
}

// ── 4. release-train (1.11.0): merge/tag guards ─────────────────────────────
const tagsVersion = sub('tag\\b').test(command) && /\bv[0-9]+(\.[0-9]+)*\b/.test(command);
const mergeMatch = sub('merge\\b\\s+(.+)').exec(command);
if (tagsVersion || mergeMatch) {
  let config;
  try {
    config = loadHookConfig();
  } catch (e) {
    deny(
      'Hook git-guard: git tag / git merge заблокированы — режим версионирования неизвестен.',
      `Правила release-train для тегов и merge зависят от hooks-config.json, а ${e.message}`
    );
  }
  const versioning = config.versioning || {};
  if (versioning.mode === 'release-train') {
    // 4a. `git tag v*` от агента — всегда deny: тег создаёт только `release finalize`
    //     в TTY пользователя.
    if (tagsVersion) {
      deny(
        'Hook git-guard (release-train): git tag v* заблокирован для агента.',
        'При versioning.mode = release-train релизный тег создаёт только "release finalize", запускаемый пользователем в TTY. Агент не создаёт и не двигает git-теги вручную — попроси пользователя выполнить финализацию.'
      );
    }

    // 4b. merge плана в base branch при gates.release_finalization != pass.
    if (mergeMatch) {
      const planRoot = String(config.agentPlanPath || 'agent-plans');
      const baseBranch = String(config.baseBranch || 'main');
      const mergeBranch = mergeMatch[1].trim().split(/\s+/).filter((t) => !t.startsWith('-'))[0];
      const currentBranch = git(['branch', '--show-current'], 'merge').trim();
      if (mergeBranch && currentBranch === baseBranch) {
        const changedStateFiles = git(['diff', '--name-only', `${baseBranch}...${mergeBranch}`], `merge «${mergeBranch}»`)
          .split('\n')
          .filter(Boolean)
          .filter((f) => f.startsWith(planRoot + '/') && path.basename(f) === 'state.json' && !f.includes('_template'));
        for (const stateFile of changedStateFiles) {
          let planState;
          try {
            planState = JSON.parse(git(['show', `${mergeBranch}:${stateFile}`], `merge «${mergeBranch}»`));
          } catch {
            deny(
              `Hook git-guard (release-train): ${stateFile} в «${mergeBranch}» — невалидный JSON.`,
              `Merge «${mergeBranch}» → «${baseBranch}» заблокирован: ${stateFile} в ветке не разбирается как JSON, поэтому gates.release_finalization проверить нельзя.`
            );
          }
          if (planState.version !== 'v3') continue;
          const rfStatus = planState.gates && planState.gates.release_finalization && planState.gates.release_finalization.status;
          if (rfStatus && rfStatus !== 'not_applicable' && rfStatus !== 'pass') {
            deny(
              `Hook git-guard (release-train): merge «${mergeBranch}» → «${baseBranch}» без release_finalization=pass (${stateFile}).`,
              `При versioning.mode = release-train merge плана в ${baseBranch} разрешён только после release_finalization=pass (сейчас: gates.release_finalization.status = "${rfStatus}"). Выполни "release prepare --write" → "release verify" → "release finalize" (пользователь, TTY) до merge.`
            );
          }
        }
      }
    }
  }
}

// ── 5. Коммит там, где git-хук не подключён ─────────────────────────────────
if (sub('commit\\b').test(command)) {
  // Каталог команды: `git -C <dir>`, иначе cwd команды, иначе корень workspace.
  const dashC = new RegExp(`${GIT_EXE}\\s+-C\\s+(${GIT_ARG})`).exec(command);
  const base = typeof input.cwd === 'string' && input.cwd ? input.cwd : cwd;
  const dir = dashC ? path.resolve(base, dashC[1].replace(/^["']|["']$/g, '')) : base;
  const hook = preCommitHookState(dir);
  if (hook.status !== 'wired') {
    const where = hook.file || dir;
    const what = {
      'not-a-repo': `каталог ${dir} не распознан как git-репозиторий`,
      missing: `файла ${where} нет`,
      foreign: `${where} — свой хук проекта, он не вызывает проверки Mission Control`,
      'not-executable': `${where} не исполняемый`,
    }[hook.status];
    ask(
      'Hook git-guard: git-хук pre-commit не подключён — этот коммит никто не проверит.',
      `Проверки коммита (секрет-скан, И1, ветка плана, И13, валидность state.json) выполняет git-хук pre-commit, а здесь он не подключён: ${what}. Если это целевой репозиторий — попроси пользователя выполнить node <mission-control>/scripts/install.mjs --target . --upgrade и повтори коммит. Если это другой репозиторий — нужен ответ пользователя: коммит пройдёт без проверок.`
    );
  }
}

allow();
