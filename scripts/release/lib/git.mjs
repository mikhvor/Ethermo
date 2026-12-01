/**
 * Тонкая обёртка над git CLI для release-train. Никогда не вызывает `push` —
 * push всегда выполняет пользователь вручную (см. SKILL.md § Anti-patterns).
 * Dependency-free (только node:child_process).
 */

import { execFileSync } from 'node:child_process';

/** Подкоманды, которые CLI никогда не должен вызывать сам (defense-in-depth рядом с git-guard). */
export const FORBIDDEN_GIT_SUBCOMMANDS = ['push', 'reset', 'clean', 'stash'];

function run(cwd, args) {
  return execFileSync('git', args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] }).trim();
}

/** Выполняет `git <args>` с проверкой на запрещённые подкоманды. Бросает при non-zero exit. */
export function git(cwd, args) {
  const sub = String(args[0] || '');
  if (FORBIDDEN_GIT_SUBCOMMANDS.includes(sub)) {
    throw new Error(`git.mjs: подкоманда "${sub}" запрещена для release CLI (push/reset/clean/stash — только пользователь вручную).`);
  }
  return run(cwd, args);
}

export function currentBranch(cwd) {
  return git(cwd, ['branch', '--show-current']);
}

export function headCommit(cwd) {
  return git(cwd, ['rev-parse', 'HEAD']);
}

/** Хэш коммита на вершине произвольного ref (без checkout) — для staleness-проверок. */
export function revParse(cwd, ref) {
  return git(cwd, ['rev-parse', ref]);
}

export function mergeBase(cwd, a, b) {
  return git(cwd, ['merge-base', a, b]);
}

/** Список изменённых файлов между двумя ref (для diff-based target inference). */
export function diffNameOnly(cwd, fromRef, toRef) {
  const out = run(cwd, ['diff', '--name-only', `${fromRef}..${toRef}`]);
  return out ? out.split('\n').filter(Boolean) : [];
}

/**
 * Содержимое файла на произвольном ref без checkout. `null`, если файла на ref
 * нет (например, первый релиз greenfield-репо: version-файл появился только в
 * ветке плана и на base branch ещё отсутствует).
 */
export function showFile(cwd, ref, filePath) {
  try {
    return run(cwd, ['show', `${ref}:${filePath}`]);
  } catch {
    return null;
  }
}

export function tagExists(cwd, tag) {
  try {
    const out = run(cwd, ['tag', '--list', tag]);
    return out.split('\n').filter(Boolean).includes(tag);
  } catch {
    return false;
  }
}

export function checkout(cwd, branch) {
  return git(cwd, ['checkout', branch]);
}

/** `git merge --squash <branch>` — стейджит diff, не коммитит. */
export function mergeSquash(cwd, branch) {
  return git(cwd, ['merge', '--squash', branch]);
}

export function add(cwd, pathspecs) {
  return git(cwd, ['add', ...pathspecs]);
}

export function commit(cwd, message) {
  git(cwd, ['commit', '-m', message]);
  return headCommit(cwd);
}

export function commitAmend(cwd) {
  git(cwd, ['commit', '--amend', '--no-edit']);
  return headCommit(cwd);
}

/** Аннотированный тег — единственный легитимный способ создать `v<root>` (только CLI finalize, TTY). */
export function tagAnnotated(cwd, tag, message) {
  return git(cwd, ['tag', '-a', tag, '-m', message]);
}
