/**
 * Состояние git-хука pre-commit в репозитории — общий код установщика (install.mjs
 * --verify / --upgrade) и git-guard («подключён ли хук там, где идёт коммит»).
 * Dependency-free (только node:*).
 */

import fs from 'node:fs';
import path from 'node:path';
import { spawnSync } from 'node:child_process';

export const GIT_HOOK_MARKER = 'mission-control:pre-commit';
export const GIT_HOOK_SCRIPT_REL = '.cursor/hooks/pre-commit.mjs';
const PRE_COMMIT_SCRIPTS = [GIT_HOOK_SCRIPT_REL, '.mission-control/hooks/pre-commit.mjs'];

/**
 * @param {string} dir каталог внутри репозитория
 * @param {string} [scriptRel] ожидаемый путь к скрипту при проверке установщиком
 * @returns {{status: 'not-a-repo'|'missing'|'foreign'|'not-executable'|'wired', file: string|null, own: boolean}}
 *   wired — файл есть, исполняемый и запускает pre-commit.mjs (own: создан установщиком,
 *   иначе — свой хук проекта, который его вызывает); foreign — чужой хук без вызова.
 */
export function preCommitHookState(dir, scriptRel) {
  const r = spawnSync('git', ['-C', dir, 'rev-parse', '--git-path', 'hooks'], { encoding: 'utf8' });
  if (r.status !== 0 || !r.stdout.trim()) return { status: 'not-a-repo', file: null, own: false };
  // Учитывает core.hooksPath (husky и аналоги).
  const file = path.join(path.resolve(dir, r.stdout.trim()), 'pre-commit');
  if (!fs.existsSync(file)) return { status: 'missing', file, own: false };
  const text = fs.readFileSync(file, 'utf8');
  const own = text.includes(GIT_HOOK_MARKER);
  const scripts = scriptRel ? [scriptRel] : PRE_COMMIT_SCRIPTS;
  if (!scripts.some((script) => text.includes(script))) return { status: 'foreign', file, own };
  const executable = process.platform === 'win32' || (fs.statSync(file).mode & 0o111) !== 0;
  return { status: executable ? 'wired' : 'not-executable', file, own };
}
