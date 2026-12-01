#!/usr/bin/env node
/**
 * Git-хук pre-commit — те же проверки коммита, что у git-guard, но в момент самого
 * коммита и по настоящему индексу.
 *
 * Хук Cursor/Claude Code `beforeShellExecution` видит текст команды и индекс ДО её
 * запуска: `git add -A && git commit`, `git commit -am`, `git -C . commit` и коммит из
 * дочернего процесса (`mc-plan … --git-commit`) он либо проверяет по пустому индексу,
 * либо не видит вовсе. Git вызывает pre-commit сам, когда индекс уже собран, — как бы
 * ни была написана команда и кто бы её ни запустил.
 *
 * Подключение: установщик пишет в каталог git-хуков (`git rev-parse --git-path hooks`)
 * файл `pre-commit`, который запускает этот скрипт. Каталог `.git/hooks` не
 * версионируется: в новом клоне хук ставит `install.mjs --upgrade`, наличие проверяет
 * `install.mjs --verify`.
 *
 * Exit codes: 0 — коммит разрешён, 1 — заблокирован (причина в stderr). Коммит
 * блокируется и тогда, когда проверки не смогли выполниться: не читается
 * hooks-config.json, не отвечает git.
 * Проверки и их порядок — lib/commit-checks.mjs.
 */

import { execFileSync } from 'node:child_process';
import { loadHookConfig } from './lib/hook-io.mjs';
import { runCommitChecks } from './lib/commit-checks.mjs';

let cwd = process.cwd();
try {
  cwd = execFileSync('git', ['rev-parse', '--show-toplevel'], { encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'] }).trim() || cwd;
} catch { /* не репозиторий — git сам не вызвал бы хук */ }

let config;
try {
  config = loadHookConfig();
} catch (e) {
  process.stderr.write(`\n✗ Hook pre-commit: ${e.message}\n\nБез конфига хуков неизвестны каталог планов, allowlist и режим версионирования — коммит не проверен и поэтому заблокирован (git-хук pre-commit, Mission Control).\n`);
  process.exit(1);
}

const result = runCommitChecks({ cwd, config });

if (result.verdict === 'deny') {
  process.stderr.write(`\n✗ ${result.user}\n\n${result.agent}\n\nКоммит не создан (git-хук pre-commit, Mission Control).\n`);
  process.exit(1);
}
if (result.note) process.stderr.write(`pre-commit (Mission Control): ${result.note}\n`);
process.exit(0);
