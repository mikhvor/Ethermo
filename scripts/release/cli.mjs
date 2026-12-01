#!/usr/bin/env node
/**
 * Универсальный dependency-free Node CLI релизов Mission Control.
 * Команды: prepare [--write], verify, finalize (TTY-only, только пользователь).
 *
 * Ставится инсталлятором всегда; активен при `versioning.mode: release-train`
 * (при других режимах объясняет, как включить). Это код фреймворка: не
 * дорабатывай его внутри планов проекта — дефекты и пожелания уходят через
 * skill `framework-feedback` в mission-control-ai, обновление приходит с
 * `install.mjs --upgrade`.
 *
 * Модель — docs/ai-system/release-model.md. Операционные шаги/роли —
 * .agents/skills/release-lifecycle/SKILL.md. Не вызывает `git push` — это
 * всегда ручной шаг пользователя (`git push --atomic`).
 *
 * Запускать из корня установленного репозитория:
 *   node scripts/release/cli.mjs prepare --write
 *   node scripts/release/cli.mjs verify
 *   node scripts/release/cli.mjs finalize   (только пользователь, TTY)
 */

import { findRepoRoot } from './lib/config.mjs';
import { runPrepare } from './lib/prepare.mjs';
import { runVerify } from './lib/verify.mjs';
import { runFinalize } from './lib/finalize.mjs';

function printUsage() {
  console.error(
    [
      'Usage: node cli.mjs <prepare|verify|finalize> [--write] [--plan <id>]',
      '',
      '  prepare [--write]   Вычислить root+target bump (dry-run по умолчанию, --write пишет файлы).',
      '  verify              Прогнать build затронутых targets + consistency-проверки.',
      '  finalize            TTY-only: squash-merge, tag, манифест. Только пользователь.',
    ].join('\n')
  );
}

function parseArgs(argv) {
  const args = { write: false, planId: null };
  for (let i = 0; i < argv.length; i++) {
    if (argv[i] === '--write') args.write = true;
    else if (argv[i] === '--plan') args.planId = argv[++i];
  }
  return args;
}

function printPreparePlan(result) {
  console.log(`Plan: ${result.plan} (${result.branch})`);
  console.log(`Root: ${result.root.previousVersion} → ${result.root.version} (${result.root.bump}) — tag ${result.tag}`);
  for (const reason of result.reasons) console.log(`  reason: ${reason}`);
  if (result.targets.length === 0) {
    console.log('Targets: (none affected)');
  } else {
    console.log('Targets:');
    for (const t of result.targets) console.log(`  - ${t.target}: ${t.previousVersion} → ${t.version} (${t.bump})`);
  }
  if (result.deployTargets.length > 0) console.log(`Deploy-only (consumer rule): ${result.deployTargets.join(', ')}`);
  console.log(`Manifest (on finalize): ${result.manifestPath}`);
  console.log(result.written ? 'Written to disk. Commit these changes, then run "verify".' : 'Dry-run — pass --write to apply.');
}

function printVerifyResult(result) {
  for (const c of result.checks) console.log(`  [${c.pass ? 'PASS' : 'FAIL'}] ${c.name}: ${c.detail}`);
  console.log(result.pass ? 'verify: PASS' : 'verify: FAIL');
}

async function main() {
  const [command, ...rest] = process.argv.slice(2);
  const args = parseArgs(rest);
  const repoRoot = findRepoRoot(process.cwd());

  if (command === 'prepare') {
    const result = runPrepare(repoRoot, { write: args.write, planId: args.planId });
    printPreparePlan(result);
    return;
  }

  if (command === 'verify') {
    const result = runVerify(repoRoot, { planId: args.planId });
    printVerifyResult(result);
    if (!result.pass) process.exitCode = 1;
    return;
  }

  if (command === 'finalize') {
    if (!process.stdout.isTTY) {
      console.error(
        'release finalize: заблокировано — финализация релиза выполняется только пользователем в интерактивном терминале (TTY), не агентом.'
      );
      process.exitCode = 1;
      return;
    }
    const result = runFinalize(repoRoot, { planId: args.planId });
    console.log(`Finalized ${result.tag} — squash commit ${result.squashCommit} on ${result.baseBranch}.`);
    console.log(`Manifest: ${result.manifestPath}`);
    console.log('Next step (manual): git push --atomic <remote> ' + `${result.baseBranch} ${result.tag}`);
    return;
  }

  printUsage();
  process.exitCode = command ? 1 : 0;
}

main().catch((err) => {
  console.error(err.message || String(err));
  process.exitCode = 1;
});
