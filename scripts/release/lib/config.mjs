/**
 * Конфигурация release-train CLI: repo root, versioning (из hooks-config.json),
 * реестр targets (release-targets.json), soft-очередь (release-train.json).
 * Dependency-free (только node:*).
 */

import fs from 'node:fs';
import path from 'node:path';

const installedHooksPath = '.mission-control/hooks';
const hooksDir = installedHooksPath.startsWith('{') ? '.cursor/hooks' : installedHooksPath;
const hooksConfigPath = path.join(hooksDir, 'hooks-config.json');

/** Идёт вверх от startDir до корня Git или каталога с конфигом Mission Control. */
export function findRepoRoot(startDir) {
  let dir = path.resolve(startDir || process.cwd());
  for (;;) {
    if (fs.existsSync(path.join(dir, '.git')) || fs.existsSync(path.join(dir, hooksConfigPath))) {
      return dir;
    }
    const parent = path.dirname(dir);
    if (parent === dir) return path.resolve(startDir || process.cwd());
    dir = parent;
  }
}

/** Читает конфиг хуков активного рантайма. */
export function loadHooksConfig(repoRoot) {
  const configPath = path.join(repoRoot, hooksConfigPath);
  if (!fs.existsSync(configPath)) {
    throw new Error(`Не найден ${path.relative(repoRoot, configPath)} — запусти CLI из корня установленного репозитория.`);
  }
  return JSON.parse(fs.readFileSync(configPath, 'utf8'));
}

/** Извлекает и валидирует секцию `versioning` для release-train. */
export function loadVersioningConfig(repoRoot) {
  const hooksConfig = loadHooksConfig(repoRoot);
  const versioning = hooksConfig.versioning || {};
  if (versioning.mode !== 'release-train') {
    throw new Error(
      [
        `release CLI неактивен: versioning.mode = "${versioning.mode || 'none'}".`,
        'Команды prepare/verify/finalize работают только при "release-train".',
        'Чтобы включить: в .install-config.yml выставь versioning.mode: release-train (+ file/changelog),',
        'затем перерендери систему: node <mission-control>/scripts/install.mjs --target . --upgrade.',
        'Это шаг конфигурации, не задача плана. При semver-per-plan версия ведётся планами, CLI не нужен.',
      ].join('\n')
    );
  }
  if (!versioning.versionFile) {
    throw new Error('versioning.versionFile пуст в hooks-config.json — переустановите/проверьте .install-config.yml.');
  }
  return {
    mode: versioning.mode,
    versionFile: versioning.versionFile,
    versionField: versioning.versionField || 'version',
    versionFormat: versioning.versionFormat || null,
    changelogPath: versioning.changelogPath || null,
    release: {
      targetsFile: (versioning.release && versioning.release.targetsFile) || 'docs/releases/release-targets.json',
      trainFile: (versioning.release && versioning.release.trainFile) || 'docs/releases/release-train.json',
      cliPath: (versioning.release && versioning.release.cliPath) || 'scripts/release',
    },
    agentPlanPath: hooksConfig.agentPlanPath || 'agent-plans',
    baseBranch: hooksConfig.baseBranch || 'main',
  };
}

const EMPTY_TARGETS = { schemaVersion: 1, targets: {}, legacyTagNormalization: {} };

/** Читает реестр `release-targets.json`; отсутствие файла = single-package repo (targets: {}). */
export function loadReleaseTargets(repoRoot, versioning) {
  const p = path.join(repoRoot, versioning.release.targetsFile);
  if (!fs.existsSync(p)) return { ...EMPTY_TARGETS };
  const parsed = JSON.parse(fs.readFileSync(p, 'utf8'));
  return {
    schemaVersion: parsed.schemaVersion || 1,
    targets: parsed.targets || {},
    legacyTagNormalization: parsed.legacyTagNormalization || {},
  };
}

const EMPTY_TRAIN = { schemaVersion: 1, queue: [] };

/** Читает soft-очередь `release-train.json`; отсутствие файла = пустая очередь. */
export function loadReleaseTrain(repoRoot, versioning) {
  const p = path.join(repoRoot, versioning.release.trainFile);
  if (!fs.existsSync(p)) return { ...EMPTY_TRAIN, queue: [] };
  const parsed = JSON.parse(fs.readFileSync(p, 'utf8'));
  return { schemaVersion: parsed.schemaVersion || 1, queue: Array.isArray(parsed.queue) ? parsed.queue : [] };
}

/** Пишет soft-очередь обратно на диск (создаёт директорию при необходимости). */
export function saveReleaseTrain(repoRoot, versioning, train) {
  const p = path.join(repoRoot, versioning.release.trainFile);
  fs.mkdirSync(path.dirname(p), { recursive: true });
  fs.writeFileSync(p, JSON.stringify(train, null, 2) + '\n', 'utf8');
}
