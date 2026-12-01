import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { findRepoRoot, loadVersioningConfig, loadReleaseTargets, loadReleaseTrain, saveReleaseTrain } from '../lib/config.mjs';

function makeRepo(hooksConfig) {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'mc-release-config-'));
  fs.mkdirSync(path.join(root, '.git'));
  const hooksDir = path.join(root, '.cursor', 'hooks');
  fs.mkdirSync(hooksDir, { recursive: true });
  fs.writeFileSync(path.join(hooksDir, 'hooks-config.json'), JSON.stringify(hooksConfig, null, 2));
  return root;
}

test('findRepoRoot: walks up to nearest .git/.cursor', () => {
  const root = makeRepo({ versioning: { mode: 'release-train', versionFile: 'package.json' } });
  const nested = path.join(root, 'a', 'b', 'c');
  fs.mkdirSync(nested, { recursive: true });
  assert.equal(findRepoRoot(nested), root);
});

test('loadVersioningConfig: throws on mode != release-train and explains how to enable', () => {
  const root = makeRepo({ versioning: { mode: 'semver-per-plan', versionFile: 'package.json' } });
  // CLI ставится всегда (1.12.0) — сообщение должно вести к конфигу + --upgrade, а не к «постройте CLI».
  assert.throws(() => loadVersioningConfig(root), /release-train[\s\S]*install\.mjs --target \. --upgrade/);
});

test('loadVersioningConfig: fills defaults for release.* and agentPlanPath/baseBranch', () => {
  const root = makeRepo({ versioning: { mode: 'release-train', versionFile: 'package.json', versionField: 'version', changelogPath: 'CHANGELOG.md' } });
  const cfg = loadVersioningConfig(root);
  assert.equal(cfg.mode, 'release-train');
  assert.equal(cfg.release.targetsFile, 'docs/releases/release-targets.json');
  assert.equal(cfg.release.trainFile, 'docs/releases/release-train.json');
  assert.equal(cfg.release.cliPath, 'scripts/release');
  assert.equal(cfg.agentPlanPath, 'agent-plans');
  assert.equal(cfg.baseBranch, 'main');
});

test('loadVersioningConfig: throws when versionFile missing', () => {
  const root = makeRepo({ versioning: { mode: 'release-train' } });
  assert.throws(() => loadVersioningConfig(root), /versionFile/);
});

test('loadReleaseTargets: empty targets when file absent (single-package repo)', () => {
  const root = makeRepo({ versioning: { mode: 'release-train', versionFile: 'package.json' } });
  const cfg = loadVersioningConfig(root);
  const targets = loadReleaseTargets(root, cfg);
  assert.deepEqual(targets.targets, {});
});

test('loadReleaseTargets: reads registry from disk', () => {
  const root = makeRepo({ versioning: { mode: 'release-train', versionFile: 'package.json' } });
  const cfg = loadVersioningConfig(root);
  const targetsFile = path.join(root, cfg.release.targetsFile);
  fs.mkdirSync(path.dirname(targetsFile), { recursive: true });
  fs.writeFileSync(targetsFile, JSON.stringify({ schemaVersion: 1, targets: { admin: { pathPrefix: 'apps/admin/' } } }));
  const targets = loadReleaseTargets(root, cfg);
  assert.deepEqual(Object.keys(targets.targets), ['admin']);
});

test('loadReleaseTrain / saveReleaseTrain: round-trip', () => {
  const root = makeRepo({ versioning: { mode: 'release-train', versionFile: 'package.json' } });
  const cfg = loadVersioningConfig(root);
  assert.deepEqual(loadReleaseTrain(root, cfg).queue, []);
  saveReleaseTrain(root, cfg, { schemaVersion: 1, queue: [{ proposal: 'p1', priority: 'P1' }] });
  const reloaded = loadReleaseTrain(root, cfg);
  assert.equal(reloaded.queue.length, 1);
  assert.equal(reloaded.queue[0].proposal, 'p1');
});
