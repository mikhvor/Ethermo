import { test } from 'node:test';
import assert from 'node:assert/strict';
import {
  inferAffectedTargetIds,
  mergeVersionTargets,
  computeDeployTargets,
  computeBumpPlan,
} from '../lib/targets.mjs';

const TARGETS_CONFIG = {
  admin: { pathPrefix: 'apps/admin/', versionFile: 'apps/admin/package.json', build: 'true' },
  'core-lib': { pathPrefix: 'packages/core-lib/', versionFile: 'packages/core-lib/package.json', build: 'true', deployOn: [] },
  consumer: { pathPrefix: 'apps/consumer/', versionFile: 'apps/consumer/package.json', build: 'true', deployOn: ['packages/core-lib/'] },
};

test('inferAffectedTargetIds: matches by pathPrefix', () => {
  const diff = ['apps/admin/src/index.ts', 'README.md'];
  const affected = inferAffectedTargetIds(diff, TARGETS_CONFIG);
  assert.deepEqual(Array.from(affected), ['admin']);
});

test('inferAffectedTargetIds: no matches -> empty set', () => {
  const affected = inferAffectedTargetIds(['docs/foo.md'], TARGETS_CONFIG);
  assert.equal(affected.size, 0);
});

test('mergeVersionTargets: explicit entries preserved, diff-only get default patch', () => {
  const explicit = [{ target: 'admin', bump: 'minor', reason: 'new feature' }];
  const diff = ['apps/admin/src/index.ts', 'packages/core-lib/src/index.ts'];
  const merged = mergeVersionTargets(explicit, diff, TARGETS_CONFIG);
  const byTarget = Object.fromEntries(merged.map((m) => [m.target, m]));
  assert.equal(byTarget.admin.bump, 'minor');
  assert.equal(byTarget.admin.reason, 'new feature');
  assert.equal(byTarget['core-lib'].bump, 'patch');
  assert.match(byTarget['core-lib'].reason, /auto-inferred/);
});

test('mergeVersionTargets: explicit wins even if not in diff (docs-only slice can still declare targets)', () => {
  const explicit = [{ target: 'admin', bump: 'major', reason: 'breaking' }];
  const merged = mergeVersionTargets(explicit, [], TARGETS_CONFIG);
  assert.equal(merged.length, 1);
  assert.equal(merged[0].bump, 'major');
});

test('computeDeployTargets: consumer rule — consumer gets deploy-only, not version bump', () => {
  const versionTargets = [{ target: 'core-lib', bump: 'minor' }];
  const deploy = computeDeployTargets([], versionTargets, TARGETS_CONFIG);
  assert.deepEqual(deploy, ['consumer']);
});

test('computeDeployTargets: explicit deployTargets merged with consumer-rule inferred', () => {
  const versionTargets = [{ target: 'core-lib', bump: 'patch' }];
  const deploy = computeDeployTargets(['admin'], versionTargets, TARGETS_CONFIG);
  assert.deepEqual(new Set(deploy), new Set(['admin', 'consumer']));
});

test('computeDeployTargets: bumped target itself never appears in deployTargets', () => {
  const versionTargets = [{ target: 'consumer', bump: 'patch' }];
  const deploy = computeDeployTargets([], versionTargets, TARGETS_CONFIG);
  assert.equal(deploy.includes('consumer'), false);
});

test('computeBumpPlan: root + targets, throws on missing current version', () => {
  const targetVersions = new Map([['admin', '1.5.0']]);
  const plan = computeBumpPlan('2.3.1', 'minor', targetVersions, [{ target: 'admin', bump: 'minor' }]);
  assert.equal(plan.root.version, '2.4.0');
  assert.equal(plan.root.previousVersion, '2.3.1');
  assert.equal(plan.targets[0].version, '1.6.0');
  assert.equal(plan.targets[0].previousVersion, '1.5.0');

  assert.throws(() => computeBumpPlan('1.0.0', 'patch', new Map(), [{ target: 'missing', bump: 'patch' }]));
});
