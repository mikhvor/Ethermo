import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { listPlanStates, findReleasePlan, computeRootBumpIntent, hasUnapprovedMajorIntent } from '../lib/plan-state.mjs';

function makePlansDir(plans) {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'mc-release-plans-'));
  const agentPlanPath = 'agent-plans';
  for (const [name, state] of Object.entries(plans)) {
    const dir = path.join(root, agentPlanPath, name);
    fs.mkdirSync(dir, { recursive: true });
    fs.writeFileSync(path.join(dir, 'state.json'), JSON.stringify(state, null, 2));
  }
  return { root, agentPlanPath };
}

test('listPlanStates: skips _template dirs and dirs without state.json', () => {
  const { root, agentPlanPath } = makePlansDir({
    '2026-01-01-a': { plan: '2026-01-01-a', release: {} },
    _template_v3: { plan: 'ignored' },
  });
  fs.mkdirSync(path.join(root, agentPlanPath, 'no-state'));
  const all = listPlanStates(root, agentPlanPath);
  assert.equal(all.length, 1);
  assert.equal(all[0].state.plan, '2026-01-01-a');
});

test('findReleasePlan: matches by branch, prefers not-yet-prepared', () => {
  const { root, agentPlanPath } = makePlansDir({
    '2026-01-01-a': { plan: '2026-01-01-a', branch: 'plan/a', release: { preparedAt: null } },
    '2026-01-01-b': { plan: '2026-01-01-b', branch: 'plan/b', release: { preparedAt: null } },
  });
  const found = findReleasePlan(root, agentPlanPath, 'plan/a', null);
  assert.equal(found.state.plan, '2026-01-01-a');
  assert.equal(findReleasePlan(root, agentPlanPath, 'plan/missing', null), null);
});

test('findReleasePlan: explicit planId overrides branch match', () => {
  const { root, agentPlanPath } = makePlansDir({
    '2026-01-01-a': { plan: '2026-01-01-a', branch: 'plan/a', release: {} },
  });
  const found = findReleasePlan(root, agentPlanPath, 'some-other-branch', '2026-01-01-a');
  assert.equal(found.state.plan, '2026-01-01-a');
});

test('computeRootBumpIntent: baseline patch when no signals', () => {
  const { bump, reasons } = computeRootBumpIntent([{ plan: 'p1', release: {} }]);
  assert.equal(bump, 'patch');
  assert.ok(reasons.length >= 1);
});

test('computeRootBumpIntent: full scope escalates to minor', () => {
  const { bump } = computeRootBumpIntent([{ plan: 'p1', proposal_implementation_scope: 'full', release: {} }]);
  assert.equal(bump, 'minor');
});

test('computeRootBumpIntent: major requires approved+quote, otherwise ignored (stays lower)', () => {
  const withoutApproval = computeRootBumpIntent([
    { plan: 'p1', release: { rootBumpIntent: 'major', majorApproval: { approved: false } } },
  ]);
  assert.equal(withoutApproval.bump, 'patch');

  const withApproval = computeRootBumpIntent([
    { plan: 'p1', release: { rootBumpIntent: 'major', majorApproval: { approved: true, quote: 'Ship it — PO' } } },
  ]);
  assert.equal(withApproval.bump, 'major');
});

test('computeRootBumpIntent: max wins across multiple plans in one slice', () => {
  const { bump } = computeRootBumpIntent([
    { plan: 'p1', release: {} },
    { plan: 'p2', proposal_implementation_scope: 'full', release: {} },
    { plan: 'p3', release: { rootBumpIntent: 'minor' } },
  ]);
  assert.equal(bump, 'minor');
});

test('hasUnapprovedMajorIntent: true only for major without approval+quote', () => {
  assert.equal(hasUnapprovedMajorIntent([{ release: { rootBumpIntent: 'major', majorApproval: { approved: false } } }]), true);
  assert.equal(
    hasUnapprovedMajorIntent([{ release: { rootBumpIntent: 'major', majorApproval: { approved: true, quote: 'x' } } }]),
    false
  );
  assert.equal(hasUnapprovedMajorIntent([{ release: { rootBumpIntent: 'patch' } }]), false);
});
