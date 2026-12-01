/**
 * End-to-end: prepare --write → verify → finalize на временном git-репо
 * с одним monorepo-target ("admin") и root package.json. Покрывает
 * root+target bump, consumer rule (deployTargets), squash-merge, tag,
 * манифест, gates.release_finalization=pass + gates.closure=done.
 */
import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { execSync } from 'node:child_process';
import { runPrepare } from '../lib/prepare.mjs';
import { runVerify } from '../lib/verify.mjs';
import { runFinalize } from '../lib/finalize.mjs';

function makeRepo() {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'mc-release-e2e-'));
  const sh = (cmd) => execSync(cmd, { cwd: root, stdio: ['ignore', 'pipe', 'pipe'], encoding: 'utf8' });

  fs.mkdirSync(path.join(root, '.cursor', 'hooks'), { recursive: true });
  fs.writeFileSync(
    path.join(root, '.cursor', 'hooks', 'hooks-config.json'),
    JSON.stringify(
      {
        agentPlanPath: 'agent-plans',
        baseBranch: 'main',
        versioning: {
          mode: 'release-train',
          versionFile: 'package.json',
          versionField: 'version',
          changelogPath: 'CHANGELOG.md',
          release: { targetsFile: 'docs/releases/release-targets.json', trainFile: 'docs/releases/release-train.json', cliPath: 'scripts/release' },
        },
      },
      null,
      2
    )
  );

  fs.writeFileSync(path.join(root, 'package.json'), JSON.stringify({ name: 'root', version: '2.3.1' }, null, 2) + '\n');
  fs.writeFileSync(path.join(root, 'CHANGELOG.md'), '# Changelog\n');

  fs.mkdirSync(path.join(root, 'apps', 'admin'), { recursive: true });
  fs.writeFileSync(path.join(root, 'apps', 'admin', 'package.json'), JSON.stringify({ name: 'admin', version: '1.5.0' }, null, 2) + '\n');
  fs.writeFileSync(path.join(root, 'apps', 'admin', 'CHANGELOG.md'), '# Changelog\n');

  fs.mkdirSync(path.join(root, 'docs', 'releases'), { recursive: true });
  fs.writeFileSync(
    path.join(root, 'docs', 'releases', 'release-targets.json'),
    JSON.stringify(
      {
        schemaVersion: 1,
        targets: {
          admin: { pathPrefix: 'apps/admin/', versionFile: 'apps/admin/package.json', changelog: 'apps/admin/CHANGELOG.md', kind: 'app', build: 'node --version' },
        },
      },
      null,
      2
    )
  );

  sh('git init -q -b main && git config user.email t@t && git config user.name t');
  sh('git -c user.email=t@t -c user.name=t add -A');
  sh('git -c user.email=t@t -c user.name=t commit -q -m init');

  return { root, sh };
}

function writePlanState(root, planId, overrides = {}) {
  const dir = path.join(root, 'agent-plans', planId);
  fs.mkdirSync(dir, { recursive: true });
  const state = {
    version: 'v3',
    plan: planId,
    status: 'closed',
    branch: `plan/${planId}`,
    base_branch: 'main',
    proposal_implementation_scope: 'full',
    flags: { bumps_version: false },
    release: {
      schemaVersion: 1,
      sliceId: planId,
      summary: 'Fixture release slice',
      rootBumpIntent: 'minor',
      majorApproval: { approved: false, approvedBy: null, roadmapMilestone: null, quote: null },
      versionTargets: [{ target: 'admin', bump: 'minor', reason: 'new feature' }],
      deployTargets: [],
      changelogFragments: [{ target: 'admin', summary: 'Add fixture admin feature.' }],
      preparedAt: null,
      finalizedAt: null,
      baseCommit: null,
      plannedRootVersion: null,
      plannedTag: null,
      manifestPath: null,
      squashCommit: null,
    },
    gates: { release_finalization: { status: 'pending', date: null, tag: null, manifest: null, notes: null }, closure: { status: 'pending' } },
    ...overrides,
  };
  fs.writeFileSync(path.join(dir, 'state.json'), JSON.stringify(state, null, 2) + '\n');
  return path.join(dir, 'state.json');
}

test('prepare (dry-run) computes root+target bump without writing files', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-14-e2e');
  sh('git checkout -q -b plan/2026-09-14-e2e');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');

  const result = runPrepare(root, { write: false });
  assert.equal(result.root.previousVersion, '2.3.1');
  assert.equal(result.root.version, '2.4.0');
  assert.equal(result.root.bump, 'minor');
  assert.equal(result.tag, 'v2.4.0');
  assert.equal(result.targets[0].target, 'admin');
  assert.equal(result.targets[0].version, '1.6.0');
  assert.equal(result.written, false);

  // dry-run must not touch disk
  const rootPkg = JSON.parse(fs.readFileSync(path.join(root, 'package.json'), 'utf8'));
  assert.equal(rootPkg.version, '2.3.1');

  fs.rmSync(root, { recursive: true, force: true });
});

test('prepare --write, verify, finalize — full happy path', () => {
  const { root, sh } = makeRepo();
  const statePath = writePlanState(root, '2026-09-14-e2e');
  sh('git checkout -q -b plan/2026-09-14-e2e');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');

  const prepared = runPrepare(root, { write: true });
  assert.equal(prepared.written, true);
  assert.equal(prepared.root.version, '2.4.0');

  const rootPkgAfterPrepare = JSON.parse(fs.readFileSync(path.join(root, 'package.json'), 'utf8'));
  assert.equal(rootPkgAfterPrepare.version, '2.4.0');
  const adminPkgAfterPrepare = JSON.parse(fs.readFileSync(path.join(root, 'apps', 'admin', 'package.json'), 'utf8'));
  assert.equal(adminPkgAfterPrepare.version, '1.6.0');

  const stateAfterPrepare = JSON.parse(fs.readFileSync(statePath, 'utf8'));
  assert.equal(stateAfterPrepare.release.plannedRootVersion, '2.4.0');
  assert.equal(stateAfterPrepare.release.plannedTag, 'v2.4.0');
  assert.equal(stateAfterPrepare.release.manifestPath, 'docs/releases/v2.4.0.json');

  const rootChangelog = fs.readFileSync(path.join(root, 'CHANGELOG.md'), 'utf8');
  assert.match(rootChangelog, /\[2\.4\.0\]/);
  const adminChangelog = fs.readFileSync(path.join(root, 'apps', 'admin', 'CHANGELOG.md'), 'utf8');
  assert.match(adminChangelog, /Add fixture admin feature\./);

  // git-guard (§8c) требует staged state.json вместе с root version-файлом — commit prepare-diff.
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "release: prepare v2.4.0"');

  const verifyResult = runVerify(root, {});
  assert.equal(verifyResult.pass, true, JSON.stringify(verifyResult.checks.filter((c) => !c.pass)));

  const finalizeResult = runFinalize(root, { env: {} });
  assert.equal(finalizeResult.tag, 'v2.4.0');
  assert.equal(finalizeResult.baseBranch, 'main');
  assert.ok(finalizeResult.squashCommit);

  // finalize checks out main and squash-merges — verify final state on disk.
  const branchAfter = sh('git branch --show-current').trim();
  assert.equal(branchAfter, 'main');

  const tags = sh('git tag --list').trim().split('\n');
  assert.ok(tags.includes('v2.4.0'));

  const manifest = JSON.parse(fs.readFileSync(path.join(root, 'docs', 'releases', 'v2.4.0.json'), 'utf8'));
  assert.equal(manifest.root.version, '2.4.0');
  assert.equal(manifest.root.previousVersion, '2.3.1');
  assert.equal(manifest.root.tag, 'v2.4.0');
  assert.equal(manifest.targets[0].target, 'admin');
  assert.equal(manifest.targets[0].version, '1.6.0');
  assert.deepEqual(manifest.slices, ['2026-09-14-e2e']);

  const finalState = JSON.parse(fs.readFileSync(statePath, 'utf8'));
  assert.equal(finalState.gates.release_finalization.status, 'pass');
  assert.equal(finalState.gates.release_finalization.tag, 'v2.4.0');
  assert.equal(finalState.gates.closure.status, 'done');
  // squashCommit — самореференс невозможен (хэш зависит от содержимого файла,
  // который сам должен нести этот хэш) — остаётся null в закоммиченном файле;
  // точный хэш доступен через runFinalize() и git log/git tag.
  assert.equal(finalState.release.squashCommit, null);
  assert.ok(finalizeResult.squashCommit);

  // никакого push — CLI никогда не пушит (см. git.mjs FORBIDDEN_GIT_SUBCOMMANDS).
  const log = sh('git log --oneline -n 5').trim();
  assert.match(log, /release: v2\.4\.0/);

  fs.rmSync(root, { recursive: true, force: true });
});

test('prepare: rejects plan with unapproved major intent', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-14-major', {
    release: {
      schemaVersion: 1,
      sliceId: '2026-09-14-major',
      rootBumpIntent: 'major',
      majorApproval: { approved: false, approvedBy: null, roadmapMilestone: null, quote: null },
      versionTargets: [],
      deployTargets: [],
      changelogFragments: [],
      preparedAt: null,
    },
  });
  sh('git checkout -q -b plan/2026-09-14-major');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');

  assert.throws(() => runPrepare(root, { write: false }), /majorApproval/);
  fs.rmSync(root, { recursive: true, force: true });
});

test('prepare: rejects plan not yet closed', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-14-open', { status: 'in_progress' });
  sh('git checkout -q -b plan/2026-09-14-open');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');

  assert.throws(() => runPrepare(root, { write: false }), /status="in_progress"/);
  fs.rmSync(root, { recursive: true, force: true });
});

test('finalize: assertHumanInteractive blocks CURSOR_AGENT=true', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-14-agent-block');
  sh('git checkout -q -b plan/2026-09-14-agent-block');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');
  runPrepare(root, { write: true });
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "release: prepare"');

  assert.throws(() => runFinalize(root, { env: { CURSOR_AGENT: 'true' } }), /CURSOR_AGENT/);
  assert.throws(() => runFinalize(root, { env: { CODEX_THREAD_ID: 'thread' } }), /CODEX_THREAD_ID/);
  assert.throws(() => runFinalize(root, { env: { CODEX_SESSION_ID: 'session' } }), /CODEX_SESSION_ID/);
  fs.rmSync(root, { recursive: true, force: true });
});

test('greenfield first release: base branch has no version file — finalize uses 0.0.0 baseline without checkout failure', () => {
  // base branch = только hooks-config (как после install.mjs на пустом репо);
  // package.json, release-targets.json и state.json появляются в ветке плана.
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'mc-release-greenfield-'));
  const sh = (cmd) => execSync(cmd, { cwd: root, stdio: ['ignore', 'pipe', 'pipe'], encoding: 'utf8' });
  fs.mkdirSync(path.join(root, '.cursor', 'hooks'), { recursive: true });
  fs.writeFileSync(
    path.join(root, '.cursor', 'hooks', 'hooks-config.json'),
    JSON.stringify({
      agentPlanPath: 'agent-plans',
      baseBranch: 'main',
      versioning: { mode: 'release-train', versionFile: 'package.json', versionField: 'version', changelogPath: 'CHANGELOG.md', release: {} },
    })
  );
  sh('git init -q -b main && git config user.email t@t && git config user.name t');
  sh('git -c user.email=t@t -c user.name=t add -A && git -c user.email=t@t -c user.name=t commit -q -m "install framework"');

  sh('git checkout -q -b plan/2026-09-21-scaffold');
  fs.writeFileSync(path.join(root, 'package.json'), JSON.stringify({ name: 'root', version: '0.0.0' }, null, 2) + '\n');
  fs.writeFileSync(path.join(root, 'CHANGELOG.md'), '# Changelog\n');
  fs.mkdirSync(path.join(root, 'apps', 'web'), { recursive: true });
  fs.writeFileSync(path.join(root, 'apps', 'web', 'package.json'), JSON.stringify({ name: 'web', version: '0.0.0' }, null, 2) + '\n');
  fs.mkdirSync(path.join(root, 'docs', 'releases'), { recursive: true });
  fs.writeFileSync(
    path.join(root, 'docs', 'releases', 'release-targets.json'),
    JSON.stringify({ schemaVersion: 1, targets: { web: { pathPrefix: 'apps/web/', versionFile: 'apps/web/package.json', kind: 'app', build: 'node --version' } } })
  );
  const statePath = writePlanState(root, '2026-09-21-scaffold', {
    branch: 'plan/2026-09-21-scaffold',
    release: {
      schemaVersion: 1,
      sliceId: '2026-09-21-scaffold',
      summary: 'Project scaffold',
      rootBumpIntent: 'minor',
      majorApproval: { approved: false, approvedBy: null, roadmapMilestone: null, quote: null },
      versionTargets: [{ target: 'web', bump: 'minor', reason: 'initial scaffold' }],
      deployTargets: [],
      changelogFragments: [],
      preparedAt: null,
    },
  });
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "scaffold + plan artifacts"');

  const prepared = runPrepare(root, { write: true });
  assert.equal(prepared.root.previousVersion, '0.0.0');
  assert.equal(prepared.root.version, '0.1.0');
  assert.equal(prepared.tag, 'v0.1.0');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "release: prepare v0.1.0"');

  assert.equal(runVerify(root, {}).pass, true);

  const finalized = runFinalize(root, { env: {} });
  assert.equal(finalized.tag, 'v0.1.0');
  assert.equal(finalized.root.previousVersion, '0.0.0');
  assert.equal(sh('git branch --show-current').trim(), 'main');

  const manifest = JSON.parse(fs.readFileSync(path.join(root, 'docs', 'releases', 'v0.1.0.json'), 'utf8'));
  assert.equal(manifest.root.previousVersion, '0.0.0');
  assert.equal(manifest.root.bump, 'minor');
  assert.equal(manifest.targets[0].target, 'web');
  assert.equal(manifest.targets[0].previousVersion, null); // target впервые версионируется
  assert.equal(manifest.targets[0].version, '0.1.0');

  const rootPkgOnMain = JSON.parse(sh('git show main:package.json'));
  assert.equal(rootPkgOnMain.version, '0.1.0');
  assert.equal(JSON.parse(fs.readFileSync(statePath, 'utf8')).gates.release_finalization.status, 'pass');

  fs.rmSync(root, { recursive: true, force: true });
});

test('finalize: data-level failure before mutation leaves the user on the plan branch', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-21-nomut');
  sh('git checkout -q -b plan/2026-09-21-nomut');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');
  // prepare не выполнен → finalize должен отказать ДО checkout base.
  assert.throws(() => runFinalize(root, { env: {} }), /не подготовлен/);
  assert.equal(sh('git branch --show-current').trim(), 'plan/2026-09-21-nomut');
  assert.equal(sh('git status --porcelain').trim(), '');
  fs.rmSync(root, { recursive: true, force: true });
});

test('finalize: STALE_RELEASE_BASE denies when base branch advanced since prepare', () => {
  const { root, sh } = makeRepo();
  writePlanState(root, '2026-09-14-stale');
  sh('git checkout -q -b plan/2026-09-14-stale');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "plan artifacts"');
  runPrepare(root, { write: true });
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "release: prepare"');

  // base branch продвигается дальше после prepare
  sh('git checkout -q main');
  fs.writeFileSync(path.join(root, 'unrelated.txt'), 'x');
  sh('git add -A && git -c user.email=t@t -c user.name=t commit -q -m "unrelated change on main"');
  sh('git checkout -q plan/2026-09-14-stale');

  assert.throws(() => runFinalize(root, { env: {} }), /STALE_RELEASE_BASE/);
  fs.rmSync(root, { recursive: true, force: true });
});
