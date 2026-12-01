import { test } from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { buildRootChangelogEntry, buildTargetChangelogEntry, prependChangelogSection } from '../lib/changelog.mjs';

test('buildRootChangelogEntry: short index with plan/tag/manifest', () => {
  const entry = buildRootChangelogEntry({
    version: '2.4.0',
    planId: '2026-09-14-fixture',
    tag: 'v2.4.0',
    manifestPath: 'docs/releases/v2.4.0.json',
    finalizedAt: '2026-09-14T11:00:00Z',
  });
  assert.match(entry, /## \[2\.4\.0\] — 2026-09-14/);
  assert.match(entry, /Plan: 2026-09-14-fixture/);
  assert.match(entry, /Tag: v2\.4\.0/);
  assert.match(entry, /Manifest: docs\/releases\/v2\.4\.0\.json/);
});

test('buildTargetChangelogEntry: up to 3 fragment summaries', () => {
  const entry = buildTargetChangelogEntry({
    version: '1.6.0',
    finalizedAt: '2026-09-14T11:00:00Z',
    fragments: [{ target: 'admin', summary: 'Add feature A' }, { target: 'admin', summary: 'Fix bug B' }],
  });
  assert.match(entry, /Add feature A/);
  assert.match(entry, /Fix bug B/);
});

test('buildTargetChangelogEntry: placeholder when no fragments', () => {
  const entry = buildTargetChangelogEntry({ version: '1.0.1', fragments: [] });
  assert.match(entry, /no changelog fragment recorded/);
});

test('prependChangelogSection: creates file if absent, inserts after first heading', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'mc-release-changelog-'));
  prependChangelogSection(root, 'CHANGELOG.md', '## [1.0.0] — 2026-01-01\n- First release.');
  const content = fs.readFileSync(path.join(root, 'CHANGELOG.md'), 'utf8');
  assert.match(content, /# Changelog/);
  assert.match(content, /## \[1\.0\.0\] — 2026-01-01/);

  prependChangelogSection(root, 'CHANGELOG.md', '## [1.1.0] — 2026-02-01\n- Second release.');
  const updated = fs.readFileSync(path.join(root, 'CHANGELOG.md'), 'utf8');
  const idx110 = updated.indexOf('[1.1.0]');
  const idx100 = updated.indexOf('[1.0.0]');
  assert.ok(idx110 < idx100, 'newest release should appear first');
});
