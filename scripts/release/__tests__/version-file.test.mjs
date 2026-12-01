import { test } from 'node:test';
import assert from 'node:assert/strict';
import { detectFormat, readVersion, writeVersion, bumpSemver, maxBump, parseSemver } from '../lib/version-file.mjs';

test('detectFormat: расширения json/toml/text', () => {
  assert.equal(detectFormat('package.json'), 'json');
  assert.equal(detectFormat('Cargo.toml'), 'toml');
  assert.equal(detectFormat('VERSION'), 'text');
});

test('readVersion: json по полю', () => {
  assert.equal(readVersion('{"version":"1.2.3"}', 'json', 'version'), '1.2.3');
  assert.equal(readVersion('{"other":"x"}', 'json', 'version'), null);
  assert.equal(readVersion('not json', 'json', 'version'), null);
});

test('readVersion: toml первая строка version = "x"', () => {
  const toml = '[package]\nname = "x"\nversion = "2.0.1"\n';
  assert.equal(readVersion(toml, 'toml'), '2.0.1');
});

test('readVersion: text — весь файл trim', () => {
  assert.equal(readVersion('  3.4.5\n', 'text'), '3.4.5');
  assert.equal(readVersion('   \n', 'text'), null);
});

test('writeVersion: json сохраняет форматирование остального файла', () => {
  const raw = '{\n  "name": "pkg",\n  "version": "1.0.0",\n  "private": true\n}\n';
  const updated = writeVersion(raw, 'json', 'version', '1.1.0');
  assert.match(updated, /"version": "1\.1\.0"/);
  assert.match(updated, /"name": "pkg"/);
  assert.match(updated, /"private": true/);
});

test('writeVersion: json бросает, если поле не найдено', () => {
  assert.throws(() => writeVersion('{"name":"pkg"}', 'json', 'version', '1.1.0'));
});

test('writeVersion: toml заменяет только строку version', () => {
  const raw = '[package]\nname = "x"\nversion = "2.0.1"\nedition = "2021"\n';
  const updated = writeVersion(raw, 'toml', null, '2.1.0');
  assert.match(updated, /version = "2\.1\.0"/);
  assert.match(updated, /name = "x"/);
  assert.match(updated, /edition = "2021"/);
});

test('writeVersion: text сохраняет trailing newline оригинала', () => {
  assert.equal(writeVersion('1.0.0\n', 'text', null, '1.1.0'), '1.1.0\n');
  assert.equal(writeVersion('1.0.0', 'text', null, '1.1.0'), '1.1.0');
});

test('parseSemver: строгий x.y.z, бросает на невалидном', () => {
  assert.deepEqual(parseSemver('1.2.3'), { major: 1, minor: 2, patch: 3 });
  assert.throws(() => parseSemver('v1.2'));
});

test('bumpSemver: patch/minor/major', () => {
  assert.equal(bumpSemver('1.2.3', 'patch'), '1.2.4');
  assert.equal(bumpSemver('1.2.3', 'minor'), '1.3.0');
  assert.equal(bumpSemver('1.2.3', 'major'), '2.0.0');
});

test('maxBump: patch < minor < major', () => {
  assert.equal(maxBump('patch', 'minor'), 'minor');
  assert.equal(maxBump('major', 'minor'), 'major');
  assert.equal(maxBump(null, 'patch'), 'patch');
  assert.equal(maxBump('minor', null), 'minor');
});
