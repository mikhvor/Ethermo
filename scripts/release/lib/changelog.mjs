/**
 * Root/target changelog helpers для release-train: root — короткий индекс
 * релизов (план, тег, манифест); target — 1-3 строки из changelogFragments.
 * Dependency-free (только node:fs/path).
 */

import fs from 'node:fs';
import path from 'node:path';

/** Вставляет новую секцию сразу после первого `# `-заголовка (или в самое начало, если заголовка нет). */
function insertSection(raw, sectionMarkdown) {
  const content = raw == null ? '' : String(raw);
  const lines = content.split(/\r?\n/);
  const headingIdx = lines.findIndex((l) => /^#\s+/.test(l));
  if (headingIdx === -1) {
    return `${sectionMarkdown}\n${content}`.replace(/\n+$/, '\n');
  }
  const before = lines.slice(0, headingIdx + 1);
  const after = lines.slice(headingIdx + 1);
  // Пропускаем пустые строки сразу после заголовка, чтобы не копить пустоты.
  while (after.length && after[0].trim() === '') after.shift();
  return [...before, '', sectionMarkdown, '', ...after].join('\n').replace(/\n{3,}/g, '\n\n').replace(/\n+$/, '\n');
}

/** Дата в `YYYY-MM-DD` из ISO-строки (или из `new Date()`, если не передана). */
function dateOnly(isoDate) {
  return (isoDate ? new Date(isoDate) : new Date()).toISOString().slice(0, 10);
}

/**
 * Root changelog — короткий индекс релизов: версия, план, тег, манифест.
 * @param raw    текущее содержимое root changelog (или '' для нового файла).
 * @param entry  { version, planId, tag, manifestPath, summary? }
 */
export function buildRootChangelogEntry(entry) {
  const lines = [
    `## [${entry.version}] — ${dateOnly(entry.finalizedAt)}`,
    `- Plan: ${entry.planId}`,
    `- Tag: ${entry.tag}`,
    `- Manifest: ${entry.manifestPath}`,
  ];
  if (entry.summary) lines.push(`- ${entry.summary}`);
  return lines.join('\n');
}

/**
 * Target changelog — 1-3 строки из changelogFragments, отфильтрованных по target.
 * @param entry { version, fragments: [{ target, summary }] }
 */
export function buildTargetChangelogEntry(entry) {
  const lines = [`## [${entry.version}] — ${dateOnly(entry.finalizedAt)}`];
  const summaries = (entry.fragments || []).map((f) => f.summary).filter(Boolean);
  if (summaries.length === 0) lines.push('- (no changelog fragment recorded)');
  for (const s of summaries.slice(0, 3)) lines.push(`- ${s}`);
  return lines.join('\n');
}

/** Читает changelog-файл (пустая строка, если отсутствует), вставляет секцию, пишет обратно. */
export function prependChangelogSection(repoRoot, changelogRelPath, sectionMarkdown) {
  const p = path.join(repoRoot, changelogRelPath);
  const raw = fs.existsSync(p) ? fs.readFileSync(p, 'utf8') : '# Changelog\n';
  fs.mkdirSync(path.dirname(p), { recursive: true });
  fs.writeFileSync(p, insertSection(raw, sectionMarkdown), 'utf8');
}
