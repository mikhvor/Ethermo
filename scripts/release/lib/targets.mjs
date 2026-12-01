/**
 * Работа с independent-версионируемыми targets из `release-targets.json`:
 * diff-based inference, чтение/запись версий, вычисление deploy targets
 * (consumer rule — release-model.md § Consumer rule).
 */

import fs from 'node:fs';
import path from 'node:path';
import { detectFormat, readVersion, writeVersion, bumpSemver, maxBump } from './version-file.mjs';

/**
 * Для каждого target из конфига, чей `pathPrefix` пересекается с diff-файлами,
 * возвращает target id. Не определяет bump kind — только затронутость.
 */
export function inferAffectedTargetIds(diffFiles, targetsConfig) {
  const affected = new Set();
  for (const [targetId, def] of Object.entries(targetsConfig)) {
    const prefix = def.pathPrefix;
    if (!prefix) continue;
    if (diffFiles.some((f) => f.startsWith(prefix))) affected.add(targetId);
  }
  return affected;
}

/**
 * Объединяет explicit `versionTargets` (из state.json, bump kind выставлен
 * агентом) с diff-inferred targets, которых нет в explicit списке (получают
 * default bump "patch" + пометку auto-inferred — И7-подобная защитная сетка
 * от забытого changelogFragment/versionTarget).
 */
export function mergeVersionTargets(explicitVersionTargets, diffFiles, targetsConfig) {
  const byId = new Map();
  for (const vt of explicitVersionTargets || []) {
    byId.set(vt.target, { target: vt.target, bump: vt.bump, reason: vt.reason || null });
  }
  const affected = inferAffectedTargetIds(diffFiles, targetsConfig);
  for (const targetId of affected) {
    if (!byId.has(targetId)) {
      byId.set(targetId, { target: targetId, bump: 'patch', reason: 'auto-inferred from diff (no explicit versionTarget entry)' });
    }
  }
  return Array.from(byId.values());
}

/**
 * Вычисляет deployTargets: explicit deployTargets из state.json + targets,
 * чей `deployOn` пересекается с pathPrefix любого забампанного target-а
 * (consumer rule) — минус сами забампанные targets.
 */
export function computeDeployTargets(explicitDeployTargets, versionTargets, targetsConfig) {
  const bumpedIds = new Set((versionTargets || []).map((vt) => vt.target));
  const bumpedPrefixes = Array.from(bumpedIds)
    .map((id) => targetsConfig[id] && targetsConfig[id].pathPrefix)
    .filter(Boolean);

  const deploy = new Set(explicitDeployTargets || []);
  for (const [targetId, def] of Object.entries(targetsConfig)) {
    if (bumpedIds.has(targetId)) continue;
    const deployOn = def.deployOn || [];
    if (deployOn.some((dep) => bumpedPrefixes.includes(dep))) deploy.add(targetId);
  }
  return Array.from(deploy);
}

/** Читает текущую версию root либо target по конфигу version-файла. */
export function readFileVersion(repoRoot, versionFile, format, field) {
  const p = path.join(repoRoot, versionFile);
  const raw = fs.readFileSync(p, 'utf8');
  const fmt = format || detectFormat(versionFile);
  const v = readVersion(raw, fmt, field);
  if (!v) throw new Error(`readFileVersion: не удалось прочитать версию из ${versionFile} (format=${fmt}, field=${field || 'version'})`);
  return v;
}

/** Записывает новую версию в version-файл на диске. */
export function writeFileVersion(repoRoot, versionFile, format, field, newVersion) {
  const p = path.join(repoRoot, versionFile);
  const raw = fs.readFileSync(p, 'utf8');
  const fmt = format || detectFormat(versionFile);
  const updated = writeVersion(raw, fmt, field, newVersion);
  fs.writeFileSync(p, updated, 'utf8');
}

/**
 * Вычисляет план бампов для root + всех affected targets: текущая/новая версия,
 * bump kind. Чистая функция (без файлового I/O) — принимает уже прочитанные версии.
 *
 * @param rootCurrentVersion  текущая root-версия (строка "x.y.z").
 * @param rootBump            'patch'|'minor'|'major'.
 * @param targetVersions      Map targetId -> текущая версия.
 * @param versionTargets      [{ target, bump }] (см. mergeVersionTargets).
 */
export function computeBumpPlan(rootCurrentVersion, rootBump, targetVersions, versionTargets) {
  const rootNext = bumpSemver(rootCurrentVersion, rootBump);
  const targets = (versionTargets || []).map((vt) => {
    const current = targetVersions.get(vt.target);
    if (!current) throw new Error(`computeBumpPlan: нет текущей версии для target "${vt.target}"`);
    return {
      target: vt.target,
      bump: vt.bump || 'patch',
      previousVersion: current,
      version: bumpSemver(current, vt.bump || 'patch'),
      reason: vt.reason || null,
    };
  });
  return {
    root: { previousVersion: rootCurrentVersion, version: rootNext, bump: rootBump },
    targets,
  };
}

/** Экспорт для повторного использования в других lib-модулях. */
export { maxBump };
