/**
 * `release verify` — прогоняет build-команду каждого затронутого target-а
 * (`release-targets.json.targets[].build`) и проверяет self-consistency
 * манифест-полей в `state.json.release`, до финализации.
 */

import { spawnSync } from 'node:child_process';
import { loadVersioningConfig, loadReleaseTargets } from './config.mjs';
import * as git from './git.mjs';
import { findReleasePlan } from './plan-state.mjs';
import { readFileVersion } from './targets.mjs';

function runBuildCommand(repoRoot, command) {
  const res = spawnSync(command, { cwd: repoRoot, shell: true, encoding: 'utf8' });
  return { command, exitCode: res.status, stdout: res.stdout || '', stderr: res.stderr || '' };
}

/**
 * @param repoRoot корень репозитория.
 * @param opts     { planId?: string, skipBuild?: boolean } — skipBuild только для тестов CLI-логики.
 * @returns { pass: boolean, checks: [{name, pass, detail}], builds: [...] }
 */
export function runVerify(repoRoot, opts = {}) {
  const versioning = loadVersioningConfig(repoRoot);
  const releaseTargetsConfig = loadReleaseTargets(repoRoot, versioning).targets;
  const currentBranch = git.currentBranch(repoRoot);
  const planEntry = findReleasePlan(repoRoot, versioning.agentPlanPath, currentBranch, opts.planId);
  if (!planEntry) {
    throw new Error(`release verify: не найден план release-train для ветки "${currentBranch}".`);
  }
  const { state } = planEntry;
  const release = state.release || {};
  const checks = [];

  checks.push({
    name: 'prepared',
    pass: Boolean(release.preparedAt),
    detail: release.preparedAt ? `preparedAt=${release.preparedAt}` : 'release.preparedAt пуст — запусти "release prepare --write" сначала',
  });

  const tagConsistent = release.plannedTag === `v${release.plannedRootVersion}`;
  checks.push({
    name: 'tag-consistency',
    pass: tagConsistent,
    detail: tagConsistent
      ? `${release.plannedTag} == v${release.plannedRootVersion}`
      : `plannedTag="${release.plannedTag}" != "v${release.plannedRootVersion}"`,
  });

  const manifestConsistent = String(release.manifestPath || '').endsWith(`${release.plannedTag}.json`);
  checks.push({
    name: 'manifest-path-consistency',
    pass: manifestConsistent,
    detail: manifestConsistent ? release.manifestPath : `manifestPath="${release.manifestPath}" не заканчивается на "${release.plannedTag}.json"`,
  });

  let rootFileVersion = null;
  try {
    rootFileVersion = readFileVersion(repoRoot, versioning.versionFile, versioning.versionFormat, versioning.versionField);
  } catch (e) {
    checks.push({ name: 'root-version-file-readable', pass: false, detail: e.message });
  }
  if (rootFileVersion !== null) {
    const rootMatches = rootFileVersion === release.plannedRootVersion;
    checks.push({
      name: 'root-version-file-matches-plan',
      pass: rootMatches,
      detail: rootMatches
        ? rootFileVersion
        : `${versioning.versionFile} содержит "${rootFileVersion}", ожидалось "${release.plannedRootVersion}" — запусти "release prepare --write" повторно`,
    });
  }

  const staleBase = git.mergeBase(repoRoot, versioning.baseBranch, currentBranch);
  const baseStable = staleBase === release.baseCommit;
  checks.push({
    name: 'base-not-stale',
    pass: baseStable,
    detail: baseStable
      ? `baseCommit=${release.baseCommit}`
      : `STALE_RELEASE_BASE: ${versioning.baseBranch} продвинулся дальше (${staleBase} != ${release.baseCommit}) — запусти "release prepare --write" повторно`,
  });

  const builds = [];
  for (const vt of release.versionTargets || []) {
    const def = releaseTargetsConfig[vt.target];
    if (!def) {
      checks.push({ name: `target-config:${vt.target}`, pass: false, detail: `target "${vt.target}" не найден в release-targets.json` });
      continue;
    }
    let fileVersionOk = true;
    try {
      readFileVersion(repoRoot, def.versionFile, def.format, def.field);
    } catch (e) {
      fileVersionOk = false;
      checks.push({ name: `target-version-file:${vt.target}`, pass: false, detail: e.message });
    }
    if (fileVersionOk) checks.push({ name: `target-version-file:${vt.target}`, pass: true, detail: def.versionFile });

    if (def.build && !opts.skipBuild) {
      const result = runBuildCommand(repoRoot, def.build);
      builds.push({ target: vt.target, ...result });
      checks.push({
        name: `build:${vt.target}`,
        pass: result.exitCode === 0,
        detail: result.exitCode === 0 ? `"${def.build}" exit 0` : `"${def.build}" exit ${result.exitCode}: ${result.stderr.slice(0, 300)}`,
      });
    }
  }

  const pass = checks.every((c) => c.pass);
  return { pass, checks, builds };
}
