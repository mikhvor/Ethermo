/**
 * `release prepare [--write]` — вычисляет root bump (max wins) + target bumps
 * (diff по pathPrefix), опционально пишет version-файлы/changelogs и
 * `state.json.release.*`. Единственный легитимный способ поменять root
 * version-файл при `versioning.mode = release-train` (см. git-guard § 8c).
 */

import { loadVersioningConfig, loadReleaseTargets } from './config.mjs';
import * as git from './git.mjs';
import { findReleasePlan, computeRootBumpIntent, hasUnapprovedMajorIntent, saveState } from './plan-state.mjs';
import { mergeVersionTargets, computeDeployTargets, readFileVersion, writeFileVersion, computeBumpPlan } from './targets.mjs';
import { prependChangelogSection, buildRootChangelogEntry, buildTargetChangelogEntry } from './changelog.mjs';

/**
 * @param repoRoot корень репозитория.
 * @param opts     { write?: boolean, planId?: string }
 * @returns { plan, branch, baseCommit, root, tag, targets, deployTargets, manifestPath, reasons, written }
 */
export function runPrepare(repoRoot, opts = {}) {
  const versioning = loadVersioningConfig(repoRoot);
  const releaseTargetsConfig = loadReleaseTargets(repoRoot, versioning).targets;

  const currentBranch = git.currentBranch(repoRoot);
  const planEntry = findReleasePlan(repoRoot, versioning.agentPlanPath, currentBranch, opts.planId);
  if (!planEntry) {
    throw new Error(
      `release prepare: не найден план с блоком "release" для ветки "${currentBranch}" в ${versioning.agentPlanPath}/. ` +
        'Убедись, что governor-orchestrator заполнил state.json.release при создании плана.'
    );
  }
  const { state } = planEntry;
  if (state.status !== 'closed') {
    throw new Error(`release prepare: план "${state.plan}" имеет status="${state.status}" — prepare разрешён только после plan close (status="closed").`);
  }
  if (hasUnapprovedMajorIntent([state])) {
    throw new Error(
      `release prepare: план "${state.plan}" имеет release.rootBumpIntent="major" без release.majorApproval.approved+quote. ` +
        'Получи явное product approval (дословная цитата PO) перед финализацией, или понизь rootBumpIntent.'
    );
  }

  // baseCommit = вершина base branch на момент prepare (не merge-base — merge-base не
  // двигается при линейном продвижении base, а нам нужно поймать именно продвижение
  // base другими релизами до finalize — STALE_RELEASE_BASE, release-model.md § Конфликты).
  const baseCommit = git.revParse(repoRoot, versioning.baseBranch);
  const divergePoint = git.mergeBase(repoRoot, versioning.baseBranch, currentBranch);
  const diffFiles = git.diffNameOnly(repoRoot, divergePoint, 'HEAD');

  const { bump: rootBump, reasons } = computeRootBumpIntent([state]);
  const rootCurrentVersion = readFileVersion(repoRoot, versioning.versionFile, versioning.versionFormat, versioning.versionField);

  const versionTargets = mergeVersionTargets(state.release.versionTargets, diffFiles, releaseTargetsConfig);
  const targetVersions = new Map();
  for (const vt of versionTargets) {
    const def = releaseTargetsConfig[vt.target];
    if (!def || !def.versionFile) {
      throw new Error(`release prepare: target "${vt.target}" не найден (или без versionFile) в release-targets.json.`);
    }
    targetVersions.set(vt.target, readFileVersion(repoRoot, def.versionFile, def.format, def.field));
  }

  const bumpPlan = computeBumpPlan(rootCurrentVersion, rootBump, targetVersions, versionTargets);
  const tag = `v${bumpPlan.root.version}`;
  if (git.tagExists(repoRoot, tag)) {
    throw new Error(`release prepare: тег "${tag}" уже существует — коллизия версий. Проверь параллельные релизы и пересчитай.`);
  }

  const deployTargets = computeDeployTargets(state.release.deployTargets, versionTargets, releaseTargetsConfig);
  const manifestPath = `docs/releases/${tag}.json`;

  const result = {
    plan: state.plan,
    branch: currentBranch,
    baseCommit,
    root: bumpPlan.root,
    tag,
    targets: bumpPlan.targets,
    deployTargets,
    manifestPath,
    reasons,
    written: false,
  };

  if (opts.write) {
    writeFileVersion(repoRoot, versioning.versionFile, versioning.versionFormat, versioning.versionField, bumpPlan.root.version);
    if (versioning.changelogPath) {
      prependChangelogSection(
        repoRoot,
        versioning.changelogPath,
        buildRootChangelogEntry({ version: bumpPlan.root.version, planId: state.plan, tag, manifestPath, summary: state.release.summary })
      );
    }

    for (const t of bumpPlan.targets) {
      const def = releaseTargetsConfig[t.target];
      writeFileVersion(repoRoot, def.versionFile, def.format, def.field, t.version);
      if (def.changelog) {
        const fragments = (state.release.changelogFragments || []).filter((f) => f.target === t.target);
        prependChangelogSection(repoRoot, def.changelog, buildTargetChangelogEntry({ version: t.version, fragments }));
      }
    }

    const nowIso = new Date().toISOString();
    state.release.preparedAt = nowIso;
    state.release.baseCommit = baseCommit;
    state.release.plannedRootVersion = bumpPlan.root.version;
    state.release.plannedTag = tag;
    state.release.manifestPath = manifestPath;
    state.release.versionTargets = bumpPlan.targets.map((t) => ({ target: t.target, bump: t.bump, reason: t.reason }));
    state.release.deployTargets = deployTargets;
    saveState(planEntry);

    result.written = true;
  }

  return result;
}
