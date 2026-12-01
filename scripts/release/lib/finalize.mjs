/**
 * `release finalize` — TTY-only, только пользователь: squash-merge плана в
 * base branch, annotated tag `v<root>`, релизный манифест `docs/releases/v<root>.json`,
 * `gates.release_finalization = pass` + `gates.closure = done`. Никогда не
 * вызывает `git push` (см. `git.mjs` FORBIDDEN_GIT_SUBCOMMANDS).
 */

import fs from 'node:fs';
import path from 'node:path';
import { loadVersioningConfig, loadReleaseTargets } from './config.mjs';
import * as git from './git.mjs';
import { findReleasePlan } from './plan-state.mjs';
import { readFileVersion } from './targets.mjs';
import { detectFormat, readVersion } from './version-file.mjs';
import { runVerify } from './verify.mjs';

/** Baseline для первого релиза, когда version-файла на base branch ещё нет. */
export const GREENFIELD_BASELINE_VERSION = '0.0.0';

/**
 * Версия из файла на base branch без checkout. `null`, если файла там нет
 * (первый релиз greenfield) или версия не читается.
 */
function readVersionOnRef(repoRoot, ref, versionFile, format, field) {
  const raw = git.showFile(repoRoot, ref, versionFile);
  if (raw === null) return null;
  try {
    return readVersion(raw, format || detectFormat(versionFile), field) || null;
  } catch {
    return null;
  }
}

/** Защита от запуска агентом (belt-and-suspenders рядом с CLI TTY-гейтом). */
export function assertHumanInteractive(env) {
  const agentMarker = env?.CURSOR_AGENT === 'true' ? 'CURSOR_AGENT'
    : env?.CODEX_THREAD_ID ? 'CODEX_THREAD_ID'
    : env?.CODEX_SESSION_ID ? 'CODEX_SESSION_ID'
    : null;
  if (agentMarker) {
    throw new Error(
      `release finalize: запуск блокирован (${agentMarker}). Финализация релиза — решение человека, ` +
        'выполняется только пользователем в интерактивном терминале (TTY), не агентом.'
    );
  }
}

/** major/minor/major-подобная эвристика для manifest-metadata (informational only). */
function inferBumpKind(previousVersion, nextVersion) {
  const [pMaj, pMin] = String(previousVersion).split('.').map(Number);
  const [nMaj, nMin] = String(nextVersion).split('.').map(Number);
  if (nMaj !== pMaj) return 'major';
  if (nMin !== pMin) return 'minor';
  return 'patch';
}

/**
 * @param repoRoot корень репозитория.
 * @param opts     { planId?: string, env?: object, skipVerify?: boolean (тесты) }
 * @returns { tag, manifestPath, squashCommit, root, targets }
 */
export function runFinalize(repoRoot, opts = {}) {
  assertHumanInteractive(opts.env || process.env);

  const versioning = loadVersioningConfig(repoRoot);
  const releaseTargetsConfig = loadReleaseTargets(repoRoot, versioning).targets;
  const planBranch = git.currentBranch(repoRoot);
  const planEntry = findReleasePlan(repoRoot, versioning.agentPlanPath, planBranch, opts.planId);
  if (!planEntry) {
    throw new Error(`release finalize: не найден план release-train для ветки "${planBranch}".`);
  }
  const release = planEntry.state.release || {};
  if (!release.preparedAt || !release.plannedRootVersion || !release.plannedTag || !release.manifestPath) {
    throw new Error('release finalize: план не подготовлен — запусти "release prepare --write" (и "release verify") сначала.');
  }

  const currentBaseTip = git.revParse(repoRoot, versioning.baseBranch);
  if (currentBaseTip !== release.baseCommit) {
    throw new Error(
      `release finalize: STALE_RELEASE_BASE — ${versioning.baseBranch} продвинулся дальше с момента "prepare" ` +
        `(${currentBaseTip} != ${release.baseCommit}). Запусти "release prepare --write" повторно на актуальной базе.`
    );
  }
  if (git.tagExists(repoRoot, release.plannedTag)) {
    throw new Error(`release finalize: тег "${release.plannedTag}" уже существует — коллизия. Пересчитай версию через "release prepare --write".`);
  }

  if (!opts.skipVerify) {
    const verifyResult = runVerify(repoRoot, { planId: opts.planId, skipBuild: opts.skipBuild });
    if (!verifyResult.pass) {
      const failed = verifyResult.checks.filter((c) => !c.pass).map((c) => `${c.name}: ${c.detail}`);
      throw new Error(`release finalize: "release verify" не прошёл — ${failed.join('; ')}`);
    }
  }

  const planId = planEntry.state.plan;
  const stateRelPath = path.relative(repoRoot, planEntry.statePath).split(path.sep).join('/');
  const manifestRelPath = release.manifestPath;
  const baseBranch = versioning.baseBranch;

  // Снимок "до" читаем с base branch через `git show`, без checkout: все проверки
  // выше и здесь проходят, пока пользователь ещё стоит на ветке плана — при
  // ошибке рабочее дерево не тронуто. Отсутствие файла на base = первый релиз
  // greenfield-репо (version-файл создан в ветке плана) → baseline 0.0.0.
  const rootPreviousVersion =
    readVersionOnRef(repoRoot, baseBranch, versioning.versionFile, versioning.versionFormat, versioning.versionField) ??
    GREENFIELD_BASELINE_VERSION;
  const targetPreviousVersions = new Map();
  for (const vt of release.versionTargets || []) {
    const def = releaseTargetsConfig[vt.target];
    if (!def) continue;
    // null = новый target, впервые версионируется
    targetPreviousVersions.set(vt.target, readVersionOnRef(repoRoot, baseBranch, def.versionFile, def.format, def.field));
  }

  // Единственная мутирующая часть: checkout base + squash. Всё, что могло
  // отказать по данным, уже отказало выше.
  git.checkout(repoRoot, baseBranch);
  git.mergeSquash(repoRoot, planBranch);

  // "После" — squash принёс commit-ы prepare (root/target version-файлы уже забампаны).
  const rootVersionAfter = readFileVersion(repoRoot, versioning.versionFile, versioning.versionFormat, versioning.versionField);
  if (rootVersionAfter !== release.plannedRootVersion) {
    throw new Error(
      `release finalize: после squash-merge root version-файл содержит "${rootVersionAfter}", ожидалось "${release.plannedRootVersion}" — ` +
        `состояние рассинхронизировано. Откати staged squash (git restore --staged --worktree . на ${baseBranch}), ` +
        `вернись на ${planBranch} и повтори "release prepare --write".`
    );
  }

  const manifestTargets = (release.versionTargets || []).map((vt) => {
    const def = releaseTargetsConfig[vt.target];
    const previousVersion = targetPreviousVersions.get(vt.target) ?? null;
    const version = def ? readFileVersion(repoRoot, def.versionFile, def.format, def.field) : null;
    return { target: vt.target, version, previousVersion, bump: vt.bump };
  });

  const nowIso = new Date().toISOString();
  const manifestAbsPath = path.join(repoRoot, manifestRelPath);
  fs.mkdirSync(path.dirname(manifestAbsPath), { recursive: true });

  // squashCommit — самореференс невозможен: хэш коммита зависит от содержимого файлов,
  // которые сами должны нести этот хэш. Оставляем `squashCommit: null` в закоммиченных
  // файлах (поле nullable по схеме) и возвращаем точный хэш из runFinalize — этого
  // достаточно и пользователю (для push), и для трассировки через `git log`/`git tag`.
  const manifest = {
    schemaVersion: 1,
    root: {
      version: release.plannedRootVersion,
      previousVersion: rootPreviousVersion,
      tag: release.plannedTag,
      bump: inferBumpKind(rootPreviousVersion, release.plannedRootVersion),
    },
    targets: manifestTargets,
    slices: [planId],
    finalizedAt: nowIso,
    squashCommit: null,
  };
  fs.writeFileSync(manifestAbsPath, JSON.stringify(manifest, null, 2) + '\n', 'utf8');

  // Читаем свежий state.json из working tree после squash — там уже лежат изменения,
  // сделанные task-агентами и "prepare" на ветке плана.
  const freshState = JSON.parse(fs.readFileSync(path.join(repoRoot, stateRelPath), 'utf8'));
  freshState.release.finalizedAt = nowIso;
  freshState.release.squashCommit = null;
  freshState.gates = freshState.gates || {};
  freshState.gates.release_finalization = {
    status: 'pass',
    date: nowIso,
    tag: release.plannedTag,
    manifest: manifestRelPath,
    notes: null,
  };
  freshState.gates.closure = { ...(freshState.gates.closure || {}), status: 'done', date: nowIso };
  fs.writeFileSync(path.join(repoRoot, stateRelPath), JSON.stringify(freshState, null, 2) + '\n', 'utf8');

  git.add(repoRoot, [manifestRelPath, stateRelPath]);
  const squashCommit = git.commit(repoRoot, `release: ${release.plannedTag}`);
  git.tagAnnotated(repoRoot, release.plannedTag, `Release ${release.plannedTag}`);

  return {
    tag: release.plannedTag,
    manifestPath: manifestRelPath,
    squashCommit,
    baseBranch,
    root: { version: release.plannedRootVersion, previousVersion: rootPreviousVersion },
    targets: manifestTargets,
  };
}
