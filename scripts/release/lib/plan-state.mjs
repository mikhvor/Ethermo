/**
 * Поиск и работа с `state.json` планов для release-train (root bump computation,
 * поиск плана текущей ветки). Dependency-free (только node:fs/path).
 */

import fs from 'node:fs';
import path from 'node:path';

/** Все `state.json` в `<agentPlanPath>/*` (кроме `_template*`). */
export function listPlanStates(repoRoot, agentPlanPath) {
  const plansRoot = path.join(repoRoot, agentPlanPath);
  if (!fs.existsSync(plansRoot)) return [];
  const results = [];
  for (const e of fs.readdirSync(plansRoot, { withFileTypes: true })) {
    if (!e.isDirectory() || e.name.startsWith('_template')) continue;
    const statePath = path.join(plansRoot, e.name, 'state.json');
    if (!fs.existsSync(statePath)) continue;
    try {
      const state = JSON.parse(fs.readFileSync(statePath, 'utf8'));
      results.push({ dir: path.join(plansRoot, e.name), statePath, state });
    } catch {
      // невалидный state.json — не наша забота, поймает validate-plan-artifacts
    }
  }
  return results;
}

/**
 * Находит план release-train-слайса для финализации: `branch` совпадает с
 * текущей веткой, есть блок `release`, и он ещё не подготовлен (`preparedAt`
 * пуст) — либо явно запрошенный planId.
 */
export function findReleasePlan(repoRoot, agentPlanPath, currentBranch, planId) {
  const all = listPlanStates(repoRoot, agentPlanPath);
  const candidates = all.filter((p) => p.state.release && (planId ? p.state.plan === planId : p.state.branch === currentBranch));
  if (candidates.length === 0) return null;
  // Предпочитаем ещё не подготовленный; иначе — последний найденный (для verify/finalize после prepare).
  return candidates.find((p) => !p.state.release.preparedAt) || candidates[candidates.length - 1];
}

export function saveState(planEntry) {
  fs.writeFileSync(planEntry.statePath, JSON.stringify(planEntry.state, null, 2) + '\n', 'utf8');
}

const BUMP_RANK = { patch: 1, minor: 2, major: 3 };

/**
 * Root bump = max wins среди применимых кандидатов (release-model.md § Root bump rules):
 *   patch — baseline (любой закрытый план);
 *   minor — proposal_implementation_scope === "full";
 *   major — release.rootBumpIntent === "major" И majorApproval.approved с непустой quote.
 *
 * @param states массив state.json (обычно один план на release slice).
 * @returns { bump: 'patch'|'minor'|'major', reasons: string[] }
 */
export function computeRootBumpIntent(states) {
  let bump = 'patch';
  const reasons = ['baseline: closed plan'];

  for (const state of states) {
    if (state.proposal_implementation_scope === 'full' && BUMP_RANK.minor > BUMP_RANK[bump]) {
      bump = 'minor';
      reasons.push(`${state.plan}: proposal_implementation_scope=full`);
    }
    const release = state.release || {};
    const intent = release.rootBumpIntent;
    if (intent === 'major') {
      const approval = release.majorApproval || {};
      if (approval.approved === true && String(approval.quote || '').trim() !== '') {
        if (BUMP_RANK.major > BUMP_RANK[bump]) bump = 'major';
        reasons.push(`${state.plan}: rootBumpIntent=major (approved: "${approval.quote}")`);
      } else {
        // major без approval — не эскалируем, но не молчим: caller решает, останавливать или нет.
        reasons.push(`${state.plan}: rootBumpIntent=major БЕЗ majorApproval.approved+quote — ИГНОРИРУЕТСЯ, эскалация невозможна`);
      }
    } else if (intent === 'minor' && BUMP_RANK.minor > BUMP_RANK[bump]) {
      bump = 'minor';
      reasons.push(`${state.plan}: rootBumpIntent=minor`);
    }
  }

  return { bump, reasons };
}

/** true, если план объявляет major-intent без валидного approval (caller должен остановиться и указать fix). */
export function hasUnapprovedMajorIntent(states) {
  return states.some((state) => {
    const release = state.release || {};
    if (release.rootBumpIntent !== 'major') return false;
    const approval = release.majorApproval || {};
    return !(approval.approved === true && String(approval.quote || '').trim() !== '');
  });
}
