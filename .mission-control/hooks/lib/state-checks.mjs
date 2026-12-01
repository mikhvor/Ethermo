/**
 * Ядро машинной валидации plan-артефактов Workflow v3.
 *
 * Dependency-free (только node:*): используется и hook-скриптами в целевом
 * репозитории и CLI scripts/validate-state.mjs фреймворка.
 *
 * Спецификация — state.schema.json, и она исполняется: форму state.json (типы, словари,
 * обязательные поля, шаблоны id) проверяет сама схема через lib/json-schema.mjs, а
 * словари статусов этот модуль берёт из неё же. Рукописный код ниже — инварианты между
 * полями (x-invariants схемы), которые JSON Schema выразить не может.
 *
 * Результат каждой функции: { errors: string[], warnings: string[] }.
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { validateAgainstSchema } from './json-schema.mjs';

/**
 * Схема state.json. В установке она лежит рядом с библиотекой в schemas/ (та же схема, что
 * лежит в docs для людей); в репозитории фреймворка — `framework/schemas/`.
 * Нет файла или он не JSON — исключение: без схемы проверять нечем.
 */
function loadStateSchema() {
  const here = path.dirname(fileURLToPath(import.meta.url));
  const inFramework = here.split(path.sep).slice(-4).join('/') === 'framework/hooks/scripts/lib';
  const file = inFramework
    ? path.join(here, '..', '..', '..', 'schemas', 'state.schema.json')
    : path.join(here, '..', 'schemas', 'state.schema.json');
  let raw;
  try {
    raw = fs.readFileSync(file, 'utf8');
  } catch (e) {
    throw new Error(`схема state.json не прочитана (${file}: ${e.code || e.message}). Восстанови файл: node <mission-control>/scripts/install.mjs --target . --upgrade`);
  }
  try {
    return JSON.parse(raw);
  } catch (e) {
    throw new Error(`схема state.json невалидна (${file}: ${e.message}). Восстанови файл: node <mission-control>/scripts/install.mjs --target . --upgrade`);
  }
}
export const STATE_SCHEMA = loadStateSchema();

/** Словарь из схемы; отсутствие — исключение (схему поменяли, а путь здесь — нет). */
function dictionary(node, name) {
  if (!node || !Array.isArray(node.enum)) throw new Error(`state.schema.json: словарь «${name}» не найден — схема изменилась, обнови state-checks.mjs`);
  return node.enum;
}
export const PLAN_STATUSES = dictionary(STATE_SCHEMA.properties?.status, 'properties.status');
export const LEGACY_PLAN_STATUSES = ['done', 'merged', 'completed'];
export const AGENT_STATUSES = dictionary(STATE_SCHEMA.definitions?.agentTask?.properties?.status, 'definitions.agentTask.status');
export const GATE_STATUSES = dictionary(STATE_SCHEMA.definitions?.gateStatus, 'definitions.gateStatus');
export const EXECUTION_MODES = dictionary(STATE_SCHEMA.properties?.execution_mode, 'properties.execution_mode');
export const SEMVER_RE = /^([0-9]+)\.([0-9]+)\.([0-9]+)$/;
export const APPROVAL_PHRASES = [
  'разрешаю выполнить этот план без субагентов',
  'execute this plan without subagents',
];
export const MAX_BASE_TASKS = 8; // И7, значение по умолчанию (limits.max_tasks_per_plan)

/**
 * Лимиты процесса. Значения по умолчанию — документированные значения фреймворка;
 * `.install-config.yml` § limits переопределяет их через hooks-config.json.
 *   maxTasksPerPlan — И7: базовых задач в плане;
 *   maxTaskBudget   — потолок бюджета задач, который proposal может выделить срезу
 *                     (state.json.task_budget.max_tasks);
 *   maxFixCycles    — fix-циклов на план; следующий — только с подтверждением пользователя.
 */
export const DEFAULT_LIMITS = { maxTasksPerPlan: MAX_BASE_TASKS, maxTaskBudget: 16, maxFixCycles: 3 };

/**
 * Сводит лимиты из hooks-config.json с умолчаниями. Невалидное значение — ошибка, а не
 * молчаливый возврат к умолчанию.
 * @returns {{limits: typeof DEFAULT_LIMITS, errors: string[]}}
 */
export function resolveLimits(raw) {
  const limits = { ...DEFAULT_LIMITS };
  const errors = [];
  if (raw === undefined || raw === null) return { limits, errors };
  if (typeof raw !== 'object' || Array.isArray(raw)) return { limits, errors: ['hooks-config.json: limits должен быть объектом'] };
  for (const key of Object.keys(DEFAULT_LIMITS)) {
    if (raw[key] === undefined || raw[key] === null) continue;
    if (!Number.isInteger(raw[key]) || raw[key] < 1) errors.push(`hooks-config.json: limits.${key} = ${JSON.stringify(raw[key])} — ожидалось целое ≥ 1`);
    else limits[key] = raw[key];
  }
  if (limits.maxTaskBudget < limits.maxTasksPerPlan) {
    errors.push(`hooks-config.json: limits.maxTaskBudget (${limits.maxTaskBudget}) меньше limits.maxTasksPerPlan (${limits.maxTasksPerPlan})`);
  }
  return { limits, errors };
}
// Ревизия правил плана. 1 (или поле отсутствует) — планы до 1.18.0: раунды round_c + round_d,
// patch версии мог бампаться на fix cycle. 2 — раунды round_a / round_b / round_cd, версия на
// fix cycle не меняется. Ревизию задаёт шаблон _template_v3/state.json, по ней валидатор
// отличает новый план от открытого старого без догадок по датам.
export const SCHEMA_REVS = [1, 2];
export const ROUNDS_BY_REV = { 1: ['round_a', 'round_b', 'round_c', 'round_d'], 2: ['round_a', 'round_b', 'round_cd'] };

function result() {
  return { errors: [], warnings: [] };
}

function isNonEmptyString(v) {
  return typeof v === 'string' && v.trim().length > 0;
}

/**
 * Валидирует объект state.json (уже распарсенный).
 * @param {object} state
 * @param {{limits?: object}} [options] limits — блок `limits` из hooks-config.json;
 *   без него действуют DEFAULT_LIMITS.
 */
export function validateState(state, options = {}) {
  const r = result();
  const err = (m) => r.errors.push(m);
  const warn = (m) => r.warnings.push(m);
  const resolved = resolveLimits(options.limits);
  for (const e of resolved.errors) err(e);
  const limits = resolved.limits;

  if (state === null || typeof state !== 'object' || Array.isArray(state)) {
    err('state.json: корень должен быть объектом');
    return r;
  }

  // Legacy-планы (до v3) не валидируем жёстко — только warning.
  if (state.version !== 'v3') {
    warn(`version = ${JSON.stringify(state.version)}: не v3 — legacy-план, строгая валидация пропущена`);
    return r;
  }

  // ── Форма по схеме ──
  // Для планов из текущего шаблона (schema_rev 2) нарушение схемы — ошибка. У планов,
  // созданных до 1.18.0 (без schema_rev), — предупреждение: они заполнялись до того, как
  // схема стала исполняться, и блокировать открытый план задним числом нельзя.
  const schemaIssue = state.schema_rev === 2 ? err : warn;
  for (const e of validateAgainstSchema(state, STATE_SCHEMA)) schemaIssue(`схема: ${e}`);

  // ── Статус плана ──
  if (!PLAN_STATUSES.includes(state.status)) {
    if (LEGACY_PLAN_STATUSES.includes(state.status)) {
      err(`status = "${state.status}" — legacy-синоним; допустимый словарь: ${PLAN_STATUSES.join('|')}. Финальный статус v3-плана — "closed"`);
    } else {
      err(`status = ${JSON.stringify(state.status)} вне словаря ${PLAN_STATUSES.join('|')}`);
    }
  }

  // ── Ревизия правил ──
  const rev = state.schema_rev === undefined ? 1 : state.schema_rev;
  if (!SCHEMA_REVS.includes(rev)) {
    err(`schema_rev = ${JSON.stringify(state.schema_rev)} вне словаря ${SCHEMA_REVS.join('|')} (поле отсутствует = 1, планы до 1.18.0)`);
  }

  // ── Обязательные поля ──
  for (const field of ['plan', 'branch', 'base_branch']) {
    if (!isNonEmptyString(state[field])) err(`поле "${field}" обязательно и должно быть непустой строкой`);
  }

  // ── execution_mode ──
  const mode = state.execution_mode;
  if (!EXECUTION_MODES.includes(mode)) {
    err(`execution_mode = ${JSON.stringify(mode)} вне словаря ${EXECUTION_MODES.join('|')}`);
  } else {
    if (!isNonEmptyString(state.execution_mode_set_by)) err('execution_mode_set_by обязателен (непустая строка)');
    if (!isNonEmptyString(state.execution_mode_set_at)) err('execution_mode_set_at обязателен (непустая строка)');
    if (mode === 'legacy_exempt' && !isNonEmptyString(state.execution_mode_reason)) {
      err('execution_mode = legacy_exempt требует непустого execution_mode_reason');
    }
    if (mode === 'user_approved_same_context' && !APPROVAL_PHRASES.includes(state.execution_mode_approval_quote)) {
      err('execution_mode = user_approved_same_context требует execution_mode_approval_quote, дословно равного approved-фразе @subagent-gate');
    }
  }

  // ── flags ──
  if (state.flags === null || typeof state.flags !== 'object') {
    err('flags обязателен (объект с has_e2e, is_behavioral)');
  } else {
    for (const f of ['has_e2e', 'is_behavioral']) {
      if (typeof state.flags[f] !== 'boolean') err(`flags.${f} обязателен и должен быть boolean`);
    }
  }

  // ── agents ──
  const agents = state.agents;
  if (!Array.isArray(agents)) {
    err('agents должен быть массивом (v3); flat-object — legacy v2 формат');
  } else {
    const ids = new Set();
    let baseTaskCount = 0;
    for (const a of agents) {
      const label = a && a.id ? a.id : '<без id>';
      if (!a || typeof a !== 'object') { err('agents[]: элемент не объект'); continue; }
      for (const f of ['id', 'file', 'assignee']) {
        if (!isNonEmptyString(a[f])) err(`agents[${label}].${f} обязателен`);
      }
      if (ids.has(a.id)) err(`agents[${label}]: дубликат id`);
      ids.add(a.id);
      if (!AGENT_STATUSES.includes(a.status)) {
        err(`agents[${label}].status = ${JSON.stringify(a.status)} вне словаря ${AGENT_STATUSES.join('|')}`);
      }
      if (!Number.isInteger(a.priority) || a.priority < 0) err(`agents[${label}].priority должен быть неотрицательным integer`);
      if (!/^C[0-9]+-/.test(String(a.id))) baseTaskCount += 1;
      validateEvidence(a.execution_evidence, `agents[${label}].execution_evidence`, r);
      if (a.task_review && typeof a.task_review === 'object') {
        const tr = a.task_review;
        if (tr.verdict !== undefined && !['pending', 'pass', 'needs_fix', 'blocked'].includes(tr.verdict)) {
          err(`agents[${label}].task_review.verdict = ${JSON.stringify(tr.verdict)} вне словаря pending|pass|needs_fix|blocked`);
        }
        validateEvidence(tr.subagent_evidence, `agents[${label}].task_review.subagent_evidence`, r);
      }
      if (a.verification && typeof a.verification === 'object') {
        if (a.verification.status !== undefined && !['pending', 'pass', 'fail'].includes(a.verification.status)) {
          err(`agents[${label}].verification.status = ${JSON.stringify(a.verification.status)} вне словаря pending|pass|fail`);
        }
      }
      // Завершённая задача: независимое Task Review и per-agent verification пройдены.
      // Блоки, которых нет в state.json (планы до их появления), и legacy_exempt не проверяются.
      if (a.status === 'done' && mode !== 'legacy_exempt') {
        const tr = a.task_review;
        if (tr && typeof tr === 'object' && tr.required === true) {
          if (tr.verdict !== 'pass') {
            err(`agents[${label}]: status = done требует task_review.verdict = "pass" (сейчас ${JSON.stringify(tr.verdict)}) — запиши результат Task Review до статуса done`);
          } else if (tr.open_blocker_count > 0 || tr.open_high_count > 0) {
            err(`agents[${label}]: status = done при task_review с открытыми BLOCKER/HIGH (${tr.open_blocker_count || 0}/${tr.open_high_count || 0})`);
          }
        }
        if (a.verification && typeof a.verification === 'object' && a.verification.status !== 'pass') {
          err(`agents[${label}]: status = done требует verification.status = "pass" (сейчас ${JSON.stringify(a.verification.status)}) — запиши результат per-agent verification до статуса done`);
        }
      }
    }
    // depends_on ссылается только на существующие id
    for (const a of agents) {
      if (!a || !Array.isArray(a.depends_on)) continue;
      for (const dep of a.depends_on) {
        if (!ids.has(dep)) err(`agents[${a.id}].depends_on: "${dep}" не найден среди agents[].id`);
      }
    }
    // И7: лимит базовых задач — по умолчанию из конфига; срезу proposal может быть выделен
    // бюджет больше (task_budget), но не выше потолка и только с причиной и источником.
    let maxTasks = limits.maxTasksPerPlan;
    let limitName = 'limits.max_tasks_per_plan';
    const budget = state.task_budget;
    if (budget !== undefined && budget !== null) {
      const before = r.errors.length;
      if (typeof budget !== 'object' || Array.isArray(budget)) {
        err('task_budget должен быть объектом { max_tasks, reason, source } или null');
      } else {
        if (!Number.isInteger(budget.max_tasks) || budget.max_tasks <= limits.maxTasksPerPlan || budget.max_tasks > limits.maxTaskBudget) {
          err(`task_budget.max_tasks = ${JSON.stringify(budget.max_tasks)} — ожидалось целое больше лимита по умолчанию (${limits.maxTasksPerPlan}) и не больше потолка limits.max_task_budget (${limits.maxTaskBudget})`);
        }
        if (!isNonEmptyString(budget.reason)) err('task_budget.reason обязателен: почему срезу нужно больше задач');
        if (!isNonEmptyString(budget.source)) err('task_budget.source обязателен: путь к proposal с Task budget в handoff или дословное решение пользователя');
      }
      if (r.errors.length === before) {
        maxTasks = budget.max_tasks;
        limitName = 'task_budget.max_tasks';
      }
    }
    if (baseTaskCount > maxTasks) {
      err(`И7: базовых задач ${baseTaskCount} > ${maxTasks} (${limitName}) — план нужно разбить; больше задач одному срезу выделяет только Task budget в handoff proposal`);
    }
  }

  // ── gates ──
  const gates = state.gates;
  if (gates === null || typeof gates !== 'object') {
    err('gates обязателен (объект)');
  } else {
    for (const name of ['verification', 'review']) {
      if (!gates[name] || typeof gates[name] !== 'object') { err(`gates.${name} обязателен`); continue; }
      if (!GATE_STATUSES.includes(gates[name].status)) {
        err(`gates.${name}.status = ${JSON.stringify(gates[name].status)} вне словаря ${GATE_STATUSES.join('|')}`);
      }
      validateEvidence(gates[name].subagent_evidence, `gates.${name}.subagent_evidence`, r);
    }
    for (const name of ['spec_merge', 'proposal_archive', 'docker_runtime']) {
      if (gates[name] && typeof gates[name] === 'object' && gates[name].status !== undefined
          && !GATE_STATUSES.includes(gates[name].status)) {
        err(`gates.${name}.status = ${JSON.stringify(gates[name].status)} вне словаря ${GATE_STATUSES.join('|')}`);
      }
    }
    if (gates.release_finalization && typeof gates.release_finalization === 'object') {
      const rfStatus = gates.release_finalization.status;
      if (rfStatus !== undefined && !['pending', 'pass', 'not_applicable', 'blocked'].includes(rfStatus)) {
        err(`gates.release_finalization.status = ${JSON.stringify(rfStatus)} вне словаря pending|pass|not_applicable|blocked`);
      }
    }
    // Согласованность review-гейта: pending при заполненном verdict = рассинхрон
    const review = gates.review;
    if (review && review.status === 'pending' && isNonEmptyString(review.verdict) && review.verdict !== 'pending') {
      err(`gates.review: status = "pending", но verdict = "${review.verdict}" — рассинхрон полей`);
    }
  }

  // ── app_version (plan-driven версионирование, 1.7.0) ──
  {
    const bumps = state.flags && state.flags.bumps_version === true;
    const av = state.app_version;
    if (bumps) {
      if (!av || typeof av !== 'object') {
        // Отсутствие блока у планов, созданных до 1.7.0, — warning; наличие флага без блока — ошибка заполнения
        err('flags.bumps_version = true требует блок app_version { base, current }');
      } else {
        const base = SEMVER_RE.exec(String(av.base || ''));
        const current = SEMVER_RE.exec(String(av.current || ''));
        if (!base) err(`app_version.base = ${JSON.stringify(av.base)} — требуется semver x.y.z`);
        if (!current) err(`app_version.current = ${JSON.stringify(av.current)} — требуется semver x.y.z`);
        if (base && current) {
          if (Number(current[1]) !== Number(base[1])) {
            err(`app_version: major изменился (${av.base} → ${av.current}) — план бампает только minor/patch`);
          }
          if (Number(current[2]) !== Number(base[2]) + 1) {
            err(`app_version: minor(current) должен быть minor(base)+1 (${av.base} → ${av.current})`);
          }
          const fixCount = (state.metrics && Number.isInteger(state.metrics.fix_cycle_count))
            ? state.metrics.fix_cycle_count : 0;
          if (rev === 2) {
            if (Number(current[3]) !== 0) {
              err(`app_version: patch(current) = ${current[3]} — fix cycle не меняет версию плана (schema_rev 2): current = <major>.<minor(base)+1>.0, число циклов — только в metrics.fix_cycle_count`);
            }
          } else if (Number(current[3]) > fixCount) {
            // Планы до 1.18.0: patch бампался на fix cycle; циклы, созданные после апгрейда, его не поднимают.
            err(`app_version: patch(current) = ${current[3]}, но metrics.fix_cycle_count = ${fixCount} — patch не может превышать число fix-циклов`);
          }
        }
      }
    } else if (av && typeof av === 'object' && av.current != null) {
      err(`flags.bumps_version = false, но app_version.current = ${JSON.stringify(av.current)} — планы без изменения кода не бампают версию`);
    }
  }

  // ── release (release-train, 1.11.0) ──
  {
    const release = state.release;
    if (release && typeof release === 'object') {
      if (state.flags && state.flags.bumps_version === true) {
        err('release-блок присутствует, но flags.bumps_version = true — release-train бампает root-версию на finalize, а не при создании/fix-cycle плана (взаимоисключимо с semver-per-plan)');
      }
      if (release.rootBumpIntent !== undefined && !['patch', 'minor', 'major'].includes(release.rootBumpIntent)) {
        err(`release.rootBumpIntent = ${JSON.stringify(release.rootBumpIntent)} вне словаря patch|minor|major`);
      }
      if (release.rootBumpIntent === 'major') {
        const ma = release.majorApproval;
        if (!ma || ma.approved !== true || !isNonEmptyString(ma.quote)) {
          err('release.rootBumpIntent = major требует majorApproval.approved = true с непустым majorApproval.quote');
        }
      }
      if (isNonEmptyString(release.preparedAt)) {
        const expectedTag = isNonEmptyString(release.plannedRootVersion) ? `v${release.plannedRootVersion}` : null;
        if (!expectedTag || release.plannedTag !== expectedTag) {
          err(`release: после prepare (preparedAt задан) plannedTag должен быть "v"+plannedRootVersion (plannedRootVersion=${JSON.stringify(release.plannedRootVersion)}, plannedTag=${JSON.stringify(release.plannedTag)})`);
        }
      }
    }

    const rfGate = state.gates && state.gates.release_finalization;
    if (rfGate && typeof rfGate === 'object' && rfGate.status === 'pass') {
      if (!release || typeof release !== 'object') {
        err('gates.release_finalization.status = pass требует блок state.release');
      } else {
        for (const field of ['finalizedAt', 'plannedTag', 'manifestPath']) {
          if (!isNonEmptyString(release[field])) err(`gates.release_finalization.status = pass требует непустой release.${field}`);
        }
        if (isNonEmptyString(rfGate.tag) && isNonEmptyString(release.plannedTag) && rfGate.tag !== release.plannedTag) {
          err(`gates.release_finalization.tag (${rfGate.tag}) != release.plannedTag (${release.plannedTag})`);
        }
        if (isNonEmptyString(release.manifestPath) && isNonEmptyString(release.plannedRootVersion)
            && !release.manifestPath.endsWith(`v${release.plannedRootVersion}.json`)) {
          err(`release.manifestPath (${release.manifestPath}) должен заканчиваться на "v${release.plannedRootVersion}.json"`);
        }
      }
    }
  }

  // ── rounds: состав по ревизии ──
  if (state.rounds && typeof state.rounds === 'object' && SCHEMA_REVS.includes(rev)) {
    const expected = ROUNDS_BY_REV[rev];
    for (const name of Object.keys(state.rounds)) {
      if (expected.includes(name)) continue;
      if (rev === 2 && (name === 'round_c' || name === 'round_d')) {
        err(`rounds.${name}: при schema_rev 2 исполнимость задач и межзадачные стыки проверяет один раунд rounds.round_cd`);
      } else if (rev === 1 && name === 'round_cd') {
        err('rounds.round_cd требует schema_rev = 2 (план создан по шаблону до 1.18.0: раунды round_c и round_d)');
      }
    }
    if (rev === 2 && mode === 'subagent_required' && ['in_progress', 'closed'].includes(state.status)) {
      for (const name of expected) {
        if (!state.rounds[name] || typeof state.rounds[name] !== 'object') {
          err(`rounds.${name} отсутствует: status = ${state.status} требует выполненных раундов ${expected.join(', ')}`);
        }
      }
    }
  } else if (rev === 2 && mode === 'subagent_required' && ['in_progress', 'closed'].includes(state.status)) {
    err(`rounds отсутствует: status = ${state.status} требует выполненных раундов ${ROUNDS_BY_REV[2].join(', ')}`);
  }

  // ── rounds (для subagent_required) ──
  if (mode === 'subagent_required' && state.rounds && typeof state.rounds === 'object') {
    for (const [name, round] of Object.entries(state.rounds)) {
      if (round && typeof round === 'object') {
        validateEvidence(round.subagent_evidence, `rounds.${name}.subagent_evidence`, r);
        // Исполнение не стартует с пропущенным раундом критики плана.
        const ev = round.subagent_evidence;
        if (['in_progress', 'closed'].includes(state.status) && ev && typeof ev === 'object'
            && ev.required !== false && ev.status !== 'completed' && ev.fallback_approved_by_user !== true) {
          err(`rounds.${name}: status = ${state.status} требует subagent_evidence.status = "completed" (сейчас ${JSON.stringify(ev.status)}) — раунд критики плана не выполнен`);
        }
      }
    }
  }

  // ── Инварианты закрытого плана ──
  if (state.status === 'closed') {
    if (Array.isArray(agents)) {
      const notDone = agents.filter((a) => a && !['done', 'skipped'].includes(a.status)).map((a) => a.id);
      if (notDone.length > 0) err(`status = closed, но задачи не завершены: ${notDone.join(', ')}`);
    }
    if (gates && typeof gates === 'object') {
      if (!gates.verification || gates.verification.status !== 'pass') {
        err('status = closed требует gates.verification.status = "pass"');
      } else if (!isNonEmptyString(gates.verification.commit)) {
        err('status = closed требует непустой gates.verification.commit (И13)');
      }
      if (!gates.review || gates.review.status !== 'pass') {
        err('status = closed требует gates.review.status = "pass"');
      }
    }
    if (!state.metrics || !isNonEmptyString(state.metrics.completed_at)) {
      err('status = closed требует metrics.completed_at');
    }
  }

  return r;
}

function validateEvidence(ev, label, r) {
  if (ev === undefined || ev === null) return;
  if (typeof ev !== 'object') { r.errors.push(`${label}: должен быть объектом`); return; }
  if (ev.status !== undefined && !['pending', 'in_progress', 'completed', 'failed'].includes(ev.status)) {
    r.errors.push(`${label}.status = ${JSON.stringify(ev.status)} вне словаря pending|in_progress|completed|failed`);
  }
  if (ev.status === 'completed' && !isNonEmptyString(ev.summary)) {
    r.errors.push(`${label}: status = completed требует непустой summary`);
  }
  if (ev.fallback_approved_by_user === true && !APPROVAL_PHRASES.includes(ev.approval_quote)) {
    r.errors.push(`${label}: fallback требует approval_quote, дословно равного approved-фразе @subagent-gate`);
  }
}

/**
 * И11: статус в 00-checklist.md совпадает со state.json.status.
 * Ищет первую строку вида `**Статус:** <value>` / `**Status:** <value>`.
 */
export function validateChecklistSync(stateStatus, checklistContent) {
  const r = result();
  const m = /\*\*(?:Статус|Status):\*\*\s*([^\n]+)/.exec(checklistContent || '');
  if (!m) {
    r.warnings.push('И11: строка «**Статус:** ...» в 00-checklist.md не найдена');
    return r;
  }
  const normalize = (s) => String(s).trim().toLowerCase().replace(/[\s-]+/g, '_');
  const checklist = normalize(m[1]);
  const state = normalize(stateStatus);
  if (checklist !== state) {
    r.errors.push(`И11: статус в 00-checklist.md ("${m[1].trim()}") не совпадает со state.json.status ("${stateStatus}")`);
  }
  return r;
}

/**
 * Кросс-проверка: completed subagent_evidence в state.json должен подтверждаться
 * записями аудит-лога <plan>/.subagent-audit.jsonl (его ведёт hook subagent-audit).
 * Отсутствие файла — warning (планы, созданные до 1.6.0).
 */
/** Роли-контролёры: их evidence должно подтверждаться запуском именно этой роли. */
const CONTROLLER_ROLES = [
  ['test-strategist', /test[ -]strategist/],
  ['strict-plan-reviewer', /strict[ -]plan[ -]reviewer/],
  ['task-executability-and-coherence', /task[ -]executability/],
  ['task-reviewer', /task[ -]reviewer/],
  ['qa-engineer', /qa[ -]engineer/],
  ['critique-reviewer', /critique[ -]reviewer/],
];
/** Типы субагентов рантайма, которые не называют роль. */
const GENERIC_SUBAGENT_TYPES = new Set(['general-purpose', 'generalpurpose', 'explore', 'browseruse', 'browser-use', 'shell', 'bash', 'plan']);
const FAILED_RUN_STATUSES = new Set(['error', 'failed', 'aborted', 'cancelled', 'canceled', 'timeout']);
const ROUND_CONTROLLERS = { round_a: 'test-strategist', round_b: 'strict-plan-reviewer', round_cd: 'task-executability-and-coherence' };

/**
 * Роль запуска по записи журнала: { controller: <роль> } | { executor: <имя> } | null
 * (null — роль неизвестна: рантайм не передал промпт, а тип субагента общий).
 */
function roleOfRun(entry, startEntry) {
  const text = [entry.prompt_head, startEntry && startEntry.prompt_head].find((t) => typeof t === 'string' && t.trim()) || '';
  const type = String(entry.subagent_type || (startEntry && startEntry.subagent_type) || '').trim();
  const named = type && !GENERIC_SUBAGENT_TYPES.has(type.toLowerCase()) ? type.toLowerCase() : '';
  // «You are <Role>» (@subagent-gate) либо ссылка на файл роли `agents/<role>.md`.
  const youAre = /you are ([^.,\n]{2,80})/i.exec(text);
  const agentFile = /agents\/([a-z0-9][a-z0-9-]*)\.md/i.exec(text);
  const fromPrompt = (youAre ? youAre[1] : agentFile ? agentFile[1] : '').trim().toLowerCase();
  for (const candidate of [named, fromPrompt]) {
    if (!candidate) continue;
    const hit = CONTROLLER_ROLES.find(([, re]) => re.test(candidate));
    if (hit) return { controller: hit[0] };
  }
  if (named) return { executor: named };
  if (fromPrompt) return { executor: fromPrompt.replace(/\s+/g, '-') };
  return null;
}

/** Completed evidence плана: [{ where, controller: <роль> | null }]; null — исполнитель или гейт без роли. */
function completedEvidence(state) {
  const out = [];
  const visit = (ev, where, controller) => {
    if (!ev || ev.status !== 'completed' || ev.required === false) return;
    if (ev.fallback_approved_by_user === true) return; // ручной fallback с цитатой пользователя: субагент не запускался
    out.push({ where, controller });
  };
  for (const [name, round] of Object.entries(state.rounds || {})) visit(round && round.subagent_evidence, `rounds.${name}`, ROUND_CONTROLLERS[name] || null);
  for (const a of state.agents || []) {
    if (!a) continue;
    visit(a.execution_evidence, `agents[${a.id}].execution_evidence`, null);
    visit(a.task_review && a.task_review.subagent_evidence, `agents[${a.id}].task_review`, 'task-reviewer');
  }
  for (const [name, gate] of Object.entries(state.gates || {})) {
    visit(gate && gate.subagent_evidence, `gates.${name}`, { verification: 'qa-engineer', review: 'critique-reviewer' }[name] || null);
  }
  return out;
}

/**
 * Сверяет completed evidence в state.json с журналом запусков субагентов
 * (.subagent-audit.jsonl пишет хук subagent-audit, не агент).
 *
 * Каждой записи evidence нужен свой завершённый запуск. Для планов schema_rev 2:
 *   - журнала нет при completed evidence — ошибка;
 *   - запуск, завершившийся ошибкой, не считается;
 *   - запуск, роль которого известна, подтверждает evidence только этой роли: ревью не
 *     закрывается запуском исполнителя, запуск QA — не закрывает Task Review;
 *   - запуск без роли (рантайм не передал промпт) подходит любому evidence — тогда сверка
 *     по числу, о чём сообщает предупреждение.
 * Для планов без schema_rev (до 1.18.0) — прежняя сверка по числу остановок.
 *
 * Журнал лежит в папке плана и доступен агенту на запись: проверка ловит пропущенный
 * запуск контролёра, а не намеренную подделку журнала.
 */
export function validateEvidenceAgainstAudit(state, planDir) {
  const r = result();
  if (!state || state.version !== 'v3') return r;
  const strict = state.schema_rev === 2;
  const needs = completedEvidence(state);

  const auditPath = path.join(planDir, '.subagent-audit.jsonl');
  if (!fs.existsSync(auditPath)) {
    if (needs.length > 0) {
      const message = `.subagent-audit.jsonl отсутствует: ${needs.length} completed evidence (${needs.slice(0, 4).map((n) => n.where).join(', ')}${needs.length > 4 ? ', …' : ''}) не подтверждены журналом запусков`;
      if (strict) r.errors.push(`Evidence-аудит: ${message}. Журнал пишет хук subagent-audit при запуске субагента и хранится в git вместе с планом; его нет — значит, роли не запускались субагентами или журнал удалён`);
      else r.warnings.push(`${message} (план создан до 1.6.0?)`);
    }
    return r;
  }

  const starts = new Map();
  const stops = [];
  for (const line of fs.readFileSync(auditPath, 'utf8').split('\n')) {
    if (!line.trim()) continue;
    let entry;
    try { entry = JSON.parse(line); } catch { r.warnings.push('.subagent-audit.jsonl содержит невалидную JSONL-строку'); continue; }
    if (!entry || typeof entry !== 'object') continue;
    if (entry.event === 'subagentStart' && entry.subagent_id) starts.set(String(entry.subagent_id), entry);
    if (entry.event === 'subagentStop') stops.push(entry);
  }

  if (!strict) {
    if (needs.length > stops.length) {
      r.errors.push(`Evidence-аудит: в state.json ${needs.length} completed subagent_evidence, но аудит-лог зафиксировал только ${stops.length} завершённых субагентов (.subagent-audit.jsonl). Evidence без реального запуска субагента невалиден`);
    }
    return r;
  }

  // Запуски по ролям: контролёры — каждый в свой пул, исполнители — в общий, без роли — wild.
  const pool = { executor: 0, wild: 0 };
  let failedRuns = 0;
  for (const stop of stops) {
    if (FAILED_RUN_STATUSES.has(String(stop.status || '').toLowerCase())) { failedRuns += 1; continue; }
    const role = roleOfRun(stop, stop.subagent_id ? starts.get(String(stop.subagent_id)) : null);
    if (!role) pool.wild += 1;
    else if (role.controller) pool[role.controller] = (pool[role.controller] || 0) + 1;
    else pool.executor += 1;
  }

  // Потребности по тем же классам; дефицит класса покрывают только запуски без роли.
  const want = {};
  for (const need of needs) {
    const key = need.controller || 'executor';
    (want[key] = want[key] || []).push(need.where);
  }
  const available = { ...pool };
  const short = [];
  let coveredByCount = 0;
  for (const [key, wheres] of Object.entries(want)) {
    const own = Math.min(wheres.length, available[key] || 0);
    const fromWild = Math.min(wheres.length - own, available.wild);
    available.wild -= fromWild;
    coveredByCount += fromWild;
    const missing = wheres.length - own - fromWild;
    if (missing > 0) short.push({ key, missing, own: pool[key] || 0, wheres });
  }

  if (short.length > 0) {
    const have = Object.entries(pool).filter(([, n]) => n > 0).map(([k, n]) => `${k === 'wild' ? 'без роли' : k === 'executor' ? 'исполнители' : k}: ${n}`).join(', ') || 'нет';
    for (const s of short) {
      const who = s.key === 'executor' ? 'исполнителя задачи' : `роли ${s.key}`;
      r.errors.push(`Evidence-аудит: ${s.wheres.length} completed evidence ${who} (${s.wheres.slice(0, 4).join(', ')}${s.wheres.length > 4 ? ', …' : ''}), а подходящих завершённых запусков в .subagent-audit.jsonl не хватает на ${s.missing}. В журнале — ${have}${failedRuns ? `; завершились ошибкой и не считаются: ${failedRuns}` : ''}. Evidence без реального запуска этой роли невалиден`);
    }
  } else if (coveredByCount > 0) {
    r.warnings.push(`Evidence-аудит: у ${coveredByCount} из ${needs.length} completed evidence роль запуска по журналу не определяется (рантайм не передал промпт субагента) — они сверены только по числу запусков`);
  }
  return r;
}

/**
 * Полная проверка одного plan-каталога (state + checklist + audit).
 * @param {string} planDir
 * @param {{limits?: object}} [options] см. validateState
 */
export function validatePlanDir(planDir, options = {}) {
  const r = result();
  const statePath = path.join(planDir, 'state.json');
  if (!fs.existsSync(statePath)) {
    r.errors.push(`state.json не найден: ${statePath}`);
    return r;
  }
  let state;
  try {
    state = JSON.parse(fs.readFileSync(statePath, 'utf8'));
  } catch (e) {
    r.errors.push(`state.json: невалидный JSON — ${e.message}`);
    return r;
  }

  merge(r, validateState(state, options));

  const checklistPath = path.join(planDir, '00-checklist.md');
  if (fs.existsSync(checklistPath) && state && state.version === 'v3') {
    merge(r, validateChecklistSync(state.status, fs.readFileSync(checklistPath, 'utf8')));
  }

  merge(r, validateEvidenceAgainstAudit(state, planDir));
  return r;
}

function merge(into, from) {
  into.errors.push(...from.errors);
  into.warnings.push(...from.warnings);
}
