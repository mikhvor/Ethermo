#!/usr/bin/env node
/**
 * mc-plan.mjs — переходы состояния плана Workflow v3 одной атомарной командой.
 *
 * Делает видимым рассинхрон state.json ↔ 00-checklist.md ↔ log.md и битый JSON от
 * ручных `jq … > tmp && mv`: команда либо проводит переход целиком (state.json,
 * строки статуса, запись в log.md), либо выходит с кодом ≠ 0, ничего не записав.
 * Переход проверяется той же библиотекой, что и хук validate-plan-artifacts
 * (hooks/lib/state-checks.mjs).
 *
 * Скрипт не принимает решений за агента: вердикт, summary и evidence приходят
 * аргументами; субагентов он не запускает. Код фреймворка: не дорабатывай в
 * планах, дефекты — через framework-feedback.
 *
 * Использование:
 *   node scripts/mc-plan.mjs <команда> <plan> [аргументы]
 *   <plan> — id плана или путь к его каталогу.
 *
 *   round          <plan> <a|b|cd> --summary-file <f> | --summary <text>      (план в draft)
 *   flag           <plan> <has_e2e|is_behavioral|has_docker_runtime_gate|bumps_version> <true|false>
 *   task-budget    <plan> --max-tasks <N> --reason <text> --source <proposal path | решение пользователя>
 *                  (бюджет задач среза из handoff proposal; только в draft, не выше limits.max_task_budget)
 *   start-plan     <plan>
 *   task-start     <plan> <task-id>
 *   task-evidence  <plan> <task-id> --summary-file <f> | --summary <text>
 *   task-review    <plan> <task-id> --verdict pass|needs_fix|blocked
 *                  [--blockers N] [--highs N] --summary-file <f> | --summary <text>
 *   verify-task    <plan> <task-id> [--commit <sha>] [--dry-run]
 *                  (по умолчанию — все коммиты задачи: от base_commit, записанного task-start, до HEAD)
 *   task-complete  <plan> <task-id> [--commit <sha>]
 *                  (по умолчанию — те же коммиты задачи; --commit обязателен, если base_commit нет)
 *   gate           <plan> <verification|review|docker_runtime|spec_merge|proposal_archive>
 *                  --status <status> [--commit <sha>] [--confidence N]
 *                  --summary-file <f> | --summary <text>
 *                  (summary обязателен для любого статуса, кроме pending; PASS гейтов
 *                  verification|review|spec_merge — с --confidence ≥ 7; PASS verification|review —
 *                  только при плане in_progress и завершённых задачах; PASS spec_merge — после close)
 *   fix-cycle      <plan> --source <per_agent|task_review|verification|review|spec_merge|release_finalization>
 *                  --task <NN-agent>[=<assignee>] [--task …] [--chain] [--product-change]
 *                  [--user-quote <дословное подтверждение пользователя>]  — обязателен для цикла
 *                  сверх limits.max_fix_cycles
 *                  (task-файлы C<N>-NN-<agent>.md должны уже лежать в каталоге плана)
 *   close          <plan>
 *   pause          <plan> --reason <text>
 *   resume         <plan>
 *   abort          <plan> --reason <text> --user-quote <дословное подтверждение пользователя>
 *   status         <plan>
 *
 *   --git-commit   после перехода сделать `plan:`-коммит только файлов плана.
 *
 * Exit codes: 0 — переход выполнен; 1 — переход отклонён (ничего не записано) или
 * проверки verify-task упали (результат записан); 2 — ошибка вызова.
 *
 * Dependency-free (node:* only).
 */

import fs from 'node:fs';
import path from 'node:path';
import { spawnSync } from 'node:child_process';
import { fileURLToPath, pathToFileURL } from 'node:url';

const HERE = path.dirname(fileURLToPath(import.meta.url));
const GATES = ['verification', 'review', 'docker_runtime', 'spec_merge', 'proposal_archive'];
const VERDICTS = ['pass', 'needs_fix', 'blocked'];
// Гейты-вердикты: PASS несёт уверенность не ниже порога (confidence-protocol).
const CONFIDENCE_GATES = ['verification', 'review', 'spec_merge'];
const PASS_CONFIDENCE = 7;
const FLAGS = ['has_e2e', 'is_behavioral', 'has_docker_runtime_gate', 'bumps_version'];
const FIX_SOURCES = ['per_agent', 'task_review', 'verification', 'review', 'spec_merge', 'release_finalization'];
// Гейты после close: их FAIL возвращает закрытый план в in_progress.
const REOPEN_SOURCES = ['spec_merge', 'release_finalization'];
const ROUND_ROLES = {
  round_a: 'test-strategist',
  round_b: 'strict-plan-reviewer',
  round_cd: 'task-executability-and-coherence',
  round_c: 'per-agent-simulation', // планы до 1.18.0
  round_d: 'cross-task-coherence',
};
const DEFAULT_VERIFICATION = {
  commands: {},
  profiles: { docs_only: { paths: ['docs/**', '**/*.md'], exclude: [] } },
  test_globs: ['**/*.test.*', '**/*.spec.*', '**/__tests__/**', 'e2e/**', 'tests/**', 'test/**'],
  reader_test_command: null,
};

function usage(message) {
  if (message) console.error(`mc-plan: ${message}`);
  console.error('Использование: node scripts/mc-plan.mjs <round|flag|task-budget|start-plan|task-start|task-evidence|task-review|verify-task|task-complete|gate|fix-cycle|close|pause|resume|abort|status> <plan> [аргументы] — см. заголовок файла.');
  process.exit(2);
}
function reject(lines) {
  console.error(`mc-plan: переход отклонён, ничего не записано:\n${[].concat(lines).map((l) => `  - ${l}`).join('\n')}`);
  process.exit(1);
}

// ---------- аргументы ----------
const argv = process.argv.slice(2);
const positional = [];
const opts = {};
for (let i = 0; i < argv.length; i += 1) {
  const a = argv[i];
  if (!a.startsWith('--')) { positional.push(a); continue; }
  const key = a.slice(2);
  if (['git-commit', 'dry-run', 'chain', 'product-change'].includes(key)) { opts[key] = true; continue; }
  if (i + 1 >= argv.length) usage(`у --${key} нет значения`);
  if (key === 'task') (opts.task = opts.task || []).push(argv[++i]); // повторяемый
  else opts[key] = argv[++i];
}
const [command, planArg, target, value] = positional;
if (!command || !planArg) usage();

// ---------- окружение ----------
const git = (args, cwd) => spawnSync('git', args, { cwd, encoding: 'utf8' });
const top = git(['rev-parse', '--show-toplevel'], process.cwd());
const ROOT = top.status === 0 && top.stdout.trim() ? top.stdout.trim() : process.cwd();

const installedHooksPath = '.mission-control/hooks';
const hooksDir = path.join(ROOT, installedHooksPath.startsWith('{') ? '.cursor/hooks' : installedHooksPath);
const hooksConfigPath = path.join(hooksDir, 'hooks-config.json');
// Без конфига неизвестны каталог планов и команды проверки. Значения по умолчанию
// означали бы «проверки не настроены» там, где они настроены, — verify-task проходил бы пустым.
let hooksConfig;
try {
  hooksConfig = JSON.parse(fs.readFileSync(hooksConfigPath, 'utf8'));
  if (!hooksConfig || typeof hooksConfig !== 'object' || Array.isArray(hooksConfig)) throw new Error('ожидался JSON-объект');
} catch (e) {
  usage(`конфиг хуков не прочитан (${path.relative(ROOT, hooksConfigPath)}: ${e.code || e.message}). Восстанови файл: node <mission-control>/scripts/install.mjs --target . --upgrade`);
}
const planRoot = String(hooksConfig.agentPlanPath || 'agent-plans');

// Та же библиотека, что у хука. При тестировании доступен и исходник фреймворка.
let checks = null;
for (const candidate of [
  path.join(hooksDir, 'lib', 'state-checks.mjs'),
  path.join(HERE, '..', 'hooks', 'scripts', 'lib', 'state-checks.mjs'),
]) {
  if (fs.existsSync(candidate)) { checks = await import(pathToFileURL(candidate).href); break; }
}
if (!checks) usage(`не найден ${path.relative(ROOT, path.join(hooksDir, 'lib', 'state-checks.mjs'))} — переход нечем проверить`);
const resolvedLimits = checks.resolveLimits(hooksConfig.limits);
if (resolvedLimits.errors.length) usage(resolvedLimits.errors.join('; '));
const LIMITS = resolvedLimits.limits;

const planDir = fs.existsSync(path.join(planArg, 'state.json')) ? path.resolve(planArg) : path.join(ROOT, planRoot, planArg);
const statePath = path.join(planDir, 'state.json');
if (!fs.existsSync(statePath)) usage(`state.json не найден: ${statePath}`);
let state;
try { state = JSON.parse(fs.readFileSync(statePath, 'utf8')); } catch (e) { reject(`state.json: невалидный JSON — ${e.message}`); }

const now = new Date();
const iso = now.toISOString().replace(/\.\d{3}Z$/, 'Z');
const stamp = `[${iso.slice(0, 10)} ${iso.slice(11, 16)}]`;

function summaryArg(required) {
  let text = null;
  if (opts['summary-file']) {
    try { text = fs.readFileSync(opts['summary-file'], 'utf8').trim(); } catch (e) { usage(`--summary-file: ${e.message}`); }
  } else if (typeof opts.summary === 'string') {
    text = opts.summary.trim();
  }
  if (required && !text) usage('нужен непустой --summary или --summary-file');
  return text || null;
}
function intArg(name, fallback) {
  if (opts[name] === undefined) return fallback;
  const n = Number(opts[name]);
  if (!Number.isInteger(n) || n < 0) usage(`--${name} должен быть неотрицательным целым`);
  return n;
}
function findTask(st) {
  if (!target) usage(`команде ${command} нужен <task-id>`);
  const task = (st.agents || []).find((a) => a && a.id === target);
  if (!task) reject(`задача "${target}" не найдена в agents[] (есть: ${(st.agents || []).map((a) => a.id).join(', ') || '—'})`);
  return task;
}

// ---------- файлы плана ----------
const checklistPath = path.join(planDir, '00-checklist.md');
const overviewPath = path.join(planDir, '00-overview.md');
const logPath = path.join(planDir, 'log.md');
const read = (p) => (fs.existsSync(p) ? fs.readFileSync(p, 'utf8') : null);

const STATUS_LINE = /(\*\*(?:Статус|Status):\*\*[ \t]*)([^\n]*)/;
const setStatusLine = (text, value) => (text && STATUS_LINE.test(text) ? text.replace(STATUS_LINE, (_, head) => head + value) : text);

/** Дописывает строку в конец секции `## Entries` (не в Lessons Learned). */
function appendLog(text, line) {
  if (text === null) return `# Лог плана\n\n## Entries\n\n${line}\n`;
  const start = text.search(/^## Entries[ \t]*$/m);
  if (start < 0) return `${text.replace(/\s*$/, '')}\n${line}\n`;
  const rest = text.slice(start + 1);
  const next = rest.search(/^## /m);
  const end = next < 0 ? text.length : start + 1 + next;
  return `${text.slice(0, end).replace(/\s*$/, '')}\n${line}\n${next < 0 ? '' : `\n${text.slice(end)}`}`;
}

/** Проверяет новый state и записывает все файлы; при ошибке не пишет ничего. */
function commit(next, logText, { statusChanged = false, exitCode = 0 } = {}) {
  next.updated = iso;
  let checklist = read(checklistPath);
  let overview = read(overviewPath);
  if (statusChanged) {
    checklist = setStatusLine(checklist, next.status);
    overview = setStatusLine(overview, String(next.status).toUpperCase());
  }
  const errors = [...checks.validateState(next, { limits: hooksConfig.limits }).errors];
  if (checklist !== null && next.version === 'v3') errors.push(...checks.validateChecklistSync(next.status, checklist).errors);
  errors.push(...checks.validateEvidenceAgainstAudit(next, planDir).errors);
  if (errors.length > 0) reject(errors);

  const writes = [[statePath, `${JSON.stringify(next, null, 2)}\n`], [logPath, appendLog(read(logPath), `${stamp} mc-plan: ${logText}`)]];
  if (statusChanged && checklist !== null) writes.push([checklistPath, checklist]);
  if (statusChanged && overview !== null) writes.push([overviewPath, overview]);
  for (const [file, content] of writes) fs.writeFileSync(`${file}.mc-plan.tmp`, content);
  for (const [file] of writes) fs.renameSync(`${file}.mc-plan.tmp`, file);
  console.log(`mc-plan: ${logText}`);

  if (opts['git-commit']) {
    const files = writes.map(([file]) => path.relative(ROOT, file));
    const add = git(['add', '--', ...files], ROOT);
    const made = add.status === 0 ? git(['commit', '-m', `plan: ${logText}`, '--only', '--', ...files], ROOT) : add;
    if (made.status !== 0) {
      console.error(`mc-plan: переход записан, но git commit не выполнен:\n${(made.stderr || made.stdout || '').trim()}`);
      process.exit(1);
    }
    console.log(`mc-plan: commit ${git(['rev-parse', '--short', 'HEAD'], ROOT).stdout.trim()}`);
  }
  process.exit(exitCode);
}

// ---------- профили верификации ----------
/** Glob → RegExp: `**` — любая глубина, `*` и `?` — в пределах сегмента пути. */
function globToRegExp(glob) {
  let re = '';
  for (let i = 0; i < glob.length; i += 1) {
    const c = glob[i];
    if (c === '*' && glob[i + 1] === '*') {
      i += 1;
      if (glob[i + 1] === '/') { i += 1; re += '(?:.*/)?'; } else re += '.*';
    } else if (c === '*') re += '[^/]*';
    else if (c === '?') re += '[^/]';
    else re += c.replace(/[.+^$()|[\]\\{}]/g, '\\$&');
  }
  return new RegExp(`^${re}$`);
}
const matchAny = (file, globs) => (globs || []).some((g) => globToRegExp(g).test(file));
const configured = (cmd) => typeof cmd === 'string' && cmd.trim() !== '' && !/^echo "N\/A/.test(cmd.trim());

function runCheck(name, cmd) {
  const options = { cwd: ROOT, stdio: 'inherit' };
  console.log(`\n── ${name}: ${Array.isArray(cmd) ? cmd.join(' ') : cmd}`);
  const r = Array.isArray(cmd)
    ? spawnSync(cmd[0], cmd.slice(1), options)
    : spawnSync(cmd, { ...options, shell: true });
  return { name, exit: r.status ?? 1 };
}

// Исполнитель коммитит задачу сам и может сделать несколько коммитов, а между ними лежат
// `plan:`-коммиты Plan Executor. Поэтому задача — это диапазон base_commit..HEAD без каталога планов.
const outsidePlans = ['--', '.', `:(exclude)${planRoot}`];
const lines = (r) => r.stdout.split('\n').map((l) => l.trim()).filter(Boolean);

/** Коммиты задачи вне каталога планов после `from` (по порядку); null — диапазон не читается. */
function taskCommits(from) {
  const r = git(['rev-list', '--reverse', `${from}..HEAD`, ...outsidePlans], ROOT);
  return r.status === 0 ? lines(r) : null;
}
/** Незакоммиченные изменения вне каталога планов (включая неотслеживаемые файлы). */
const dirtyFiles = () => lines(git(['status', '--porcelain', ...outsidePlans], ROOT));

/** Что проверять: диапазон задачи или один коммит (--commit либо план, начатый до base_commit). */
function taskDiff(task) {
  if (opts.commit || !task.base_commit) {
    const sha = opts.commit || 'HEAD';
    const shown = git(['show', '--name-only', '--format=', sha], ROOT);
    if (shown.status !== 0) reject(`не удалось прочитать diff коммита ${sha}: ${shown.stderr.trim()}`);
    const files = lines(shown);
    if (files.length === 0) reject(`коммит ${sha} не меняет файлов — нечего проверять`);
    return { files, range: null, label: `коммит ${sha}` };
  }
  const base = task.base_commit;
  if (git(['merge-base', '--is-ancestor', base, 'HEAD'], ROOT).status !== 0) {
    reject(`base_commit задачи ${task.id} (${String(base).slice(0, 8)}) — не предок HEAD: история переписана. Укажи коммит явно: --commit <sha>`);
  }
  const commits = taskCommits(base) || [];
  const files = lines(git(['diff', '--name-only', `${base}..HEAD`, ...outsidePlans], ROOT));
  if (files.length === 0) {
    reject(`после task-start (${base.slice(0, 8)}) нет коммитов с изменениями вне ${planRoot}/ — исполнитель не закоммитил работу. Верни ему задачу или укажи коммит явно: --commit <sha>`);
  }
  const head = git(['rev-parse', 'HEAD'], ROOT).stdout.trim();
  return { files, range: `${base}..${head}`, label: `${base.slice(0, 8)}..${head.slice(0, 8)}, коммитов задачи: ${commits.length}` };
}

function verifyTask(next) {
  const task = findTask(next);
  const v = { ...DEFAULT_VERIFICATION, ...(hooksConfig.verification || {}) };
  const docs = { ...DEFAULT_VERIFICATION.profiles.docs_only, ...(v.profiles?.docs_only || {}) };
  const { files, range, label } = taskDiff(task);
  const dirtyBefore = dirtyFiles();

  const isDoc = (f) => f.startsWith(`${planRoot}/`) || (matchAny(f, docs.paths) && !matchAny(f, docs.exclude));
  const nonDocs = files.filter((f) => !isDoc(f));
  const profile = nonDocs.length === 0 ? 'docs-only' : 'package-local';
  const reason = profile === 'docs-only'
    ? `все ${files.length} изменённых файлов — документация (${files.slice(0, 5).join(', ')}${files.length > 5 ? ', …' : ''})`
    : `изменён код: ${nonDocs.slice(0, 5).join(', ')}${nonDocs.length > 5 ? ', …' : ''}`;

  const cmds = v.commands || {};
  const plan = []; // [name, command]
  const deferred = [];
  const notConfigured = [];
  const want = (name, runNow) => {
    if (!configured(cmds[name])) notConfigured.push(name);
    else if (runNow) plan.push([name, cmds[name]]);
    else deferred.push(name);
  };
  let readers = [];
  if (profile === 'docs-only') {
    want('lint', true);
    const hook = path.join(hooksDir, 'validate-plan-artifacts.mjs');
    if (fs.existsSync(hook)) plan.push(['plan-artifacts', [process.execPath, hook, '--check', planDir]]);
    // Документ может быть входом теста (runbook с SQL, который парсит интеграционный тест):
    // без поиска читателей docs-only пропускает такую регрессию.
    const tests = git(['ls-files'], ROOT).stdout.split('\n').filter((f) => f && matchAny(f, v.test_globs) && !files.includes(f));
    for (const t of tests) {
      let text = '';
      try { if (fs.statSync(path.join(ROOT, t)).size <= 1024 * 1024) text = fs.readFileSync(path.join(ROOT, t), 'utf8'); } catch { continue; }
      const hit = files.find((f) => text.includes(f) || text.includes(path.basename(f)));
      if (hit) readers.push({ test: t, reads: hit });
    }
    if (readers.length > 0) {
      if (configured(v.reader_test_command)) {
        plan.push(['reader-tests', v.reader_test_command.replace('{files}', readers.map((r) => JSON.stringify(r.test)).join(' '))]);
        want('test_unit', false);
      } else {
        want('test_unit', true); // таргетной команды нет — строже: весь набор
      }
    } else {
      want('test_unit', false);
    }
    want('typecheck', false);
    want('build', false);
  } else {
    for (const name of ['typecheck', 'lint', 'test_unit', 'build']) want(name, true);
  }

  console.log(`scope: ${label}\nfiles:\n${files.slice(0, 100).map((f) => `  ${f}`).join('\n')}${files.length > 100 ? `\n  … ещё ${files.length - 100}` : ''}`);
  if (dirtyBefore.length) console.log(`uncommitted (проверки пойдут по рабочему дереву, а не по коммитам):\n${dirtyBefore.map((l) => `  ${l}`).join('\n')}`);
  console.log(`profile: ${profile}\nreason: ${reason}`);
  if (profile === 'docs-only') {
    console.log(readers.length ? `readers:\n${readers.map((r) => `  - ${r.test} читает ${r.reads}`).join('\n')}` : 'readers: тестов, читающих изменённые файлы, не найдено');
  }
  console.log(`run: ${plan.map(([n]) => n).join(', ') || '—'}`);
  console.log(`deferred to Verification Gate: ${deferred.join(', ') || '—'}`);
  if (notConfigured.length) console.log(`not configured (N/A): ${notConfigured.join(', ')}`);
  if (opts['dry-run']) process.exit(0);

  const results = [];
  for (const [name, cmd] of plan) {
    const r = runCheck(name, cmd);
    results.push(r);
    if (r.exit !== 0) break; // fail-fast
  }
  const failed = results.find((r) => r.exit !== 0);
  const produced = dirtyFiles().filter((l) => !dirtyBefore.includes(l));
  if (produced.length) console.log(`\nпроверки изменили рабочее дерево — закоммить отдельным коммитом до task-complete:\n${produced.map((l) => `  ${l}`).join('\n')}`);
  task.verification = {
    ...(task.verification || {}),
    status: failed ? 'fail' : 'pass',
    date: iso,
    commit_range: range,
    profile,
    checks: [...results.map((r) => `${r.name}: exit ${r.exit}`), ...notConfigured.map((n) => `${n}: N/A (not configured)`)],
    deferred,
    failed_check: failed ? failed.name : null,
    error: failed ? `${failed.name} exit ${failed.exit}` : null,
  };
  console.log(`\nverify-task ${task.id}: ${failed ? `FAIL (${failed.name} exit ${failed.exit})` : 'PASS'} — ${results.map((r) => `${r.name} exit ${r.exit}`).join(', ') || 'нет настроенных проверок'}`);
  commit(next, `verify-task ${task.id}: ${failed ? 'fail' : 'pass'} (${profile}; ${results.map((r) => `${r.name} ${r.exit}`).join(', ') || 'no checks'}${deferred.length ? `; deferred: ${deferred.join(', ')}` : ''})`, { exitCode: failed ? 1 : 0 });
}

// ---------- команды ----------
const next = structuredClone(state);
next.metrics = next.metrics && typeof next.metrics === 'object' ? next.metrics : {};

switch (command) {
  case 'status': {
    console.log(`${state.plan}: ${state.status}`);
    for (const a of state.agents || []) {
      console.log(`  ${a.id}: ${a.status} (review: ${a.task_review?.verdict ?? '—'}, verification: ${a.verification?.status ?? '—'})`);
    }
    console.log(`  gates: ${Object.entries(state.gates || {}).map(([k, g]) => `${k}=${g?.status ?? '—'}`).join(', ')}`);
    const baseTasks = (state.agents || []).filter((a) => a && !/^C[0-9]+-/.test(String(a.id))).length;
    const budget = state.task_budget?.max_tasks;
    console.log(`  tasks: ${baseTasks}/${budget ?? LIMITS.maxTasksPerPlan}${budget ? ` (task budget среза; по умолчанию ${LIMITS.maxTasksPerPlan}, потолок ${LIMITS.maxTaskBudget})` : ` (limits.max_tasks_per_plan; потолок бюджета среза ${LIMITS.maxTaskBudget})`}`);
    console.log(`  fix cycles: ${state.metrics?.fix_cycle_count ?? 0}/${LIMITS.maxFixCycles}`);
    process.exit(0);
    break;
  }
  case 'round': {
    const key = `round_${String(target || '').toLowerCase()}`;
    if (!ROUND_ROLES[key]) usage('round: имя раунда — a|b|cd (для плана до 1.18.0 — a|b|c|d)');
    if (state.status !== 'draft') reject(`round: раунды критики относятся к плану в статусе draft, сейчас "${state.status}"`);
    const summary = summaryArg(true);
    next.rounds = next.rounds && typeof next.rounds === 'object' ? next.rounds : {};
    next.rounds[key] = {
      ...(next.rounds[key] || {}),
      subagent_evidence: { required: true, mode: 'subagent', role: ROUND_ROLES[key], readonly: true, ...(next.rounds[key]?.subagent_evidence || {}), status: 'completed', summary },
    };
    commit(next, `round ${String(target).toUpperCase()} completed`);
    break;
  }
  case 'flag': {
    if (!FLAGS.includes(target) || !['true', 'false'].includes(value)) usage(`flag: <${FLAGS.join('|')}> <true|false>`);
    if (state.status !== 'draft') reject(`flag: флаги — решения этапа планирования, план уже в статусе "${state.status}"`);
    next.flags = { ...(next.flags || {}), [target]: value === 'true' };
    commit(next, `flag ${target} = ${value}`);
    break;
  }
  case 'task-budget': {
    const maxTasks = intArg('max-tasks');
    if (maxTasks === undefined || !opts.reason || !opts.source) {
      usage('task-budget: нужны --max-tasks <N>, --reason <почему срезу нужно больше задач> и --source <путь к proposal с Task budget в handoff | дословное решение пользователя>');
    }
    if (state.status !== 'draft') reject(`task-budget: бюджет задач — решение этапа планирования, план уже в статусе "${state.status}"`);
    next.task_budget = { max_tasks: maxTasks, reason: String(opts.reason).trim(), source: String(opts.source).trim(), set_at: iso };
    commit(next, `task budget = ${maxTasks} (${next.task_budget.reason}; источник: ${next.task_budget.source})`);
    break;
  }
  case 'start-plan': {
    if (state.status !== 'draft') reject(`start-plan: статус плана "${state.status}", ожидался "draft"`);
    next.status = 'in_progress';
    if (!next.metrics.started_at) next.metrics.started_at = iso;
    commit(next, `start execution ${state.plan}`, { statusChanged: true });
    break;
  }
  case 'task-start': {
    const task = findTask(next);
    if (state.status !== 'in_progress') reject(`task-start: план в статусе "${state.status}", сначала start-plan`);
    if (!['pending', 'blocked'].includes(task.status)) reject(`task-start: задача ${task.id} в статусе "${task.status}", ожидался pending|blocked`);
    const waiting = (task.depends_on || []).filter((dep) => !['done', 'skipped'].includes((next.agents.find((a) => a.id === dep) || {}).status));
    if (waiting.length) reject(`task-start: не завершены зависимости ${task.id}: ${waiting.join(', ')}`);
    task.status = 'in_progress';
    task.updated = iso;
    const base = git(['rev-parse', '--verify', '--quiet', 'HEAD^{commit}'], ROOT);
    if (base.status === 0) task.base_commit = base.stdout.trim(); // начало диапазона коммитов задачи
    commit(next, `task-start ${task.id}`);
    break;
  }
  case 'task-evidence': {
    const task = findTask(next);
    if (task.status !== 'in_progress') reject(`task-evidence: задача ${task.id} в статусе "${task.status}", ожидался in_progress — ответ исполнителя записывается у задачи, которая сейчас в работе`);
    task.execution_evidence = { required: true, mode: 'subagent', ...(task.execution_evidence || {}), status: 'completed', summary: summaryArg(true) };
    task.updated = iso;
    commit(next, `task-evidence ${task.id}: completed`);
    break;
  }
  case 'task-review': {
    const task = findTask(next);
    if (!VERDICTS.includes(opts.verdict)) usage(`--verdict должен быть ${VERDICTS.join('|')}`);
    if (task.status !== 'in_progress') reject(`task-review: задача ${task.id} в статусе "${task.status}", ожидался in_progress`);
    const summary = summaryArg(true);
    // Ревьюить нечего, пока исполнитель не вернул ответ; `blocked` допустим — им как раз и отмечают отсутствие evidence.
    const ev = task.execution_evidence;
    if (opts.verdict !== 'blocked' && ev?.required !== false && (ev?.status !== 'completed' || !String(ev?.summary || '').trim())) {
      reject(`task-review: у задачи ${task.id} нет ответа исполнителя (execution_evidence.status = ${JSON.stringify(ev?.status ?? null)}) — сначала task-evidence`);
    }
    const tr = { required: true, attempts: 0, max_attempts: 3, ...(task.task_review || {}) };
    tr.attempts = (Number.isInteger(tr.attempts) ? tr.attempts : 0) + 1;
    tr.verdict = opts.verdict;
    tr.open_blocker_count = intArg('blockers', 0);
    tr.open_high_count = intArg('highs', 0);
    if (tr.verdict === 'pass' && (tr.open_blocker_count > 0 || tr.open_high_count > 0)) reject('task-review: verdict pass несовместим с открытыми BLOCKER/HIGH');
    tr.summary = summary;
    tr.date = iso;
    tr.subagent_evidence = { required: true, mode: 'subagent', role: 'task-reviewer', readonly: true, ...(tr.subagent_evidence || {}), status: 'completed', summary };
    task.task_review = tr;
    task.updated = iso;
    const note = tr.verdict !== 'pass' && tr.attempts >= tr.max_attempts ? ` — лимит попыток исчерпан (${tr.attempts}/${tr.max_attempts}): fix cycle или human decision` : '';
    commit(next, `task-review ${task.id}: ${tr.verdict} (attempt ${tr.attempts}, blockers ${tr.open_blocker_count}, highs ${tr.open_high_count})${note}`);
    break;
  }
  case 'verify-task':
    verifyTask(next);
    break;
  case 'task-complete': {
    const task = findTask(next);
    if (!opts.commit && !task.base_commit) usage('task-complete: нужен --commit <sha> — hash коммита задачи (у задачи нет base_commit)');
    if (task.status !== 'in_progress') reject(`task-complete: задача ${task.id} в статусе "${task.status}", ожидался in_progress`);
    let shas;
    if (opts.commit) {
      const resolved = git(['rev-parse', '--verify', '--quiet', `${opts.commit}^{commit}`], ROOT);
      if (resolved.status !== 0) reject(`task-complete: коммит "${opts.commit}" не найден в репозитории`);
      shas = [resolved.stdout.trim()];
    } else {
      shas = taskCommits(task.base_commit) || [];
      if (shas.length === 0) reject(`task-complete: после task-start нет коммитов задачи ${task.id} вне ${planRoot}/ — исполнитель не закоммитил работу`);
    }
    const verifiedHead = String(task.verification?.commit_range || '').split('..')[1];
    if (verifiedHead) {
      const later = taskCommits(verifiedHead) || [];
      if (later.length) reject(`task-complete: после verify-task появились коммиты (${later.map((c) => c.slice(0, 8)).join(', ')}) — повтори verify-task`);
    }
    task.status = 'done';
    task.commits = [...new Set([...(Array.isArray(task.commits) ? task.commits : []), ...shas])];
    task.updated = iso;
    commit(next, `task-complete ${task.id} (${shas.map((c) => c.slice(0, 8)).join(', ')})`);
    break;
  }
  case 'gate': {
    if (!GATES.includes(target)) usage(`gate: имя гейта — ${GATES.join('|')}`);
    if (!checks.GATE_STATUSES.includes(opts.status)) usage(`gate: --status — ${checks.GATE_STATUSES.join('|')}`);
    next.gates = next.gates && typeof next.gates === 'object' ? next.gates : {};
    const gate = { ...(next.gates[target] || {}), status: opts.status, date: iso };
    // Evidence > Claims: вердикт без summary — утверждение без содержания; только `pending` (сброс) его не требует.
    const summary = summaryArg(opts.status !== 'pending');
    if (opts.confidence !== undefined) {
      gate.confidence = intArg('confidence');
      if (gate.confidence < 1 || gate.confidence > 10) usage('--confidence — целое от 1 до 10');
    }
    if (opts.status === 'pass') {
      if (CONFIDENCE_GATES.includes(target) && !(gate.confidence >= PASS_CONFIDENCE)) {
        reject(`gate ${target}: PASS требует --confidence не ниже ${PASS_CONFIDENCE} (сейчас ${opts.confidence === undefined ? 'не указана' : gate.confidence}); при меньшей уверенности вердикт — incomplete`);
      }
      if (['verification', 'review'].includes(target)) {
        if (state.status !== 'in_progress') reject(`gate ${target}: PASS ставится плану в статусе in_progress, сейчас "${state.status}"`);
        const open = (next.agents || []).filter((a) => a && !['done', 'skipped'].includes(a.status));
        if (open.length) reject(`gate ${target}: PASS невозможен, пока не завершены задачи: ${open.map((a) => `${a.id} (${a.status})`).join(', ')}`);
      }
      if (target === 'spec_merge' && state.status !== 'closed') reject(`gate spec_merge: Spec Merge Gate выполняется после закрытия плана, сейчас статус "${state.status}"`);
    }
    if (target === 'verification') {
      if (opts.status === 'pass') {
        const head = git(['rev-parse', opts.commit || 'HEAD'], ROOT);
        if (head.status !== 0) reject(`gate verification: коммит "${opts.commit || 'HEAD'}" не найден`);
        gate.commit = head.stdout.trim(); // И13: close сверяется с этим коммитом
      }
      next.metrics.verification_attempts = (next.metrics.verification_attempts || 0) + 1;
    }
    if (target === 'review') {
      if (opts.status === 'pass' && next.gates.verification?.status !== 'pass') reject('gate review: Review Gate PASS возможен только после Verification Gate PASS');
      next.metrics.review_attempts = (next.metrics.review_attempts || 0) + 1;
    }
    if (summary && ['verification', 'review'].includes(target)) {
      gate.subagent_evidence = { required: true, mode: 'subagent', readonly: true, ...(gate.subagent_evidence || {}), status: 'completed', summary };
    } else if (summary) {
      gate.notes = summary;
    }
    next.gates[target] = gate;
    commit(next, `${target} gate ${opts.status}${gate.commit ? ` (${gate.commit.slice(0, 8)})` : ''}`);
    break;
  }
  case 'fix-cycle': {
    if (!FIX_SOURCES.includes(opts.source)) usage(`fix-cycle: --source — ${FIX_SOURCES.join('|')}`);
    const specs = opts.task || [];
    if (specs.length === 0) usage('fix-cycle: нужен хотя бы один --task <NN-agent>[=<assignee>]');
    const reopen = REOPEN_SOURCES.includes(opts.source);
    if (state.status !== (reopen ? 'closed' : 'in_progress')) {
      reject(`fix-cycle (source ${opts.source}): статус плана "${state.status}", ожидался "${reopen ? 'closed' : 'in_progress'}"`);
    }
    if (opts.source === 'spec_merge' && (state.gates?.spec_merge?.status ?? 'not_applicable') === 'not_applicable') {
      reject('fix-cycle (source spec_merge): gates.spec_merge = not_applicable — у non-behavioral плана Spec Merge Gate нет');
    }
    const n = (Number.isInteger(next.metrics.fix_cycle_count) ? next.metrics.fix_cycle_count : 0) + 1;
    const cycle = `C${n}`;
    // Finite > Unbounded: цикл сверх лимита — решение пользователя, а не Orchestrator.
    if (n > LIMITS.maxFixCycles) {
      const quote = typeof opts['user-quote'] === 'string' ? opts['user-quote'].trim() : '';
      if (!quote) {
        reject(`fix-cycle: это был бы цикл ${cycle}, а лимит — ${LIMITS.maxFixCycles} (limits.max_fix_cycles). Plan Executor останавливает план и спрашивает пользователя; цикл сверх лимита создаётся только с --user-quote <дословное подтверждение пользователя>`);
      }
      next.metrics.fix_cycle_overrides = [...(Array.isArray(next.metrics.fix_cycle_overrides) ? next.metrics.fix_cycle_overrides : []), { cycle, quote, date: iso }];
    }
    next.agents = Array.isArray(next.agents) ? next.agents : [];
    next.gates = next.gates && typeof next.gates === 'object' ? next.gates : {};
    const created = [];
    specs.forEach((spec, i) => {
      const [name, explicit] = spec.split('=');
      const m = /^([0-9]{2})-([a-z0-9][a-z0-9-]*)$/.exec(name);
      if (!m) usage(`fix-cycle: --task "${spec}" — ожидается NN-<agent>[=<assignee>]`);
      const id = `${cycle}-${name}`;
      if (next.agents.some((a) => a.id === id)) reject(`fix-cycle: задача ${id} уже есть в agents[]`);
      if (!fs.existsSync(path.join(planDir, `${id}.md`))) {
        reject(`fix-cycle: нет task-файла ${id}.md — создай его из _agent-fixcycle-template.md до регистрации цикла`);
      }
      const assignee = explicit || m[2];
      next.agents.push({
        id,
        file: `${id}.md`,
        assignee,
        status: 'pending',
        priority: i + 1, // порядок root cause: сначала причина
        depends_on: opts.chain && i > 0 ? [created[i - 1]] : [],
        cycle,
        commits: [],
        execution_evidence: { required: true, mode: 'subagent', role: assignee, readonly: false, status: 'pending', summary: null },
        task_review: {
          required: true, attempts: 0, max_attempts: 3, verdict: 'pending', open_blocker_count: 0, open_high_count: 0, summary: null, date: null,
          subagent_evidence: { required: true, mode: 'subagent', role: 'task-reviewer', readonly: true, status: 'pending', summary: null },
        },
        verification: { status: 'pending', date: null },
        updated: null,
      });
      created.push(id);
    });
    next.metrics.fix_cycle_count = n; // версия плана на fix cycle не меняется (1.18.0)
    const invalidated = [];
    const setGate = (name, status) => {
      const gate = { ...(next.gates[name] || {}), status };
      if (name === 'review' && status === 'pending' && 'verdict' in gate) gate.verdict = 'pending';
      next.gates[name] = gate;
      invalidated.push(`${name}=${status}`);
    };
    if (opts.source === 'verification') {
      setGate('verification', 'incomplete');
      setGate('review', 'pending');
    } else if (opts.source === 'review') {
      if (!['fail', 'incomplete'].includes(next.gates.review?.status)) setGate('review', 'incomplete');
      if (opts['product-change']) setGate('verification', 'incomplete');
    } else if (reopen) {
      next.status = 'in_progress';
      next.metrics.completed_at = null;
      setGate('verification', 'incomplete');
      setGate('review', 'pending');
      // Код после цикла изменится: гейты, которые шли после close, проходятся заново.
      for (const name of REOPEN_SOURCES) {
        const status = next.gates[name]?.status;
        if (status && status !== 'not_applicable' && status !== 'pending') setGate(name, 'pending');
      }
    }
    const over = n > LIMITS.maxFixCycles ? `; сверх лимита ${LIMITS.maxFixCycles} — подтверждение пользователя: «${opts['user-quote'].trim()}»` : '';
    commit(next, `fix cycle ${cycle} created (source: ${opts.source}; tasks: ${created.join(', ')}; gates invalidated: ${invalidated.join(', ') || 'none'}${over})`, { statusChanged: reopen });
    break;
  }
  case 'pause': {
    if (!['draft', 'in_progress', 'blocked'].includes(state.status)) reject(`pause: статус плана "${state.status}", ожидался draft|in_progress|blocked`);
    if (!opts.reason) usage('pause: нужен --reason <причина>');
    next.paused_from = state.status;
    next.status = 'paused';
    next.pause_reason = opts.reason;
    next.paused_at = iso;
    commit(next, `PAUSED — ${opts.reason}`, { statusChanged: true });
    break;
  }
  case 'resume': {
    if (state.status !== 'paused') reject(`resume: статус плана "${state.status}", ожидался "paused"`);
    next.status = ['draft', 'in_progress', 'blocked'].includes(state.paused_from) ? state.paused_from : 'in_progress';
    delete next.paused_from;
    delete next.pause_reason;
    delete next.paused_at;
    next.resumed_at = iso;
    commit(next, `RESUMED (${next.status})`, { statusChanged: true });
    break;
  }
  case 'abort': {
    if (state.status === 'closed') reject('abort: план уже closed');
    if (!opts.reason || !opts['user-quote']) usage('abort: нужны --reason <причина> и --user-quote <дословное подтверждение пользователя> — отмена плана только с его явного согласия');
    // Отменённый план остаётся в словаре статусов: blocked + поля abort_* (статуса "aborted" в схеме нет).
    next.status = 'blocked';
    next.aborted_at = iso;
    next.abort_reason = opts.reason;
    next.abort_approval_quote = opts['user-quote'];
    commit(next, `ABORTED — ${opts.reason} (подтверждение пользователя: «${opts['user-quote']}»)`, { statusChanged: true });
    break;
  }
  case 'close': {
    if (state.status !== 'in_progress') reject(`close: статус плана "${state.status}", ожидался "in_progress"`);
    // И13: тот же запрет, что у git-хука pre-commit, но до записи — иначе state.json остаётся closed, а коммит блокируется.
    const vg = state.gates?.verification;
    if (vg?.status === 'pass' && vg.commit) {
      const stale = lines(git(['diff', '--name-only', `${vg.commit}..HEAD`, ...outsidePlans], ROOT));
      if (stale.length) reject(`close: И13 — после gates.verification.commit (${String(vg.commit).slice(0, 8)}) изменены файлы вне ${planRoot}/: ${stale.slice(0, 10).join(', ')}${stale.length > 10 ? ` (+${stale.length - 10})` : ''}. Заново пройди Verification Gate`);
    }
    next.status = 'closed';
    next.metrics.completed_at = iso;
    commit(next, `close ${state.plan}`, { statusChanged: true });
    break;
  }
  default:
    usage(`неизвестная команда "${command}"`);
}
