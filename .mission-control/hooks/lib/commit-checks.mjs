/**
 * Проверки коммита — их единственный владелец. Запускает git-хук `pre-commit`
 * (pre-commit.mjs).
 *
 * Все проверки читают индекс (`git diff --cached`, `git show :<path>`). К моменту
 * вызова индекс уже собран самим git (в том числе временный индекс `git commit -a`,
 * `git commit -- <paths>` и `git commit --only`), поэтому написание команды значения
 * не имеет.
 *
 * Проверки (в порядке выполнения, первая упавшая останавливает коммит):
 *   3. секрет-скан добавленных строк;
 *   4. И1 — debug instrumentation вне allowlist;
 *   8c. release-train — ручной бамп root version-файла вне `release prepare`;
 *   для каждого проиндексированного state.json плана:
 *   5. ветка против state.json.branch;
 *   6. закрытие плана: version-файл и changelog (semver-per-plan);
 *   7. И13 — закрытие при устаревшем Verification Gate;
 *   9. валидность state.json, синхронность с 00-checklist.md, evidence против аудита.
 *
 * «Закрытие» — переход: в индексе status = closed, а в HEAD его ещё нет. Коммиты уже
 * закрытого плана (Proposal Archive, Spec Merge Gate) проверки закрытия не повторяют.
 *
 * Интеграционный коммит пропускается целиком — его содержимое уже прошло проверки в
 * ветке плана: завершение merge (есть MERGE_HEAD) и squash-коммит `release finalize`
 * (release-train: подготовленный `release prepare` план приходит в свою base branch).
 * Обычный коммит артефактов плана в чужую ветку этим признаком не покрывается и
 * блокируется проверкой ветки.
 *
 * Сбой самой проверки — отказ с причиной, а не «нарушений нет»: git не ответил или
 * вывод не поместился в буфер, ветка не определена (detached HEAD) при коммите
 * артефактов плана, `gates.verification.commit` не является коммитом репозитория.
 *
 * Dependency-free (только node:*).
 */

import path from 'node:path';
import { execFileSync } from 'node:child_process';
import { artifactsCheck } from './hook-io.mjs';
import { readVersion, detectFormat } from './version-file.mjs';
import { validateState, validateChecklistSync, validateEvidenceAgainstAudit } from './state-checks.mjs';

const SECRET_RE = /(api[_-]?key|secret|password|token|private[_-]?key)\s*[:=]\s*['"][^'"]{8,}['"]/i;
const DEBUG_RE = /^\+.*(console\.(log|warn|error|debug)\(|\bdebugger;|\/\/\s*DEBUG\b)/;

const ALLOW = { verdict: 'allow' };
const denial = (user, agent) => ({ verdict: 'deny', user, agent: agent || user });

/** git не ответил там, где ответ обязателен. */
class GitFailure extends Error {
  constructor(args, cause) {
    super(String(cause.stderr || cause.message || '').trim().split('\n')[0] || 'нет ответа');
    this.gitArgs = args;
  }
}

/**
 * @param {object} p
 * @param {string} p.cwd      корень рабочего дерева
 * @param {object} p.config   hooks-config.json
 * @returns {{verdict: 'allow', note?: string} | {verdict: 'deny', user: string, agent: string}}
 */
export function runCommitChecks({ cwd, config }) {
  try {
    return check({ cwd, config });
  } catch (e) {
    if (!(e instanceof GitFailure)) throw e;
    return denial(
      'Hook pre-commit: проверки коммита не выполнены — git не ответил.',
      `Не удалось выполнить «git ${e.gitArgs.join(' ')}»: ${e.message}. Коммит заблокирован, потому что не проверен. Устрани причину и повтори; если она в самом репозитории — покажи вывод пользователю.`
    );
  }
}

function check({ cwd, config }) {
  /** Обязательный вызов: сбой — GitFailure. */
  function git(args) {
    try {
      return execFileSync('git', args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'], maxBuffer: 1024 * 1024 * 1024 });
    } catch (e) {
      throw new GitFailure(args, e);
    }
  }
  /** Чтение объекта, которого может не быть (файла нет в индексе или в HEAD): null. */
  function gitShow(spec) {
    try {
      return execFileSync('git', ['show', spec], { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'], maxBuffer: 1024 * 1024 * 1024 });
    } catch {
      return null;
    }
  }
  function gitOk(args) {
    try {
      execFileSync('git', args, { cwd, stdio: 'ignore' });
      return true;
    } catch {
      return false;
    }
  }

  const planRoot = String(config.agentPlanPath || 'agent-plans');
  const versioning = config.versioning || {};
  const isPlanState = (f) => f.startsWith(planRoot + '/') && path.basename(f) === 'state.json' && !f.includes('_template');

  const stagedFiles = git(['diff', '--cached', '--name-only']).split('\n').filter(Boolean);
  if (stagedFiles.length === 0) return ALLOW;
  const currentBranch = git(['branch', '--show-current']).trim(); // пусто — detached HEAD

  // Проиндексированные state.json планов (без удаляемых): [{ file, state | null }]
  const stagedStates = git(['diff', '--cached', '--name-only', '--diff-filter=d']).split('\n').filter(Boolean).filter(isPlanState).map((file) => {
    let state = null;
    try { state = JSON.parse(git(['show', `:${file}`])); } catch (e) { if (e instanceof GitFailure) throw e; /* не JSON — разбирается ниже */ }
    return { file, state };
  });

  // ── Интеграционный коммит ──────────────────────────────────────────────────
  const arriving = versioning.mode === 'release-train' && stagedStates.find(({ state }) => state
    && state.release && state.release.preparedAt && state.release.plannedRootVersion
    && state.base_branch && currentBranch && state.base_branch === currentBranch
    && state.branch && state.branch !== currentBranch);
  if (arriving) {
    return { verdict: 'allow', note: `интеграционный коммит release finalize: план ${arriving.file} приходит в base branch «${currentBranch}» — проверки коммита пропущены.` };
  }
  if (gitOk(['rev-parse', '-q', '--verify', 'MERGE_HEAD'])) {
    return { verdict: 'allow', note: 'завершение merge — проверки коммита пропущены.' };
  }

  // ── 3. Секрет-скан ─────────────────────────────────────────────────────────
  const stagedDiff = git(['diff', '--cached', '--unified=0']);
  const diffLines = stagedDiff.split('\n');
  const secretHit = diffLines.find((l) => l.startsWith('+') && !l.startsWith('+++') && SECRET_RE.test(l));
  if (secretHit) {
    return denial(
      'Hook git-guard: staged diff содержит строку, похожую на секрет.',
      `Секрет-скан заблокировал commit. Подозрительная строка: ${secretHit.slice(0, 120)}. Убери секрет из staged-изменений (вынеси в env/secret-хранилище) и повтори commit.`
    );
  }

  // ── 4. И1: debug instrumentation вне allowlist ─────────────────────────────
  // Файлы самого фреймворка (хуки, CLI) печатают в консоль по назначению: без этого
  // исключения И1 блокировал бы коммит установки и каждого --upgrade.
  const frameworkPaths = ['.cursor/', '.claude/', '.codex/hooks/', '.mission-control/hooks/', 'scripts/mc-plan.mjs', 'scripts/sync-claude.mjs',
    `${String((versioning.release && versioning.release.cliPath) || 'scripts/release').replace(/\/+$/, '')}/`];
  const allowlist = [...frameworkPaths, ...(Array.isArray(config.debugOutputAllowlist) ? config.debugOutputAllowlist : [])];
  const fileIsAllowed = (file) => allowlist.some((prefix) => file.startsWith(prefix.replace(/^\.\//, '')));
  let currentFile = null;
  for (const line of diffLines) {
    const fileMatch = /^\+\+\+ b\/(.+)$/.exec(line);
    if (fileMatch) { currentFile = fileMatch[1]; continue; }
    if (currentFile && !fileIsAllowed(currentFile) && DEBUG_RE.test(line)) {
      return denial(
        `Hook git-guard (И1): debug instrumentation в staged diff (${currentFile}).`,
        `И1 заблокировал commit: в ${currentFile} добавлен console.*/debugger/DEBUG-комментарий. Убери отладочный вывод или добавь путь в hooks.debug_output_allowlist в .install-config.yml, если он легитимен (seed/CLI-скрипты).`
      );
    }
  }

  // ── 8c. release-train: ручной бамп root version-файла вне `release prepare` ─
  if (versioning.mode === 'release-train' && versioning.versionFile && stagedFiles.includes(versioning.versionFile)) {
    const prepared = stagedStates.some(({ state }) => state && state.release && state.release.preparedAt && state.release.plannedRootVersion);
    if (!prepared) {
      return denial(
        `Hook git-guard (release-train): ручной бамп root version-файла (${versioning.versionFile}) вне release prepare.`,
        `При versioning.mode = release-train root-версия репозитория бампается только через "release prepare --write" — коммит обязан нести staged state.json с release.preparedAt и release.plannedRootVersion. Убери ручную правку ${versioning.versionFile} из этого коммита.`
      );
    }
  }

  // ── Проверки артефактов плана ──────────────────────────────────────────────
  if (stagedStates.length > 0 && !currentBranch) {
    return denial(
      'Hook pre-commit: ветка не определена (detached HEAD) — ветку плана проверить нельзя.',
      `Коммит артефактов плана (${stagedStates.map((s) => s.file).join(', ')}) заблокирован: HEAD не указывает на ветку, поэтому сверить её со state.json.branch невозможно. Попроси пользователя переключиться на ветку плана.`
    );
  }
  for (const { file, state } of stagedStates) {
    if (!state) {
      return denial(
        `Hook git-guard: ${file} — невалидный JSON.`,
        `Коммит заблокирован: проиндексированный ${file} не разбирается как JSON. Исправь файл; переходы состояния выполняй командой node scripts/mc-plan.mjs, а не ручной правкой.`
      );
    }

    // 5. Ветка плана
    if (state.branch && state.branch !== currentBranch) {
      return denial(
        `Hook git-guard: ветка «${currentBranch}» не совпадает с планом «${state.branch}».`,
        `Branch-check: коммит артефактов плана ${file} разрешён только из ветки плана (${state.branch}). Попроси пользователя выполнить git checkout ${state.branch}.`
      );
    }

    // Переход в closed: в индексе closed, в HEAD — ещё нет.
    let head = null;
    try { head = JSON.parse(gitShow(`HEAD:${file}`)); } catch { /* файла в HEAD нет или он не JSON */ }
    const headStatus = head && head.status;
    const closing = state.status === 'closed' && headStatus !== 'closed';

    // Строгость проверок задают поля самого state.json (version, schema_rev). Понизить их
    // нельзя: иначе правка одного поля выключала бы валидацию плана.
    if (head && typeof head === 'object') {
      if (head.version === 'v3' && state.version !== 'v3') {
        return denial(
          `Hook git-guard: ${file} — version изменён с "v3" на ${JSON.stringify(state.version)}.`,
          `Коммит заблокирован: у плана в HEAD version = "v3", в индексе — ${JSON.stringify(state.version)}. Для не-v3 планов строгая валидация не выполняется, поэтому менять это поле у существующего плана нельзя. Верни version = "v3".`
        );
      }
      if (head.schema_rev === 2 && state.schema_rev !== 2) {
        return denial(
          `Hook git-guard: ${file} — schema_rev изменён с 2 на ${JSON.stringify(state.schema_rev ?? null)}.`,
          `Коммит заблокирован: у плана в HEAD schema_rev = 2, в индексе — ${JSON.stringify(state.schema_rev ?? null)}. schema_rev задаёт шаблон при создании плана и определяет строгость проверок; понижать его нельзя. Верни schema_rev = 2.`
        );
      }
    }

    // 6. Закрытие: version-файл + changelog (semver-per-plan)
    if (closing && versioning.mode === 'semver-per-plan' && state.flags && state.flags.bumps_version === true) {
      const current = state.app_version && state.app_version.current;
      if (!current) {
        return denial(
          'Hook git-guard: закрытие плана с bumps_version=true без app_version.current.',
          'План помечен как меняющий код (flags.bumps_version = true), но state.json.app_version.current пуст. Orchestrator должен был выполнить minor bump при создании плана — восстанови app_version { base, current } и версию в version-файле.'
        );
      }
      const versionFileRaw = gitShow(`:${versioning.versionFile}`) || '';
      const versionFormat = versioning.versionFormat || detectFormat(versioning.versionFile);
      const fileVersion = readVersion(versionFileRaw, versionFormat, versioning.versionField || 'version');
      if (fileVersion !== current) {
        return denial(
          `Hook git-guard: версия в ${versioning.versionFile} (${fileVersion ?? 'не прочитана'}) != app_version.current (${current}).`,
          `Закрытие плана требует, чтобы ${versioning.versionFile} (поле "${versioning.versionField || 'version'}") содержал ${current}. Обнови version-файл и добавь его в staged.`
        );
      }
      const changelogRaw = gitShow(`:${versioning.changelogPath}`) || '';
      if (!changelogRaw.includes(`[${current}]`)) {
        return denial(
          `Hook git-guard: в ${versioning.changelogPath} нет секции [${current}].`,
          `Закрытие плана требует секции "## [${current}] — <дата>" в ${versioning.changelogPath} (цель плана, Requirements Delta для behavioral, число fix-циклов). Допиши changelog и добавь его в staged до коммита "plan: close".`
        );
      }
    }

    // 7. И13: закрытие при устаревшем Verification Gate
    if (closing) {
      const vg = (state.gates && state.gates.verification) || {};
      if (vg.status === 'pass' && vg.commit) {
        // Записанный hash — утверждение, пока git его не подтвердил: «n/a», «HEAD» или
        // несуществующий hash раньше давали пустой diff и читались как «изменений нет».
        if (!/^[0-9a-f]{7,40}$/.test(String(vg.commit)) || !gitOk(['rev-parse', '-q', '--verify', `${vg.commit}^{commit}`])) {
          return denial(
            `Hook git-guard (И13): gates.verification.commit (${String(vg.commit).slice(0, 40)}) — не коммит этого репозитория.`,
            `И13 заблокировал закрытие плана: gates.verification.commit должен быть hash коммита, на котором прошёл Verification Gate, а «${String(vg.commit).slice(0, 40)}» git не находит. Запиши гейт командой node scripts/mc-plan.mjs gate <plan> verification --status pass — она берёт hash из git.`
          );
        }
        const changed = git(['diff', `${vg.commit}..HEAD`, '--name-only']).split('\n').filter(Boolean).filter((f) => !f.startsWith(planRoot + '/'));
        if (changed.length > 0) {
          return denial(
            'Hook git-guard (И13): Verification Gate устарел — есть изменения после VG-коммита.',
            `И13 заблокировал закрытие плана: после gates.verification.commit (${String(vg.commit).slice(0, 8)}) изменены product-файлы: ${changed.slice(0, 10).join(', ')}${changed.length > 10 ? ` (+${changed.length - 10})` : ''}. Пометь gates.verification.status = "incomplete" и заново пройди Verification Gate до close.`
          );
        }
      } else {
        return denial(
          'Hook git-guard: закрытие плана без VG PASS с commit hash.',
          'Закрытие плана требует gates.verification.status = "pass" с непустым commit (И13). Пройди Verification Gate.'
        );
      }
    }

    // 9. Валидность state.json в том виде, в каком он попадёт в коммит
    const planDirRel = path.dirname(file);
    const errors = [...validateState(state, { limits: config.limits }).errors];
    const checklist = gitShow(`:${planDirRel}/00-checklist.md`);
    if (checklist && state.version === 'v3') errors.push(...validateChecklistSync(state.status, checklist).errors);
    errors.push(...validateEvidenceAgainstAudit(state, path.join(cwd, planDirRel)).errors);
    if (errors.length > 0) {
      return denial(
        `Hook git-guard: ${errors.length} ошибок в ${file}.`,
        `Коммит заблокирован — проиндексированный ${file} не проходит валидацию:\n${errors.slice(0, 15).map((e) => `- ${e}`).join('\n')}${errors.length > 15 ? `\n(+${errors.length - 15})` : ''}\nПереходы состояния выполняй командой node scripts/mc-plan.mjs — она не запишет невалидное состояние. Ручная проверка: ${artifactsCheck} ${planDirRel}.`
      );
    }
  }

  return ALLOW;
}
