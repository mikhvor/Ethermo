/**
 * Чтение/запись версии в version-файлах разных форматов + semver bump.
 * Dependency-free (без TOML-библиотек) — read/write достаточно для одного поля version.
 *
 * Поддерживаемые форматы:
 *   json — JSON.parse(raw)[field]              (package.json, manifest.json, version.json)
 *   toml — построчный поиск `version = "x"`    (Cargo.toml [package], pyproject.toml
 *          [project] / [tool.poetry])
 *   text — весь файл (trim) = версия            (VERSION)
 *
 * Отдельная копия от `framework/hooks/scripts/lib/version-file.mjs` (та —
 * read-only для hook-проверок; эта — read+write для CLI, устанавливается в
 * свою собственную директорию `versioning.release.cli_path` и не должна
 * зависеть от путей hooks-инсталляции).
 */

/** Определяет формат по расширению пути; всё неизвестное — text. */
export function detectFormat(filePath) {
  const p = String(filePath || '').toLowerCase();
  if (p.endsWith('.json')) return 'json';
  if (p.endsWith('.toml')) return 'toml';
  return 'text';
}

/**
 * Извлекает первую `version = "x"` из TOML-подобного текста.
 * Не полноценный TOML-парсер: игнорирует комментарии, берёт первое совпадение
 * ключа version на верхнем уровне строки (достаточно для version-файлов).
 */
function readTomlVersion(raw) {
  for (const lineRaw of String(raw).split(/\r?\n/)) {
    const line = lineRaw.replace(/#.*$/, '').trim();
    const m = line.match(/^version\s*=\s*["']([^"']+)["']/);
    if (m) return m[1];
  }
  return null;
}

/**
 * Читает версию из содержимого version-файла.
 * @param raw    содержимое файла (строка).
 * @param format json | toml | text (если не задан — по умолчанию json для совместимости).
 * @param field  имя поля для json (по умолчанию version).
 * @returns строка версии или null, если не удалось прочитать.
 */
export function readVersion(raw, format, field) {
  const fmt = format || 'json';
  const content = raw == null ? '' : String(raw);
  if (fmt === 'json') {
    try {
      const v = JSON.parse(content)[field || 'version'];
      return v == null ? null : String(v);
    } catch {
      return null;
    }
  }
  if (fmt === 'toml') {
    return readTomlVersion(content);
  }
  if (fmt === 'text') {
    const t = content.trim();
    return t === '' ? null : t;
  }
  return null;
}

/**
 * Записывает новую версию в содержимое version-файла, максимально сохраняя
 * форматирование оригинала (не переформатирует весь файл).
 *
 * @param raw        текущее содержимое файла (строка).
 * @param format     json | toml | text.
 * @param field      имя поля для json (по умолчанию version).
 * @param newVersion новая версия (строка, например "2.4.0").
 * @returns новое содержимое файла.
 * @throws если версию не удалось найти/заменить (защита от порчи файла).
 */
export function writeVersion(raw, format, field, newVersion) {
  const fmt = format || 'json';
  const content = raw == null ? '' : String(raw);
  const fieldName = field || 'version';

  if (fmt === 'json') {
    // Regex-замена по месту вместо JSON.parse→stringify — сохраняет порядок
    // ключей, отступы и trailing newline оригинала.
    const re = new RegExp(`("${fieldName}"\\s*:\\s*")([^"]*)(")`);
    if (!re.test(content)) {
      throw new Error(`writeVersion(json): поле "${fieldName}" не найдено в содержимом файла`);
    }
    return content.replace(re, `$1${newVersion}$3`);
  }

  if (fmt === 'toml') {
    const lines = content.split(/\r?\n/);
    let replaced = false;
    const out = lines.map((lineRaw) => {
      if (replaced) return lineRaw;
      const m = lineRaw.match(/^(\s*version\s*=\s*["'])([^"']+)(["'].*)$/);
      if (m) {
        replaced = true;
        return `${m[1]}${newVersion}${m[3]}`;
      }
      return lineRaw;
    });
    if (!replaced) {
      throw new Error('writeVersion(toml): строка "version = ..." не найдена в содержимом файла');
    }
    return out.join('\n');
  }

  if (fmt === 'text') {
    const hadTrailingNewline = /\r?\n$/.test(content);
    return hadTrailingNewline ? `${newVersion}\n` : newVersion;
  }

  throw new Error(`writeVersion: неизвестный формат "${fmt}"`);
}

const SEMVER_RE = /^(\d+)\.(\d+)\.(\d+)$/;

/** Парсит строгий "x.y.z"; бросает при невалидном формате. */
export function parseSemver(version) {
  const m = SEMVER_RE.exec(String(version || '').trim());
  if (!m) throw new Error(`parseSemver: "${version}" не соответствует x.y.z`);
  return { major: Number(m[1]), minor: Number(m[2]), patch: Number(m[3]) };
}

/**
 * Бампает semver-версию по kind (patch|minor|major).
 * minor/major сбрасывают младшие разряды в 0 (стандартный semver bump).
 */
export function bumpSemver(version, kind) {
  const { major, minor, patch } = parseSemver(version);
  if (kind === 'patch') return `${major}.${minor}.${patch + 1}`;
  if (kind === 'minor') return `${major}.${minor + 1}.0`;
  if (kind === 'major') return `${major + 1}.0.0`;
  throw new Error(`bumpSemver: неизвестный kind "${kind}"`);
}

/** Порядок "силы" бампа для max-wins сравнения. */
const BUMP_RANK = { patch: 1, minor: 2, major: 3 };

/** Возвращает "сильнейший" из двух bump kind (patch < minor < major). */
export function maxBump(a, b) {
  if (!a) return b;
  if (!b) return a;
  return BUMP_RANK[a] >= BUMP_RANK[b] ? a : b;
}
