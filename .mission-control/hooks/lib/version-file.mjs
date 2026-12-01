/**
 * Извлечение версии приложения из version-файла разных форматов.
 * Dependency-free (без TOML-библиотек) — достаточно вытащить поле version.
 *
 * Поддерживаемые форматы:
 *   json — JSON.parse(raw)[field]           (package.json, manifest.json, version.json)
 *   toml — построчный поиск `version = "x"`  (Cargo.toml [package], pyproject.toml
 *          [project] / [tool.poetry])
 *   text — весь файл (trim) = версия          (VERSION)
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
