/**
 * Исполнитель JSON Schema — ровно то подмножество draft-07, которым написаны схемы
 * Mission Control (state.schema.json). Нужен, чтобы схема была не описанием рядом с
 * рукописным валидатором, а самим валидатором.
 *
 * Поддержано: $ref на `#/definitions/*`, type (в том числе массив типов), enum, const,
 * required, properties, items, minimum, minLength, pattern.
 *
 * Ключевое слово, которого здесь нет, — исключение, а не молчаливый пропуск: иначе
 * правило, добавленное в схему, выглядело бы действующим, но никем не проверялось бы.
 *
 * Dependency-free (только язык).
 */

const ANNOTATIONS = new Set(['$schema', '$id', 'title', 'description', 'definitions', 'default']);
const CHECKED = new Set(['$ref', 'type', 'enum', 'const', 'required', 'properties', 'items', 'minimum', 'minLength', 'pattern']);

function typeOf(value) {
  if (value === null) return 'null';
  if (Array.isArray(value)) return 'array';
  if (typeof value === 'number') return Number.isInteger(value) ? 'integer' : 'number';
  return typeof value; // string | boolean | object | undefined
}
const fits = (actual, wanted) => actual === wanted || (wanted === 'number' && actual === 'integer');
const show = (value) => {
  const text = JSON.stringify(value);
  return text === undefined ? String(value) : text.length > 60 ? `${text.slice(0, 57)}…` : text;
};

/**
 * @param {*} value проверяемое значение
 * @param {object} schema схема (или подсхема)
 * @param {object} [root] корень схемы — для $ref; по умолчанию сама schema
 * @param {string} [at] путь к значению для сообщений
 * @returns {string[]} ошибки вида `<путь>: <что не так>`; пусто — значение соответствует
 */
export function validateAgainstSchema(value, schema, root = schema, at = '') {
  if (schema === null || typeof schema !== 'object' || Array.isArray(schema)) {
    throw new Error(`json-schema: подсхема для «${at || '(корень)'}» — не объект`);
  }
  for (const key of Object.keys(schema)) {
    if (!ANNOTATIONS.has(key) && !CHECKED.has(key) && !key.startsWith('x-')) { // x-* — расширения-описания (x-invariants)
      throw new Error(`json-schema: ключевое слово «${key}» (в схеме для «${at || '(корень)'}») не поддержано — добавь его в lib/json-schema.mjs, иначе правило не будет проверяться`);
    }
  }
  const where = at || '(корень)';
  const errors = [];

  if (schema.$ref !== undefined) {
    const m = /^#\/definitions\/([A-Za-z0-9_]+)$/.exec(String(schema.$ref));
    const target = m && root.definitions && root.definitions[m[1]];
    if (!target) throw new Error(`json-schema: $ref «${schema.$ref}» не найден в definitions`);
    errors.push(...validateAgainstSchema(value, target, root, at));
  }

  const actual = typeOf(value);
  if (schema.type !== undefined) {
    const wanted = [].concat(schema.type);
    if (!wanted.some((t) => fits(actual, t))) {
      errors.push(`${where}: тип ${actual}, ожидался ${wanted.join(' | ')}`);
      return errors; // остальные правила рассчитаны на значение нужного типа
    }
  }
  if (schema.const !== undefined && value !== schema.const) errors.push(`${where}: ${show(value)}, ожидалось ${show(schema.const)}`);
  if (schema.enum !== undefined && !schema.enum.includes(value)) errors.push(`${where}: ${show(value)} вне словаря ${schema.enum.map(show).join(' | ')}`);

  if (actual === 'string') {
    if (schema.minLength !== undefined && value.length < schema.minLength) errors.push(`${where}: строка короче ${schema.minLength}`);
    if (schema.pattern !== undefined && !new RegExp(schema.pattern).test(value)) errors.push(`${where}: ${show(value)} не соответствует шаблону ${schema.pattern}`);
  }
  if ((actual === 'integer' || actual === 'number') && schema.minimum !== undefined && value < schema.minimum) {
    errors.push(`${where}: ${value} меньше ${schema.minimum}`);
  }
  if (actual === 'object') {
    for (const key of schema.required || []) {
      if (value[key] === undefined) errors.push(`${at ? `${at}.` : ''}${key}: обязательное поле отсутствует`);
    }
    for (const [key, sub] of Object.entries(schema.properties || {})) {
      if (value[key] !== undefined) errors.push(...validateAgainstSchema(value[key], sub, root, at ? `${at}.${key}` : key));
    }
  }
  if (actual === 'array' && schema.items !== undefined) {
    value.forEach((item, i) => errors.push(...validateAgainstSchema(item, schema.items, root, `${at}[${i}]`)));
  }
  return errors;
}
