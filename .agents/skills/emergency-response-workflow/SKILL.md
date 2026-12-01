---
name: emergency-response-workflow
description: Emergency hotfix procedures and rollback mechanisms. Use when critical production bug requires immediate fix bypassing normal workflow, or when rollback after merge is needed. CRITICAL SAFETY SKILL.
---

# Emergency Response Workflow

**CRITICAL:** Процедуры для production incidents, emergency hotfixes и rollback после merge.

⚠️ **Этот skill — ТОЛЬКО ДЛЯ EMERGENCY.** Нормальная разработка использует standard workflow.

## Когда использовать Emergency Mode

Используй emergency workflow ТОЛЬКО когда выполнены ВСЕ условия:

1. **Production сломан** (пользователи затронуты)
2. **Revenue/data loss** происходит или неизбежен
3. **Security vulnerability** активно эксплуатируется
4. **Normal workflow слишком медленный** (заняло бы часы)

### Примеры

**Emergency:**
- Production server crashes на startup
- SQL injection vulnerability disclosed publicly
- Data corruption affecting all users
- Critical API endpoint returning 500 для всех запросов

**НЕ Emergency:**
- UI bug (cosmetic)
- Slow performance (не полный failure)
- Feature request от stakeholder
- Test flakiness
- Development environment issues

---

## Emergency Response Levels

### Level 1: Hotfix (Bypass Gates)

**Когда:** критический баг в production, нужен immediate fix.
**Timeframe:** fix в <2 часа.

```bash
# 1. Создай hotfix-ветку из production
git checkout master
git pull origin master
git checkout -b hotfix/<critical-bug-description>

# 2. Минимальный fix (ТОЛЬКО баг, ничего другого)
# Edit files...

# 3. Test локально
echo "N/A — commands.typecheck не задан в .install-config.yml"
"C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release
curl -sf /<broken-endpoint>

# 4. Commit с HOTFIX prefix
git add -A
git commit -m "$(cat <<'EOF'
hotfix: <critical bug description>

EMERGENCY: <что сломалось в production>
Issue: <link to issue>
Root cause: <brief explanation>

Changes:
- <file>: <минимальный fix>

Verified:
- [x] echo "N/A — commands.typecheck не задан в .install-config.yml": exit 0
- [x] "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" -S . -B build -G "Visual Studio 18 2026" -A x64 && "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe" --build build --config Release: exit 0
- [x] runtime (curl test)
- [x] NO regression в других endpoints

BYPASS: Verification Gate, Review Gate (emergency)
Reviewer: <will review after deploy>
Уверенность: 8/10 (минимальный целевой fix, runtime check passed)
EOF
)"

# 5. Push и create MR/PR немедленно
git push -u origin hotfix/<critical-bug-description>

# 6. Deploy в production (через CI или manual)
# НЕ жди full review — fix first, review after

# 7. Monitor production (минимум 30 мин)

# 8. Post-incident review
# Создай proper plan с full тестами и review
```

**Чеклист:**

- [ ] Verified что баг критичен (production сломан)
- [ ] Создан hotfix-ветку from master
- [ ] Сделан МИНИМАЛЬНЫЙ fix (только баг)
- [ ] Tested локально (typecheck, build, runtime)
- [ ] Commit с HOTFIX prefix
- [ ] Push + MR/PR создан
- [ ] Deployed в production
- [ ] Monitored 30+ мин
- [ ] Создан follow-up план для proper fix
- [ ] Documented в post-incident review

### Level 2: Emergency Rollback (After Merge)

**Когда:** баг найден ПОСЛЕ merge в master, нужно revert.
**Timeframe:** rollback в <30 мин.

```bash
# 1. Identify проблемный merge commit
git log --oneline master | head -20
# Найди: abc1234 Merge branch 'codex/<plan-id>'

# 2. Создай revert-ветку
git checkout master
git pull origin master
git checkout -b revert/<plan-id>

# 3. Revert merge commit
git revert -m 1 <merge-commit-hash>

# 4. Push revert
git push -u origin revert/<plan-id>

# 5. Create MR/PR для revert
# Title: "revert: rollback <plan-id> (production issue)"

# 6. Merge revert немедленно (без full review)

# 7. Verify production
curl -sf 

# 8. Создай proper fix plan
```

### Level 3: Database Emergency Rollback

**Когда:** database migration вызвала data corruption.
**Timeframe:** rollback в <15 мин.

```bash
# 1. ОСТАНОВИ ВСЕ СЕРВИСЫ НЕМЕДЛЕННО

# 2. Check current migration status


# 3. Rollback last migration


# Если ORM не поддерживает rollback для этой миграции:

# 4. Manual rollback (DB-specific)
 <connection>
# Найти миграцию для отката
# Apply reverse SQL вручную

# 5. Restore из backup (если данные corrupted)
ls -lh backups/
 backups/<latest>.dump

# 6. Restart services
echo "N/A — commands.dev_start не задан в .install-config.yml"

# 7. Verify data integrity

# 8. Document incident
```

**Critical Notes:**
- ВСЕГДА имей database backups перед миграциями
- Test миграции на staging first
- Большие data migrations (>100k records) — мониторь
- Backup procedure: `` перед migration

---

## Emergency Bypass Procedures

### Bypass Verification Gate (Emergency Only)

**Allowed bypass:**
- E2E tests (run после deploy)
- Regression Suite Gate

**НИКОГДА не пропускай:**
- Typecheck
- Build
- Basic smoke test (curl health check)
- Database migration test (если schema changed)

### Bypass Review Gate (Emergency Only)

1. Deploy fix немедленно
2. Request async review (reviewer проверяет после deploy)
3. Если reviewer находит issues → создать follow-up hotfix

---

## Rollback Decision Tree

```
Production issue detected
         ↓
    Is production completely broken? (affects all users)
         ↓
    YES → Emergency Rollback (Level 2)
         Revert merge commit
         Fix в отдельном плане

    NO → Is it severe but partial? (affects some users/features)
         ↓
    YES → Evaluate: Fix forward or rollback?
         Can fix in <2 hours? → Hotfix (Level 1)
         Can't fix quickly? → Rollback (Level 2)

    NO → Не emergency
         Создай normal план для fix
```

---

## Post-Incident Procedures

### После Hotfix (Level 1)

В течение 24 часов:

1. **Post-incident review meeting**
   - Что произошло
   - Почему не было поймано раньше
   - Что предотвратило раннее обнаружение

2. **Создать proper fix plan** (с full E2E, Review Gate, root cause)

3. **Update docs/lessons-learned.md**

4. **Add test для prevention regression**

### После Rollback (Level 2)

В течение 24 часов:

1. **Root cause analysis** (Phase 1 `$systematic-debugging`)
   - Почему Verification Gate не поймал?
   - Почему Review Gate не поймал?
   - Какие тесты пропущены?

2. **Fix plan с improvements** (missing tests, gate updates, monitoring)

3. **Update docs/lessons-learned.md**

---

## Escalation Matrix

| Severity | Response Time | Escalate To |
|---|---|---|
| **P0 - Critical** | <15 min | Team lead + on-call |
| **P1 - High** | <1 hour | Team lead |
| **P2 - Medium** | <4 hours | Next standup |
| **P3 - Low** | <24 hours | Backlog |

### Authorization для bypass gates (emergency only)

- Team Lead
- Senior Engineer (с уведомлением team lead)
- On-call Engineer (для P0)

**НЕ авторизованы:**
- Junior developers (must escalate)
- QA Engineer (must escalate)
- Plan Executor (automated, не может bypass)

---

## Emergency Checklist Template

```markdown
## Emergency Response: <Incident ID>

**Date:** YYYY-MM-DD HH:MM
**Severity:** P0 | P1 | P2
**Reporter:** <Name>
**Status:** 🔴 Active | 🟡 Mitigating | 🟢 Resolved

### Incident Summary
- **Symptom:** <что видят пользователи>
- **Impact:** <сколько пользователей затронуто>
- **Root Cause:** <если известно>
- Уверенность root cause: (Уверенность: X/10)

### Response Timeline
- HH:MM - Incident detected
- HH:MM - Hotfix branch created
- HH:MM - Fix deployed
- HH:MM - Verified в production
- HH:MM - Incident resolved

### Fix Applied
- **Type:** Hotfix | Rollback | Config change
- **Branch:** hotfix/<name> или revert/<name>
- **Commit:** <hash>
- **Deployed by:** <Name>

### Verification
- [x] Production работает
- [x] Нет новых ошибок в логах
- [x] Пользователи могут access service
- [x] Метрики вернулись в норму

### Follow-up
- [ ] Post-incident review запланирован
- [ ] Proper fix plan создан: <plan-id>
- [ ] Tests добавлены для prevention regression
- [ ] Урок записан в docs/lessons-learned.md
```

---

## Safety Rules

### Always Required (Never Skip даже в emergency)

1. **Typecheck**
2. **Build**
3. **Basic smoke test** (curl health check минимум)
4. **Git commit** (всегда коммитить, даже hotfix)
5. **Documentation** (запиши, что сделал и почему)

### May Skip (Emergency Only)

1. E2E tests — run after deploy
2. Review Gate — async review after deploy
3. Regression Suite — run after deploy

### Never Skip (Даже в emergency)

1. Database backup перед migration
2. Commit message (даже короткий)
3. Branch creation (НЕ коммить прямо в master)
4. Post-incident review (обязательно after emergency)

---

## Integration

### Update workflow.md

Emergency exit paths:

```markdown
**Normal path:**
- Review Gate APPROVED → Merge

**Emergency paths:**
- Emergency Hotfix → bypass gates, fix, review later
- Emergency Rollback → revert merge, fix properly later
- Plan Abortion → cancel plan, cleanup branch
```

### Update plan-executor.md

Emergency detection:

```markdown
Если детектировано:
- Agent stuck >60 min
- лимит fix-циклов (`limits.max_fix_cycles`) исчерпан и не помог
- Verification Gate FAIL 3+ раза
- Production incident reported

Suggest:
- Abort plan?
- Emergency hotfix?
- Rollback к previous checkpoint?
```

---

## Дополнительные ресурсы

- Common Dev Rules: `docs/ai-system/codex/roles/common-dev-rules.md`
- Plan Lifecycle: `$plan-lifecycle-management` (Plan Abortion)
- Agent Recovery: `$agent-recovery-procedures` (Deadlock Resolution)
- Systematic Debugging: `$systematic-debugging` (Root Cause)
