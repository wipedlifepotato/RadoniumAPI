# AUDIT_CHANGELOG

## 2026-12-01 — этап 1: стереохимия (ветка `audit/stereochemistry`, база `fc489e8`)

### Исправления (минимальные, без изменения схемы ответа)

- `rdkit_router.py`, `enumerate_stereoisomers`:
  - `FindMolChiralCenters(..., useLegacyImplementation=False)` — устранён недочёт стереоцентров legacy-реализацией (F-02).
  - Верхняя граница считается как `2^k`, где `k` — все стереоэлементы `FindPotentialStereo` (тетраэдрические центры + двойные связи), а не только `2^chiral_centers` (F-03).
  - `formula` теперь явно помечает `2^k` как upper bound и показывает реально перечисленное число уникальных изомеров (F-01).
  - Докстринг переписан: убрано ложное «число стереоизомеров = 2^N», добавлены оговорки про конфигурационное пространство, `tryEmbedding`, `maxIsomers`; пример заменён на воспроизводимый (F-04).
- `app.py`, `getChiralCenters`: та же замена на `useLegacyImplementation=False` (F-02).

### Тесты и артефакты

- `tests/API/stereochemistry/baseline/observations.json` — сырые ответы 16 зондов до изменений.
- `tests/API/stereochemistry/SPEC.md` — спецификация и источники.
- `tests/API/stereochemistry/test_stereochemistry_api.py` — 11 characterization + 5 spec-тестов.
- `tests/API/README.md`, `AUDIT_PLAN.md`, `AUDIT_PROGRESS.md`, `AUDIT_FINDINGS.md`.

### Проверка

- До фикса: 11 passed, 5 failed (spec-тесты).
- Мутация: отдельный worktree на `fc489e8` с тем же файлом тестов → 5 failed, 1 passed, 10 deselected. `git stash` не использовался.
- После фикса: 16 passed в направлении; полный набор 304 passed, 10 skipped (baseline 288 + 16).
- Ожидаемые значения тестов не менялись после фикса.

### Не исправлялось (нет доказательства или выход за рамки итерации)

- `tryEmbedding=True` — эвристика, в зондах потерь не зафиксировано (F-05).
- `maxIsomers=1024` — риск усечки подтверждён документацией, но на тестовой молекуле усечки нет (1024 уникальных, повторяемые ответы) (F-06).
- `*useChirality=True*` в `/api/similarity`, `/compare`, `/cluster` — нет спецификации ожидаемого поведения.
- `/api/convert` намеренно отдаёт `canonical_smiles` без стерео.
