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

## 2026-12-01 — этап 1b: циклические сахара и олигосахариды (коммит в ветке `audit/stereochemistry`)

### Проверка с реальными данными

- PubChem PUG REST (2026-12-01): глюкопираноза 5, сахароза 9, мальтоза 10, лактоза 10, раффиноза 14 заданных стереоцентров; InChIKey эталонов совпали с `/api/convert` во всех 6 случаях.
- IUPAC Blue Book P-102.3.4.2.1: циклизация создаёт C1-стереоцентр, α/β — аномеры.
- Наблюдения: открытая глюкоза 4 → 16 конфигураций; циклическая 5 → 32; сахароза 9 → 512; мальтоза/лактоза 10 → 1024; все уникальны, потерь от `tryEmbedding` нет.

### Исправление

- `rdkit_router.py`: добавлен явный `STEREO_MAX_ISOMERS = 1024`, параметр передан в `StereoEnumerationOptions`; при достижении лимита `formula` теперь содержит `cap reached, result may be a subset` (F-06). Полное перечисление 16384 изомеров раффинозы намеренно не включается: непрактично.
- Схема ответа не менялась.

### Тесты

- 10 новых тестов: 6 реальных сахаров против PubChem, 2 на аномеры, 2 на конфигурационное пространство глюкозы; отдельный тест лимита через `monkeypatch` (P-уровень).
- Мутация: `test_spec_cap_reached_is_disclosed` падает в worktree на `9421fae` (1 failed, 6 passed), проходит после фикса.
- Полный набор: 314 passed, 10 skipped (было 304/10).
- Observation'ы: `tests/API/stereochemistry/baseline/sugars_observations.json` (включая раффинозу: 16384 upper bound contra 1024 перечисленных за ~128 с).

## 2026-12-01 — этап 1c: лимит перечисления вынесен в config.ini

- `config.ini`: новый раздел `[stereochemistry] max_isomers = 1024` (0 = без лимита).
- `rdkit_router.py`: `_stereo_max_isomers()` читает значение из config.ini (fallback 1024 при отсутствии/ошибке); константа из кода удалена; пометка «cap reached» добавляется только если лимит > 0.
- HTML (`StaticFiles/index_jsme.html`, `getStereoisomers()`) **не менялся**: множество ключей JSON и их типы сохранены, `count`, `chiral_centers_count`, `formula`, `stereoisomers` читаются как раньше. Обновлённая строка `formula` отображается как есть, поэтому пометка о лимите видна пользователю без правки UI. Галочка/query-параметр в UI не добавлялись по просьбе пользователя (управление через конфиг).
- Тесты: 28 в направлении (2 новых на чтение конфига: лимит 2 и 0), полный набор 316 passed, 10 skipped.
