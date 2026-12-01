# API audit journal — RadoniumAPI

Этот каталог — журнал технического и научного аудита существующих функций. Новые функции здесь не добавляются.

## 環境 / 再現方法

```bash
# システム Python には pytest が無いため、監査用 venv を作成
python3 -m venv --system-site-packages /tmp/opencode/audit-venv
/tmp/opencode/audit-venv/bin/pip install pytest

cd /home/user/chem
/tmp/opencode/audit-venv/bin/python -m pytest -q
/tmp/opencode/audit-venv/bin/python -m pytest -q tests/API/stereochemistry
```

- Baseline (commit `fc489e8fe38f9f9f5ceb351fdb6fb039af13a789`, до изменений): **288 passed, 10 skipped**.
- Python 3.13.5, RDKit 2026.03.1, FastAPI 0.141.1, pytest 9.2.0.
- Сырые наблюдения: `stereochemistry/baseline/observations.json` (включает commit, версии и дату).

## Принципы

1. Наблюдение → SPEC → characterization-тест → spec-тест → доказательство `fail-without-fix` → минимальный фикс → полный прогон.
2. `fail-without-fix` проверяется в отдельном worktree на дофиксном коммите, не через `git stash`.
3. Уровни доказательности: `P` (program), `C` (chemistry), `B` (biochemistry), `E` (external API), `S` (independent scientific source).
4. Отсутствие эталона ≠ отсутствие ошибки. Внешние БД не являются абсолютной истиной; источник и дата фиксируются.
5. Ожидаемые значения тестов агент не меняет без отдельного доказательства ошибки эталона.

## Структура

- `AUDIT_PLAN.md` — порядок направлений.
- `AUDIT_PROGRESS.md` — статусы (машиночитаемая таблица).
- `AUDIT_FINDINGS.md` — находки и доказательства.
- `AUDIT_CHANGELOG.md` — история исправлений.
- `stereochemistry/` — первое направление.
