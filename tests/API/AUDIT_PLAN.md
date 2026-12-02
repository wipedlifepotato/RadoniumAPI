# Audit plan

Порядок фиксирован; biochemistry остаётся read-only до отдельного этапа.

| Этап | Направление | Приоритет | Статус |
|---|---|---|---|
| 0 | Среда, pytest, baseline | критический | DONE — 288 passed / 10 skipped |
| 1 | SMILES / стереохимия (`/stereoisomers`, `/api/get_chiral`, подсветка) | критический | PARTIALLY VERIFIED — audit/stereochemistry завершён, отдельные consumers не исправлялись |
| 2 | ЯМР | критический | PARTIALLY VERIFIED (`audit/nmr`: 36 новых тестов, полный набор 352 passed / 10 skipped) |
| 3 | Конформации / 3D | высокий | NOT AUDITED |
| 4 | Дескрипторы, pKa, кольца | высокий | NOT AUDITED |
| 5 | MS, токсичность, RECAP, таутомеры | высокий | RECAP VERIFIED AS RULE-BASED FRAGMENTATION; MS audit documented; remaining scope open |
| 6 | Неорганика / периодическая таблица | средний | NOT AUDITED |
| 7 | Polarity | средний | NOT AUDITED |
| 8 | Внешние API (контракты и адаптеры) | высокий | NOT AUDITED |
| 9 | Биохимия (`biochemistry/`) | критический | NOT AUDITED, read-only |
| 10 | Межмодульный аудит | финальный | NOT AUDITED |

## Отложенный Stage 4

Полноценный retrosynthesis engine (AiZynthFinder vs ASKCOS) временно пропущен.
Исследовательские наблюдения сохранены в
`tests/API/RETROSYNTHESIS_ENGINE_AUDIT.md`. Интеграция запрещена до отдельного
согласования. Целевой профиль будущего CPU prototype: Intel Core i5-6400,
4 ядра и 24 GB RAM.

Внутри этапа 1: сначала `/rdkit/api/stereoisomers` и `/api/get_chiral`; остальные стерео-потребители (сходимость/кластеризация без `useChirality`, `/api/render`, `/api/convert`, `/by_inchikey`) фиксируются как находки, но не исправляются в этой итерации.
