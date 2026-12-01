# NMR predictor research — сравнение эвристики `/rdkit/api/nmr` с реальными предсказателями

Дата источников: **2026-12-01**. Ветка `audit/nmr`, HEAD `ddf4c3c`.

## Stage NMR-REAL — Phase 0–4

Phase 0–3 выполнены ранее. Пользователь затем явно разрешил **только Phase 4 — сравнительный PoC**; Phase 5 и полноценная интеграция по-прежнему **не разрешены**. Финальный выбор модели не сделан. Новые зависимости основного проекта не установлены, веса ML-моделей не скачаны, API/роутер/`reqs.txt`/locales не изменены. PoC-артефакты находятся только в `/tmp/opencode/nmr_poc`.

**Phase 0 — baseline и состояние репозитория:**

- ветка: `audit/nmr`;
- commit SHA: `ddf4c3c1383632ec9f8e2792658178e3a4b09358`;
- `AGENTS.md`: **не найден** в `/home/user/chem` (проверено `find . -maxdepth 2 -iname agents.md`); найдены только файлы вне проекта — это не является инструкцией репозитория;
- незакоммиченные изменения на момент старта: `M cache.db` (бинарный, research-фазой не трогался) и `?? tests/API/nmr/NMR_PREDICTOR_RESEARCH.md`;
- baseline NMR: 36 зелёных в направлении, полный набор `352 passed, 10 skipped`;
- `pyOpenMS` **присутствует в `reqs.txt`**, но в ЯМР не используется: импорт встречается только в endpoints масс-спектрометрии `rdkit_router.py:1905` и `rdkit_router.py:1942` (isotope distribution). Для 1H/13C chemical shifts он не релевантен.

**Phase 1–3:** результаты исследовательских методов, датасета, benchmark и сравнительной матрицы приведены ниже. Модель не выбрана.

**Phase 4:** выполнено сравнение трёх направлений; один настоящий предсказатель (**nmrshiftdb2 HOSE**) запущен локально и прогнан по измеренным спектрам. Результаты и ограничения — в отдельном разделе ниже. Статус остаётся **BLOCKED до выбора и отдельного одобрения Phase 5**.

## Stage NMR-REAL — Phase 4: сравнительный PoC

Разрешение пользователя действует **только на Phase 4**: comparative PoC. Phase 5 и интеграция не начинались. API, `rdkit_router.py`, `reqs.txt`, locales и формат ответа не тронуты.

### 4.0.1 Что реально запущено локально

- Запущен **реальный nmrshiftdb2 HOSE-предсказатель**, а не эвристика RadoniumAPI: `predictorc.jar` (13C) и `predictorh.jar` (1H) из SourceForge p/nmrshiftdb2/data, CSV внутри JAR датирован **2023-09-30**.
- Использованы CDK JAR-ы из SVN-дерева nmrshiftdb2 и JDK 21. Вспомогательный Java-класс `HosePredictor` и все PoC-скрипты находятся в `/tmp/opencode/nmr_poc`, **вне репозитория**.
- Вызов: RDKit генерирует molfile с 2D-координатами и явными H; CDK добавляет/нормализует H, детектирует ароматичность; `PredictionTool.predict(mol, atom, use3d, solvent)` возвращает `min/mean/max` для каждого атома.
- Проверка работоспособности: aspirin в CDCl3 дал 13C-линии `21.07, 169.94, 151.00, 123.78, 123.72, 123.72, 132.28, 123.12, 168.03` ppm по 1-based CDK-индексам.

### 4.0.2 Ретроспективный atom-level benchmark HOSE

Использованы те же 23 соединения и измеренные CML-спектры nmrshiftdb2, что и в Phase 2, но только с поддерживаемыми JAR-растворителями: CDCl3, CD3OD, DMSO-D6 и `Unreported`. Значение `mean` 비교лось с экспериментальным сдвигом; `min/max` использовались для coverage.

| Ядро | Молекул | Сигналов | MAE mean | RMSE mean | Медиана | Mean signed error | Coverage `[min,max]` | Средняя ширина интервала | Точное совпадение |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13C | 19 | 56 | **1.793** ppm | 3.460 ppm | 0.206 ppm | −0.820 ppm | 56/56 = 1.000 | 23.210 ppm | 25/56 |
| 1H | 12 | 29 | **0.332** ppm | 1.155 ppm | 0.000 ppm | −0.101 ppm | 26/29 = 0.897 | 3.252 ppm | 15/29 |

Стратификация:

| Ядро | Группа | n | MAE | Coverage |
|---|---|---:|---:|---:|
| 13C | Unreported | 24 | 1.015 | 24/24 |
| 13C | CDCl3 | 21 | 1.892 | 21/21 |
| 13C | DMSO-D6 | 11 | 3.299 | 11/11 |
| 13C | sp2/Ar | 25 | 3.300 | 25/25 |
| 13C | alkyl | 14 | 0.357 | 14/14 |
| 13C | C–X | 9 | 1.104 | 9/9 |
| 13C | C=O | 8 | 0.369 | 8/8 |
| 1H | CDCl3 | 19 | 0.461 | 16/19 |
| 1H | Unreported | 10 | 0.088 | 10/10 |
| 1H | alkyl-H | 15 | 0.531 | 14/15 |
| 1H | Ar-H | 8 | 0.182 | 7/8 |
| 1H | C–X–H | 6 | 0.037 | 5/6 |

**Критическая оговорка:** это **не честный независимый held-out test** для HOSE. JAR содержит HOSE-таблицу, собранную из nmrshiftdb2 до 2023-09-30; 25/56 точных 13C-совпадений и 15/29 точных 1H-совпадений указывают на вероятное попадание части этих структур/окружений в обучающую таблицу. Coverage 100% для 13C также не является показателем точности: интервалы очень широкие (средняя ширина 23.21 ppm). Для сравнения, на том же подмножестве эвристика RadoniumAPI дала midpoint MAE/RMSE **14.042 / 20.019 ppm** для 13C и **0.642 / 1.398 ppm** для 1H.

### 4.0.3 Atom mapping и граничные случаи

- Каноническая перестановка atom order: две разные SMILES-записи aspirin дают одинаковые 13C-предсказания по canonical ranks, `max|Δ| = 0`.
- implicit vs explicit H в входном molfile: 13C-предсказания после привязки к canonical ranks совпадают, `max|Δ| = 0`.
- Энантиомеры молочной кислоты `C[C@H](O)C(=O)O` / `C[C@@H](O)C(=O)O`: 13C и 1H предсказания совпадают, `max|Δ| = 0`; stereo-aware и standard HOSE на этой молекуле тоже совпали. Это sanity check, не валидация стереохимии на сложных случаях.
- Шесть эквивалентных ароматических протонов бензола получили одинаковый сдвиг `7.4663` ppm.
- В основном 1H-бенчмарке 1/29 сигнал помечен `ambiguous`; CML `atomRefs` для H остаются слабым местом и требуют явной диагностики при интеграции.
- Таутомеры, протонирование, магнитная неэквивалентность, temperature/pH и конформеры не проверены; для HOSE это известные ограничения метода.

### 4.0.4 Статусы кандидатов после Phase 4

| Кандидат | Статус | Обоснование |
|---|---|---|
| nmrshiftdb2 HOSE/JAR | **BENCHMARKED, not VERIFIED** | Реально запущен локально; atom-level output есть; бенчмарк ретроспективный с вероятной утечкой; лицензия AGPLv3 + database license требуют юридической проверки перед интеграцией. |
| NMRNet | **BLOCKED locally** | MIT-код, Zenodo data/weights под CC BY 4.0, но нет torch/ASE/sklearn/lmdb/GPU; weights.zip ~37.9 GB. Опубликованные метрики не воспроизведены. |
| GT-NMR | **BLOCKED legally** | Репозиторий без лицензии; paper CC BY-NC-ND 4.0 не даёт прав на код/модель/данные. Локальный PoC не выполнялся. |
| GIAO/DFT | **UNKNOWN locally** | Нет ORCA/PSI4/Gaussian; `/usr/bin/orca` — screen reader. Оставлено отдельным контрольным направлением. |

### 4.0.5 Исправление provenance метрик NMRNet

Ранее в отчёте фигурировали `0.020/0.262` ppm как «NMRNet history». Проверка показала:

- `1H MAE 0.020` / `13C MAE 0.262` — **QM9-NMR**, расчётные DFT-shieldings, split по DetaNet; **не экспериментальные nmrshiftdb2-спектры**. Источник: NMRNet paper, Fig. 2g и Methods (https://ar5iv.labs.arxiv.org/html/2408.15681; https://www.nature.com/articles/s43588-025-00783-z).
- На экспериментальном `nmrshiftdb2-2024` у NMRNet указаны `0.181/1.098` ppm MAE.
- `0.1709/0.9270` — NMRShiftDB2 atom-level loss в более поздней работе Jin et al. (arXiv:2601.18524), predefined benchmark split; `0.0559/0.5060` — ShiftDB-Lit molecule-level set MAE на 4:1 random split. Это не те же метрики и не та же задача.
- «4.8 million structures» в prediction history относится к self-supervised pre-training на Aflow/CSD/Materials Project, а не к QM9-NMR evaluation set.
- Вывод: сравнить NMRNet с HOSE по этим цифрам **нельзя**.

### 4.0.6 Лицензионный статус

- nmrshiftdb2 software / predictor code: **GNU AGPL v3.0** (`License.txt`); CDK: **LGPL 2.1** и другие third-party компоненты. Локальный некоммерческий PoC допустим с сохранением уведомлений.
- nmrshiftdb2 database/data: отдельная лицензия, производная от ODbL, с §4.5: software, зависящий от БД, должен быть под OSI-approved license. Текущий `LICENSE.md` проекта — кастомная **Personal & Educational Use License**, не очевидно OSI-approved; перед распространением CSV/интеграцией нужна юридическая проверка.
- HF-снимок `structure-epflai/nmrshiftdb2`: нет license tag и dataset card → **UNKNOWN/BLOCKED** для обучения до уточнения provenance.
- Third-party wrapper `jvansan/nmrshiftdb_predictors_app`: license **UNKNOWN** → не используется.
- GT-NMR: **нет лицензии** у кода/модели/данных; paper CC BY-NC-ND 4.0 не даёт прав на код/модель. **BLOCKED**.
- NMRNet: код MIT, Zenodo record 19142375 CC BY 4.0; юридически чище, но локально не запущен.

### Phase 4 verdict

Phase 4 выполнен не полностью: главное условие — **хотя бы один настоящий предсказатель запущен локально** — выполнено; сравнение на измеренных спектрах проведено. Но **held-out verification для HOSE не достигнута**: спектры взяты из той же БД, из которой собрана HOSE-таблица. Поэтому выбор модели **не утверждается**, Phase 5 не начинается. Для честного выбора нужен внешний atom-assigned experimental set, структуры которого не пересекаются с HOSE CSV.

## Stage NMR-REAL Phase 4.1 — External Experimental Benchmark

Отдельный этап, разрешённый после Phase 4. Цель — найти уже опубликованные экспериментальные данные, независимые от обучающей таблицы HOSE, и проверить реальную точность предсказателя. Лабораторные измерения, интеграция и Phase 5 **не выполнялись**. Все временные артефакты — в `/tmp/opencode/nmr_poc/phase_4_1/`.

**Итог Phase 4.1: `B — PARTIALLY VERIFIED`.** Внешний atom-assigned experimental benchmark (DELTA50) реально выполнен и посчитан, но подтверждено пересечение части atom environments с HOSE-таблицей. Поэтому это **не fully independent held-out benchmark**; статус `A` не присваивается. Phase 5 не начинался.

### 4.1.1 Фактическое содержимое HOSE CSV внутри JAR

Из `predictorc.jar` и `predictorh.jar` извлечены и побайтово зафиксированы:

| Артефакт | Размер | Дата в ZIP | SHA-256 |
|---|---:|---|---|
| `hose_13C.csv` | 141 MiB | 2023-09-30 | `060db9edc25efcb6e1d7b9ae7dc233d765a101572e03c2dd40b80d23b60ea257` |
| `hose_1H.csv` | 24 MiB | 2023-09-30 | `35c9ef9c701005e9a91e2c27d77519fcaf53e8f124e71ae2822e9c24abecd21a` |
| `HOSE_JAR_License.txt` | 32 KiB | 2015-07-04 | GNU AGPL v3.0 (лицензия софта) |

Формат строки (проверен парсингом всех строк и `javap` `PredictionTool`):

```text
<element>_<solvent>_<center>;<HOSE-code>_<min>_<avg>_<max>_<nValues>
```

В памяти это `Map<solvent, Map<"<center>;<HOSE-code>", ValueBean>>`. **В таблице нет molecule ID, spectrum ID, SMILES, InChIKey и accession number.** Поэтому прямое сравнение канонических SMILES внешнего набора с обучающими молекулами невозможно: доступен только уровень atom-environment ключа.

Точные счётчики:

| Ядро | Записей | Растворителей | Уникальных ключей | Крупнейшие растворители |
|---|---:|---:|---:|---|
| ¹³C | 1 721 704 | 48 | 1 721 704 | Unreported 1 372 216; CDCl3 188 207; CD3OD 43 702; DMSO-D6 40 690 |
| ¹H | 303 078 | 36 | 303 078 | Unreported 263 347; CDCl3 21 964; CD3OD 4 712; DMSO-D6 3 771 |

Наиболее частые center-префиксы ¹³C: `C-3` 535 708, `C-4` 523 605, `C-3-6` 320 869, `C-4-6` 104 916; все ¹H-записи используют `H-1`.

### 4.1.2 Правила сопоставления и проверки пересечений

`PredictionTool.predict()` генерирует stereo-aware extended HOSE code (`ExtendedHOSECodeGenerator`) и обычный HOSE code (`HOSECodeGenerator`), затем `generalPredict()` усекает код до 1–6 сфер, ищет запись сначала для заданного растворителя, затем `Unreported`; при отсутствии совпадения sphere уменьшается. `result[4]` — sphere, на которой найдена запись. Если ничего не найдено, возвращаются `-1`.

Для проверки пересечений написан `HoseOverlap.java`: он восстанавливает те же ключи и сообщает `exact_sphere` для каждого атома. Применение к 23 молекулам Phase 4 показало:

| Ядро | Атомов | Полное совпадение ключа (sphere 6) |
|---|---:|---:|
| ¹³C | 75 | 45 (0.600) |
| ¹H | 76 | 49 (0.645) |

Это прямое доказательство, что бенчмарк Phase 4 переиспользовал обучающие окружения и не является независимым.

### 4.1.3 Формулы метрик

- HOSE: ошибка точки `|p − x|`, где `p = mean`; MAE, RMSE, median — по этим ошибкам.
- HOSE интервал: `[min, max]`, ширина `hi − lo`, coverage — доля `lo ≤ x ≤ hi`.
- Эвристика: midpoint error `|(lo + hi)/2 − x|`; range-distance `max(0, lo − x, x − hi)`; coverage — доля попадания в диапазон.

Point MAE HOSE и range-distance эвристики — разные величины и не смешиваются.

### 4.1.4 Найденные источники и лицензии

| Источник | Доступ | ¹H / ¹³C | Atom-level assignment | Структуры | Растворитель | Лицензия | Решение |
|---|---|---|---|---|---|---|---|
| **DELTA50** (Cohen et al., Molecules 2023, 28, 2449, DOI `10.3390/molecules28062449`) | официальный SI ZIP 20 259 179 B; MagNET HDF5 47 212 B | да, 114 / 143 опубликованных сдвига | да, `H-#` / `C-#` в SI; в HDF5 — per-atom `experimental_shift` | в SI — рисунки и Cartesian coordinates; machine-readable SMILES отсутствует; восстановлено из 3D через RDKit | CDCl3 + 0.03% TMS, 298 K | статья CC BY 4.0; обёртка MagNET MIT; отдельная лицензия SI **UNKNOWN** | **использован** для atom-level benchmark |
| **NMRexp** (Sci Data 2025, DOI `10.1038/s41597-025-06245-5`, Zenodo record `17296666`) | parquet 661 MB / CSV 2.14 GB; скачан только range-read заголовка | да, 1 667 135 ¹H / 1 455 670 ¹³C из 3 372 987 записей | **нет**: `Atom_number`, `Atom_number_diff_env`, `Atom_number_abstract` — счётчики, а не индексы атомов | SMILES, извлечённый OCSR из SI PDF | `NMR_solvent`, ~89% CDCl3 | датасет CC BY 4.0; статья CC BY-NC-ND 4.0; права на исходные SI **UNKNOWN** | **BLOCKED** для atom-level теста; пригоден только для peak-list сравнения |
| **NP-MRD 2.0** (Wishart et al., NAR 2025, DOI `10.1093/nar/gkae1067`; первая версия DOI `10.1093/nar/gkab1052`) | по статье — open/free download page, CSV/JSON/XML/nmrML/SDF/JCampDX; **`https://np-mrd.org` вернул HTTP 502** из этого окружения, raw-файлы не скачивались | да: 19 045 experimental spectra для ~3 700 NPs; 594 ¹H и 524 ¹³C assignment-набора; 416 405 simulated и 5 043 694 predicted spectra — не использовать как experimental | nmrML/assignment tables; наличие curator-проверенных assignment заявлено, но корректность каждого atom-level assignment не проверялась локально | SMILES, SDF, MOL, PDB, InChI, InChIKey; 281 859 структур | сообщается в интерфейсе/nmrML; фильтры по растворителю и типу assignment | данные **CC BY-NC 4.0**; статья 2025 **CC BY-NC 4.0** (статья 2022 CC BY 4.0) | **UNKNOWN/BLOCKED локально**: сайт недоступен, большие выгрузки не оценены по размеру; overlap не проверен |
| **nmrshiftdb2-2024** (Xu et al., Nat Comput Sci 2025, DOI `10.1038/s43588-025-00783-z`, Zenodo `13317524`) | `data.zip` ~1.03 GB; не скачивался | experimental nmrshiftdb2-2024, но тот же источник, что и локальная HOSE-таблица | да, atom-level | да | да | Zenodo CC BY 4.0 | **не independent**: общий provenance с HOSE; в Phase 4.1 не используется |
| **NMReXP GitHub `imasenHF/nmrexp`** | — | — | — | — | — | — | не официальный репозиторий набора, не используется |

DELTA50 скачан **2026-12-01**. Локальные контрольные суммы: SI ZIP `7d43142fd7bdff0cfc12287e43e029a1de7cc7ac117b135551f0b574f10eedcb`, HDF5 `c4a4b5e42fdd2e1f07d0e98bddf4f22cdab7edd9d5d99c728e2a42f082671e2a`. HDF5 содержит AIMNet2-геометрии и experimental shifts, отображённые на тот же atom order; структуры восстановлены `rdDetermineBonds`, формулы всех 50 соединений совпали с названиями.

NP-MRD проверен по первичным публикациям **2026-12-01**: `https://np-mrd.org` в этом окружении отвечает `HTTP 502`, поэтому локальная выгрузка, оценка размера файлов и проверка пересечений не выполнялись. NMRexp: прочитан только range-read заголовка CSV (0–3000 bytes), большие parquet/CSV не скачивались. NMReXP GitHub `imasenHF/nmrexp` — не официальный репозиторий набора.

Первичные ссылки Phase 4.1:

- DELTA50: [paper DOI 10.3390/molecules28062449](https://doi.org/10.3390/molecules28062449), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC10051451/), [official SI ZIP](https://mdpi-res.com/d_attachment/molecules/molecules-28-02449/article_deploy/molecules-28-02449-s001.zip), [MagNET HDF5](https://raw.githubusercontent.com/ekwan/MagNET/main/data/delta50/delta50.hdf5).
- NMRexp: [paper DOI 10.1038/s41597-025-06245-5](https://doi.org/10.1038/s41597-025-06245-5), [Zenodo 17296666](https://zenodo.org/records/17296666).
- NP-MRD: [NP-MRD 2025 DOI 10.1093/nar/gkae1067](https://doi.org/10.1093/nar/gkae1067), [PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC11701588/), [NP-MRD 2022 DOI 10.1093/nar/gkab1052](https://doi.org/10.1093/nar/gkab1052).
- nmrshiftdb2-2024 benchmark: [paper DOI 10.1038/s43588-025-00783-z](https://doi.org/10.1038/s43588-025-00783-z), [Zenodo 13317524](https://zenodo.org/records/13317524).

### 4.1.5 Проверка пересечений DELTA50 с HOSE

Проверены уровни:

1. **Canonical isomeric SMILES / InChIKey** — **UNKNOWN**: HOSE CSV не содержит ни SMILES, ни InChIKey, ни molecule/spectrum ID. Прямое сравнение molecular identity невозможно.
2. **Нормализованные структуры** — частично: ключ HOSE является нормализованным atom-environment кодом, поэтому использован уровень 5.
3. **Atom-environment keys** — выполнено для каждого атома: `HoseBatch` восстанавливает ключи, которые реально использует `PredictionTool`, и сообщает sphere совпадения.
4. **Совпадение экспериментальных значений** — выполнено: для atom-группы с sphere 6 сравнивались `exact_avg` из таблицы и экспериментальный сдвиг DELTA50 (допуск 0.011 ppm).

| Ядро | Групп с предсказанием | CONFIRMED_OVERLAP | POSSIBLE_OVERLAP | NO_DETECTED_OVERLAP |
|---|---:|---:|---:|---:|
| ¹³C | 141 | 6 | 91 | 44 |
| ¹H | 111 | 12 | 14 | 85 |

Примеры подтверждённого пересечения: ацетон ¹H `2.17` ppm против tabular `2.15 / 2.17 / 2.20`; methyl t-butyl ether `1.19` и `3.21` ppm против `1.19 / 1.19 / 1.19` и `3.22 / 3.22 / 3.22`; cyclohexanone ¹³C `42.00` против `42.00 / 42.00 / 42.00`. Для ¹³C 89/132 пригодных групп имели полное совпадение ключа sphere 6, для ¹H — 24/100.

**Вывод:** DELTA50 **не является независимым** от HOSE на уровне atom environments: часть common molecules попали в обучающую таблицу. Статус независимости — **PARTIALLY VERIFIED**, не `NO_DETECTED_OVERLAP`.

Сводка категорий по всем рассмотренным источникам:

| Источник | Уровень SMILES/InChIKey | Уровень atom-environment / значений | Категория | Пояснение |
|---|---|---|---|---|
| Спектры Phase 4 из nmrshiftdb2 | ID есть в исходных CML, но в HOSE CSV их нет | 45/75 ¹³C и 49/76 ¹H atom'ов — точный ключ sphere 6 | **CONFIRMED_OVERLAP** | прямая утечка окружений в обучающую таблицу |
| DELTA50 | **UNKNOWN** (в HOSE CSV нет молекулярных идентификаторов) | 6/141 ¹³C и 12/111 ¹H групп с точным ключом и совпадением `exact_avg`; остальные — POSSIBLE/NO_DETECTED | **PARTIALLY VERIFIED** | внешний источниковый набор, но часть окружений уже представлена в HOSE |
| NMRexp | **UNKNOWN** (SMILES есть, но CSV HOSE без SMILES/InChIKey; raw-набор не загружен) | **UNKNOWN**; нет atom-level assignment | **POSSIBLE_OVERLAP / UNKNOWN** | литературные SI могут пересекаться с nmrshiftdb2; без добавления assignment проверка невозможна |
| NP-MRD | **UNKNOWN** (сайт `HTTP 502`, выгрузки нет) | **UNKNOWN** | **UNKNOWN** | raw access описан в статье, но локально не подтверждён |
| nmrshiftdb2-2024 | совпадает по происхождению | не проверялось локально | **CONFIRMED_OVERLAP по provenance** | тот же источник, из которого собрана HOSE-таблица; не является внешним эталоном |

`NO_DETECTED_OVERLAP` ни для одного набора не означает математически доказанное отсутствие утечки: HOSE CSV хранит только solvent + atom-environment key.

### 4.1.6 Методика benchmark на DELTA50

- Использованы только экспериментальные сдвиги из HDF5 (происхождение — DELTA50; выборочно сверены с официальным SI PDF, включая все крупные ошибки и технические исключения).
- Все 50 молекул в CDCl3 — поддерживаемый растворитель JAR; исключений по растворителю нет.
- DELTA50 публикует 114 ¹H и 143 ¹³C сдвига; в HDF5 для всех атомов даны per-atom assignment (342 H, 221 C). После группировки по canonical ranks (`breakTies=False`) получено 112 ¹H- и 142 ¹³C-группы; группы с разбросом эксперимента >0.01 ppm исключены как ambiguous.
- HOSE: `min/mean/max` агрегировались по атомам группы; точка — среднее `mean`, интервал — `[min(min), max(max)]`.
- Эвристика: ¹³C — `atom_idx` из `estimate_nmr`, ¹H — group-range из той же логики, что и в эндпоинте; сравнение на тех же группах.
- Исключения: fluorobenzene atom 7 (¹³C) и atom 12 (¹H) — `NoSuchElementException` внутри `ExtendedHOSECodeGenerator`; 9 групп ¹³C и 11 групп ¹H — ambiguous experimental assignments (ограниченное вращение в амидах, ароматические пары и т.п.).

### 4.1.7 Результаты benchmark (DELTA50, внешний набор)

| Ядро | Исходных групп | Пригодных | Исключено ambiguous | Исключено no-match | HOSE MAE | RMSE | Медиана | Coverage | Средняя ширина | Выбросы |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ¹³C | 142 | 132 | 9 | 1 | **3.136 ppm** | 7.235 | 0.550 | 41/132 (0.311) | 16.763 ppm | 24 с ошибкой >5 ppm |
| ¹H | 112 | 100 | 11 | 1 | **0.268 ppm** | 0.445 | 0.123 | 65/100 (0.650) | 3.459 ppm | 19 с ошибкой >0.5 ppm |

Mean signed error: ¹³C `−1.046 ppm`, ¹H `+0.015 ppm`.

Сравнение с эвристикой на тех же сигналах:

| Ядро | n | Эвристика midpoint MAE | Эвристика range-distance MAE | Эвристика coverage | HOSE point MAE |
|---|---:|---:|---:|---:|---:|
| ¹³C | 124 | 15.867 ppm | 5.248 ppm | 86/124 (0.694) | 3.136 ppm (на 132 группах) |
| ¹H | 91 | 1.118 ppm | 0.839 ppm | 32/91 (0.352) | 0.268 ppm (на 100 группах) |

Point MAE HOSE и range-distance эвристики не смешиваются; coverage интервалов тоже не эквивалентны (у эвристики — фиксированные ranges, у HOSE — `[min,max]` обучающих значений).

Per-class (HOSE, пригодные группы):

| Ядро | Класс | n | MAE | Coverage |
|---|---|---:|---:|---:|
| ¹³C | alkyl/alkene | 67 | 2.227 | 15/67 |
| ¹³C | sp2/Ar | 29 | 4.431 | 18/29 |
| ¹³C | C–X | 22 | 3.998 | 5/22 |
| ¹³C | C=O | 14 | 3.452 | 3/14 |
| ¹H | alkyl-H | 42 | 0.259 | 29/42 |
| ¹H | Ar-H | 25 | 0.340 | 19/25 |
| ¹H | C–X–H | 18 | 0.338 | 12/18 |
| ¹H | alpha-C=O | 15 | 0.093 | 5/15 |
| ¹H | X-H | 6 | 0.256 | 3/6 |

Распределение ошибок: ¹³C `≤1 ppm` 82, `(1,2]` 16, `(2,5]` 10, `>5` 24; ¹H `≤0.1` 44, `(0.1,0.2]` 17, `(0.2,0.5]` 20, `>0.5` 19.

### 4.1.8 Анализ крупнейших ошибок

| Соединение | Ядро | Эксперимент | HOSE | Sphere | Диагноз |
|---|---|---:|---:|---:|---|
| norbornadiene | ¹³C | 75.32 | 35.592 | 2 | Atom numbering совпадает с SI PDF (C1 = 75.32); полного ключа нет, HOSE использует sphere 2. Стереохимия не причина: R/S-проверка Phase 4 уже показала инвариантность. |
| cyclopropane | ¹³C | −3.15 | 30.389 | 1 | Значение подтверждено SI PDF (C1–C3 = −3.15); напряжённое кольцо отсутствует в таблице, fallback sphere 1 даёт типичный alkyl ~30 ppm. |
| nitromethane | ¹³C | 62.49 | 36.559 | 1 | SI PDF C1 = 62.49; нитро-группа корректно представлена `[N+](=O)[O-]`, но полного окружения нет. |
| 2-methyl-2-nitropropane | ¹³C | 85.06 | 60.825 | 1 | SI PDF C2 = 85.06; та же причина — fallback. |
| nitroethane | ¹³C | 70.47 | 48.818 | 1 | SI PDF C2 = 70.47; fallback. |
| cyclobutanone | ¹³C | 9.71 | 30.389 | 1 | SI PDF C5 = 9.71 (не опечатка); fallback sphere 1. |
| isoxazole | ¹³C | 103.47 | 123.719 | 1 | SI PDF C2 = 103.47; гетероароматический ключ отсутствует. |
| cyclopropane | ¹H | 0.250 | 2.085 | 2 | SI PDF H4–H9 = 0.25; все 6 протонов сгруппированы корректно; причина — отсутствие полного ключа. |

Экспериментальные значения **не изменялись**; неудобные результаты не удалялись. Единственные исключения — задокументированные ambiguous-группы и технический `NoSuchElementException`.

### 4.1.9 Ограничения Phase 4.1

- HOSE CSV не содержит molecule/spectrum ID, SMILES или InChIKey; проверка molecular identity и `NO_DETECTED_OVERLAP` принципиально ограничены уровнем atom-environment.
- DELTA50 — 50 малых молекул только из первых двух строк таблицы, только CDCl3/TMS; это не репрезентативная выборка по природным продуктам, солям, таутомерам и протонированным формам.
- Официальный SI DELTA50 не имеет machine-readable SMILES; структуры восстановлены из MagNET/AIMNet2-геометрий. Для 47/50 молекул авторская нумерация MagNET совпадает напрямую, для трёх используется symmetry fallback; крупнейшие ошибки сверены с SI PDF вручную.
- `experimental_shift` в MagNET HDF5 — это published experimental shifts, но сам HDF5 — переупаковка с пересчитанными геометриями;atom order проверен на конкретных соединениях, а не независимо для всех 50.
- Внутри HOSE/JAR остаются технические сбои CDK на atom environment фторбензола; две группы исключены с причиной, не imputed.
- Эвристика сравнивается на подмножестве, где она вернула prediction (124 ¹³C и 91 ¹H группа), тогда как HOSE — на 132 и 100 группах; таблица это явно показывает.
- NMRexp и NP-MRD не вошли в atom-level benchmark: первый не имеет atom-index assignment и требует больших загрузок, второй был недоступен (`HTTP 502`) и требует оценки лицензии/размера выгрузки.
- Лицензия HOSE-софта AGPLv3 и database license требуют юридической проверки перед любой интеграцией; Phase 4.1 не меняет этот вывод.

## Stage NMR-REAL Phase 4.2 — HOSE Quality Audit (provenance, mapping, intervals)

Phase 4.2 отвечает не на вопрос «насколько точен predictor в среднем», а на вопрос **откуда именно взялось каждое число**: из полного HOSE-ключа запрошенного растворителя, из reduced sphere, из карты `Unreported` или значение не получено вовсе. Phase 4.2 не интегрирует HOSE в RadoniumAPI, не меняет `rdkit_router.py`, NMR API, JSON schema, `reqs.txt`, production-зависимости и expected values, не переносит Java predictor в production, не добавляет endpoints и не начинает Phase 5. Все артефакты — только в `/tmp/opencode/nmr_poc/phase_4_2/`.

### 4.2.1 Точная реконструкция lookup и проверка по реальному коду

Lookup восстановлен по bytecode `PredictionTool.predict` / `generalPredict` (`PredictionTool.javap.txt`, `PredictionTool.lv.txt`), а не по прежней приблизительной модели из `METHODOLOGY.md`:

- при явном растворителе сначала ищется extended-ключ, затем standard-ключ в карте растворителя только для spheres 6…4;
- если совпадения нет, на sphere 3 происходит рекурсивный вызов с `usesolvent=false`, и поиск идёт в карте `Unreported` для spheres 6…1;
- если не найдено ничего, возвращается `-1`; отдельного hardcoded default-value fallback в коде нет.

Реконструкция сверена с фактическим `predict` на всех строках: `used_sphere == match_sphere` и `mean == match_avg` для **220/220** предсказаний ¹³C и **345/345** ¹H. Это делает дальнейшую атрибуцию доверенной, но только для локального harness и DELTA50.

Существенно: **ни один** найденный ключ не был extended/stereo (`match_type=STD` для 220/220 и 345/345). То есть 3D/stereo-ветка на DELTA50 не сработала ни разу; различия `use3d=true/false` отсутствуют (см. 4.2.7).

### 4.2.2 Atom mapping audit

Для каждой из 50 молекул проверялись: порядок атомов HDF5, восстановленный molfile/RDKit, порядок CDK после `AtomUtils.addAndPlaceHydrogens`, координаты SI, per-atom experimental shifts SI↔HDF5, H→heavy parent по геометрии SI, а также уникальность SI-кандидата по элементному составу, имени и сдвигам. SI `C-#` attachment labels как индексы **не использовались** — они относятся к другой нумерации.

| Статус | Молекул | Что это значит |
|---|---:|---|
| `PROVEN` | 44 | Однозначный 1:1 mapping HDF5 ↔ CDK ↔ SI, подтверждённый сдвигами/геометрией |
| `AMBIGUOUS` | 6 | Mapping не доказан; молекула исключена из strict benchmark с причиной |

`AMBIGUOUS` и причины:

| # | Соединение | Причина |
|---:|---|---|
| 0 | 1,2-pyrazine | В SI нет соединения с совпадающим элементным составом (9 атомов против 10 в HDF5) |
| 10 | anisole | 6 несовпадений per-atom SI↔HDF5 (симметрийно переставленные ароматические пары) |
| 15 | cyclohexane | SI-кандидат с той же формулой C₆H₁₂ — другое соединение; 18 shift mismatches, 9 H-parent mismatches |
| 18 | cyclopentane | 1 несовпадение H-parent по геометрии SI |
| 33 | n-methylpyrrolidine | 8 несовпадений H-parent по геометрии SI |
| 41 | propionitrile | 4 shift mismatches и 3 H-parent mismatches |

Нитросоединения (`nitrobenzene`, `nitroethane`, `nitromethane`, `2-methyl-2-nitropropane`) помечены `PROVEN` с оговоркой: CDK добавляет один лишний H в конец, но исходные HDF5-индексы сохраняются, поэтому измеряемые атомы сопоставляются 1:1; лишний H не имеет experimental shift и в benchmark не входит. Это же объясняет 346 обработанных CDK протонов при 342 assigned H в HDF5.

Итог: **44/50 PROVEN** — достаточная, но не полная база. Шесть молекул (15 групп ¹³C и 13 групп ¹H) исключены из strict-сравнения; их нельзя считать проверенными.

### 4.2.3 Откуда реально берутся предсказания

Классификация по фактическому коду, а не по эвристике:

- `FULL_HOSE` — совпадение в карте **запрошенного растворителя** на sphere 6;
- `REDUCED_SPHERE` — совпадение в карте запрошенного растворителя на sphere < 6;
- `FALLBACK` — совпадение в карте `Unreported` (любая сфера); это **не выдуманное default-значение**, а реальная запись HOSE-базы для окружений без указанного растворителя;
- `NO_PREDICTION` — `-1`/sphere `-1`;
- `ERROR` — исключение CDK/predictor.

| Ядро | Всего атомов | Предсказаний | Ошибок | `FULL_HOSE` (растворитель, sph 6) | `REDUCED` (растворитель) | `FALLBACK` (`Unreported`) |
|---|---:|---:|---:|---:|---:|---:|
| ¹³C | 221 | 220 (99.5%) | 1 | 22 (10.0%) | 0 | 198 (90.0%) |
| ¹H | 342 assigned; CDK 346 | 345 | 1 | 53 (15.4%) | 49 (14.2%) | 243 (70.4%) |

Разбивка `FALLBACK` по сферам:

| Ядро | sphere 1 | sphere 2 | sphere 3 | sphere 4 | sphere 6 |
|---|---:|---:|---:|---:|---:|
| ¹³C (`Unreported`, 198) | 36 | 32 | 9 | 0 | 121 |
| ¹H (`Unreported`, 243) | 0 | 47 | 129 | 43 | 24 |

| Ядро | `Chloroform-D1 (CDCl3)` | `Unreported` |
|---|---:|---:|
| ¹³C | 22 | 198 |
| ¹H | 102 | 243 |

**Главный ответ Phase 4.2:** только **10.0%** ¹³C- и **15.4%** ¹H-предсказаний получены из полного HOSE-ключа запрошенного растворителя. Ещё **0%** и **14.2%** — reduced sphere в карте растворителя. Остальные **90.0%** и **70.4%** — совпадения в `Unreported`, причём у ¹³C 55.0% всех предсказаний всё ещё имеют sphere 6, но из generic-карты, а 35.0% — reduced sphere 1–3. Следовательно, высокие aggregate-метрики Phase 4.1 в основном описывают `Unreported`/reduced-ветку, а не «обученную таблицу CDCl3 на полном окружении». Это не отменяет валидность HOSE как базы, но запрещает выдавать aggregate MAE за качество solvent-specific full-HOSE.

HOSE здесь — не выдуманная эвристика: использованные ключи физически присутствуют в `nmrshiftdb.csv` внутри JAR. Проверено выборочно: ключ cyclobutanone ¹H `H-1;C(HCC/HHC,=O&/HH&,)//` найден в строке `H_Chloroform-D1 (CDCl3)_..._3.08_3.08_3.08_2`, что совпало с prediction `3.08`; ключ methyl acetate ¹³C `C-3;=OCO(,HHH,C/HHH/)//` найден в строке `C_Chloroform-D1 (CDCl3)_..._171.1_171.1_171.1_2`, что совпало с prediction `171.1`. `pyOpenMS` при этом не является альтернативой: это библиотека масс-спектрометрии (m/z, изотопы, peak picking), а не предсказания ¹H/¹³C chemical shifts; в этой работе она не используется.

### 4.2.4 Strict pairwise benchmark HOSE vs эвристика

Сравнение только на пересечении: `PROVEN` mapping + однозначный experimental signal + есть HOSE + есть heuristic. HOSE-точка — `mean`; эвристика — **midpoint** её range. Range-distance эвристики с point-MAE HOSE не смешивается.

| Ядро | Групп | Соединений | HOSE MAE | HOSE RMSE | HOSE медиана | HOSE bias | Эврист. midpoint MAE | Эврист. RMSE | Эврист. медиана | Эврист. bias | HOSE coverage | Эврист. coverage | HOSE wins / ties / эврист. wins |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ¹³C | 109 | 42 | **3.423** | 7.878 | 0.530 | −1.106 | 15.598 | 24.070 | 8.810 | −3.245 | 30/109 | 74/109 | 96 / 1 / 12 |
| ¹H | 79 | 41 | **0.268** | 0.460 | 0.110 | −0.010 | 1.205 | 1.912 | 0.610 | −0.972 | 47/79 | 24/79 | 68 / 0 / 11 |

Средняя ширина: ¹³C HOSE 16.717 ppm против эвристики 36.009 ppm; ¹H 3.308 ppm против 0.730 ppm.

Исключения из strict (по 33 группы на ядро): ¹³C — 15 ambiguous mapping, 9 ambiguous signal assignment, 1 нет HOSE-референса, 8 эвристика не дала prediction; ¹H — 13 / 10 / 1 / 9. Это объясняет, почему n strict (109/79) меньше «пригодных» Phase 4.1 (132/100).

Файлы строк: `strict_benchmark_rows.json` / `.tsv`; в каждой строке сохранены `compound_id`, `compound`, `smiles`, `nucleus`, `atom_ids`, исходный `signal`, `hose_mean/min/max`, фактические `hose_spheres`/`hose_maps` из audit, `category`, `heuristic_midpoint/range`, ошибки, coverage и chemical class.

### 4.2.5 Категории и связь с точностью

Strict-подмножество по фактической категории:

| Ядро | Категория | n | MAE | Coverage | Средняя ширина |
|---|---|---:|---:|---:|---:|
| ¹³C | `FULL_HOSE` | 11 | **0.256** | 2/11 | 0.03 ppm |
| ¹³C | `FALLBACK` | 98 | 3.779 | 28/98 | 18.59 ppm |
| ¹H | `FULL_HOSE` | 13 | **0.027** | 2/13 | 0.004 ppm |
| ¹H | `REDUCED_SPHERE` | 8 | 0.122 | 3/8 | 0.388 ppm |
| ¹H | `FALLBACK` | 58 | 0.342 | 42/58 | 4.451 ppm |

Распределение ошибок: ¹³C `FULL_HOSE` — 10/11 ≤1 ppm, максимум <2 ppm; `FALLBACK` — 61 ≤1 ppm, 11 (1,2], 3 (2,5], 22 >5 ppm. ¹H `FULL_HOSE` — 12/13 ≤0.1 ppm; `REDUCED` — 3 ≤0.1, 4 (0.1,0.2], 1 (0.2,0.5]; `FALLBACK` — 19 ≤0.1, 7 (0.1,0.2], 18 (0.2,0.5], 13 >0.5 ppm.

По всем группам (не только strict): ¹³C `FALLBACK` 127, `FULL_HOSE` 14, `ERROR` 1; ¹H `FALLBACK` 83, `FULL_HOSE` 13, `REDUCED_SPHERE` 15, `ERROR` 1. Ни одного `NO_PREDICTION` на DELTA50 не возникло.

Вывод: полный solvent-specific HOSE-ключ действительно точен (¹³C MAE 0.256, ¹H 0.027), но он покрывает лишь малую долю молекул. Aggregate MAE определяется `FALLBACK`/reduced-веткой, где ошибки на порядок больше (нитро-, напряжённые, гетероароматические окружения).

### 4.2.6 Специальные молекулы

| Соединение | Mapping | ¹³C категория | ¹H категория | Наблюдение |
|---|---|---|---|---|
| cyclopropane | PROVEN | `FALLBACK` sph 1 | `FALLBACK` sph 2 | ¹³C MAE 33.54 ppm; exp −3.15, mean 30.39 |
| norbornadiene | PROVEN | `FALLBACK` sph 1–3 | `FALLBACK` sph 2–4 | ¹³C C1 ошибка −39.73 ppm; stereo-ключ не помог |
| nitromethane | PROVEN* | `FALLBACK` sph 1 | `FALLBACK` sph 2 | ¹³C exp 62.49, mean 36.56 |
| nitroethane | PROVEN* | `FALLBACK` sph 1–2 | `FALLBACK` sph 2–3 | ¹³C C2 exp 70.47, mean 48.82 |
| 2-methyl-2-nitropropane | PROVEN* | `FALLBACK` sph 1–2 | `FALLBACK` sph 3 | ¹³C C2 exp 85.06, mean 60.83 |
| cyclobutanone | PROVEN | `FALLBACK` sph 1/6 | **`FULL_HOSE` sph 6** (4H) + `FALLBACK` sph 2 (2H) | единственный из списка с реальным solvent-specific full HOSE |
| isoxazole | PROVEN | `FALLBACK` sph 1/6 | `FALLBACK` sph 2–3 | C2 exp 103.47, mean 123.72 |
| fluorobenzene | PROVEN | `FALLBACK` sph 1–2 + **ERROR** atom 7 | `FALLBACK` sph 2–3 + **ERROR** atom 12 | `NoSuchElementException`, не imputed |

\* PROVEN с оговоркой о добавленном CDK-протоне (см. 4.2.2).

Ключевой факт: даже там, где `used_sphere=6`, это в основном `Unreported`, а не CDCl3 (isoxazole C1/C3, cyclobutanone C3/C4). Поэтому «sphere 6» сам по себе не означает «полный solvent-specific ключ».

### 4.2.7 Химические классы

Классы назначались по родительскому тяжёлому атому для протонов; группа может иметь несколько тегов, поэтому суммы n превышают число групп. Малое n помечено как `STATISTICALLY_INSUFFICIENT`; классы не объединялись искусственно.

| Ядро | Класс | n | MAE | Coverage | Средняя ширина | Статус |
|---|---|---:|---:|---:|---:|---|
| ¹³C | alkyl | 56 | 1.389 | 9/56 | 4.17 | OK |
| ¹³C | alkene | 10 | 0.697 | 0/10 | 0.00 | OK |
| ¹³C | aromatic | 20 | 5.276 | 14/20 | 43.95 | OK |
| ¹³C | heteroaromatic | 10 | 5.070 | 5/10 | 21.02 | OK |
| ¹³C | carbonyl | 14 | 3.452 | 3/14 | 14.79 | OK |
| ¹³C | strained_ring | 7 | 11.033 | 3/7 | 58.39 | INSUFFICIENT |
| ¹³C | nitro | 4 | 19.615 | 3/4 | 62.83 | INSUFFICIENT |
| ¹³C | halogenated | 1 | 6.933 | 1/1 | 40.70 | INSUFFICIENT |
| ¹H | alkyl | 52 | 0.238 | 31/52 | 1.97 | OK |
| ¹H | aromatic | 16 | 0.347 | 11/16 | 8.78 | OK |
| ¹H | heteroaromatic | 10 | 0.394 | 5/10 | 5.14 | OK |
| ¹H | alkene | 7 | 0.140 | 2/7 | 0.52 | INSUFFICIENT |
| ¹H | carbonyl | 2 | 0.107 | 1/2 | 1.60 | INSUFFICIENT |
| ¹H | nitro | 2 | 1.018 | 2/2 | 5.74 | INSUFFICIENT |

Наблюдения: ¹³C alkyl/alkene заметно точнее ароматики и гетероароматики; нитро- и напряжённые кольца — худшие классы, но выборки малы. Для ¹H основной массив — alkyl/aromatic/heteroaromatic; остальные классы статистически недостаточны.

### 4.2.8 Интервалы HOSE: ширина, coverage и ошибка

Важно: **coverage не является метрикой точности**. Широкий интервал легко «покрывает» эксперимент при плохом `mean`; узкий/нулевой интервал может быть точным, но формально «не покрывать» из-за точного сравнения.

| Ядро | n | Средняя ширина | Медиана ширины | Нулевая ширина | Положительная ширина | Медиана положительной | Coverage | MAE покрытых | MAE непокрытых | MAE широких | MAE узких | Mean ошибся, но exp в интервале |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| ¹³C | 109 | 16.717 | 0.000 | 74 | 35 | 40.70 | 30/109 (27.5%) | 7.372 | **1.924** | 12.979 | 6.402 | **23** |
| ¹H | 79 | 3.308 | 1.522 | 30 | 49 | 2.70 | 47/79 (59.5%) | 0.368 | **0.121** | 0.524 | 0.265 | **12** |

Парадокс coverage виден прямо: у ¹³C MAE «покрытых» (7.372) хуже, чем «непокрытых» (1.924), потому что 74 нулевых интервала — это одиночные референсные значения; совпадение с ними маловероятно, а промах мал. У ¹H та же картина: 0.368 против 0.121.

Примеры «mean ошибается, но эксперимент в интервале»: 2-methyl-2-nitropropane C2 (exp 85.06, mean 60.83, [28.4, 105.1]); nitroethane C2 (70.47, 48.82, [18.2, 88.6]); cyclobutanone C5 (9.71, 30.39, [−1.79, 104.98]); isoxazole C2 (103.47, 123.72, [67.91, 158.5]).

Слишком широкие и потому бесполезные интервалы: toluene C3 width 130.2 ppm, cyclobutanone C5 106.77 ppm, cyclopropane C1–C3 106.77 ppm, norbornadiene C2/C3 103.78 ppm; для ¹H — benzene/fluorobenzene/isoxazole/pyridine `[−8.97, 11.91]` width 20.88 ppm. Такие интервалы нельзя выдавать как «точность»; это лишь диапазон обучающих значений.

### 4.2.9 Воспроизводимость

Проверены: повторный запуск, `use3d=false`, обратный порядок атомов (с пересчётом индексов), canonical vs non-canonical SMILES, implicit vs explicit H при генерации molfile.

| Вариант | ¹³C | ¹H |
|---|---|---|
| Точный повтор | 0/220 различий | 0/345 |
| `use3d=false` | 0/220 | 0/345 |
| Обратный порядок атомов (после mapping) | 0/220 | 0/345* |
| Canonical SMILES (по canonical heavy-atom groups) | 0/140 групп | 0/110 групп |
| Non-canonical SMILES | 0/140 | 0/110 |

\* 4 записи в варианте — добавленные CDK протоны нитросоединений без исходного counterpart; на исходных атомах различий 0.

Причины различий не обнаружены: результат детерминирован, инвариантен к порядку атомов и способу записи SMILES в пределах проверенных вариантов. Совпадение `use3d` объясняется тем, что все найденные ключи — standard, extended/stereo не матчится. Это не доказывает инвариантность для всех возможных структур, протонирования, таутомеров и растворителей.

### 4.2.10 Отказы и отказные режимы

| Сценарий | Поведение | Оценка |
|---|---|---|
| Неподдерживаемый растворитель (`NOT_A_SOLVENT`) | `CDKException` на каждом атоме, значения нет | Корректный явный отказ |
| Изолированный атом C без связей | Возвращает `−2.09` (sphere 6, `Unreported`) | **Опасно**: нет сигнала «нет окружения» |
| Заряженный метил-катион | То же `−2.09` (`Unreported`, sphere 6) | Заряд не отражён standard HOSE-кодом |
| Пентавалентный углерод | `−1`, sphere `−1` | Корректный `NO_PREDICTION` |
| Неизвестный элемент `Xx` отдельно | Читается, но C/H-атомов нет | Отказ не про prediction |
| `Xx`, связанный с C | `NullPointerException` (`IIsotope.getMassNumber` is null) | Аварийный отказ, не числовой fallback |
| Обрезанный/некорректный molfile | `NullPointerException` в reader | Аварийный отказ |
| C40-алкан (122 атома) | 40/40 C предсказаны, sphere 6/2 | Не отказывает; ограничение по размеру не проверено исчерпывающе |
| Метан в `Unreported` | `−2.09`, sphere 6 | Численное значение без химического смысла |

Отсутствие prediction **не заменялось** выдуманным значением ни в одном отчёте.

### 4.2.11 Ограничения Phase 4.2

- Fully independent benchmark по-прежнему **BLOCKED**: HOSE CSV не содержит molecule ID/SMILES/InChIKey, а пересечение DELTA50 с HOSE подтверждено на уровне окружений. Phase 4.2 уточняет provenance, но не доказывает независимость.
- Atom mapping доказан для 44/50 молекул; 6 молекул исключены. Для нитросоединений mapping `PROVEN` с оговоркой о добавленном CDK-протоне.
- Strict n мал (109 ¹³C / 79 ¹H групп), особенно для нитро-, напряжённых и галогенированных классов; классовые выводы — предварительные.
- DELTA50 — 50 малых молекул, только CDCl3/TMS; нет солей, природных продуктов, таутомеров, протонированных форм, больших молекул.
- Проверены только четыре поддерживаемых harness растворителя; остальные растворители JAR не тестировались.
- Failure-пробы локальные и синтетические; они показывают поведение конкретного JAR, а не гарантию для всех входов.
- Лицензии HOSE/JAR (AGPLv3 + database license) остаются нерешёнными; Phase 4.2 не даёт права на интеграцию.

### 4.2.12 Статус Phase 4.2

- Точная реконструкция lookup: **VERIFIED** для локального harness (220/220, 345/345).
- Atom mapping: **PARTIALLY VERIFIED** (44/50 PROVEN; 6 исключены).
- Provenance-доли: **VERIFIED** для DELTA50, но не обобщаются на другие наборы.
- Strict pairwise benchmark: **VERIFIED** на данном подмножестве; выводы ограничены n и классами.
- Классификация категорий: механизм **VERIFIED**; семантика `FALLBACK` = `Unreported`-карта, а не default-value.
- Спецслучаи: **VERIFIED** для перечисленных 8 соединений.
- Классы: **PARTIALLY VERIFIED** (малые выборки).
- Интервалы: **VERIFIED** описательно; coverage не используется как метрика точности.
- Воспроизводимость: **VERIFIED** для проверенных вариантов, не для всех возможных структур.
- Отказы: **PARTIALLY VERIFIED**; обнаружен числовой `−2.09` для изолированного атома/заряда.
- Независимость и лицензии: **BLOCKED / UNKNOWN**.
- Общий статус Phase 4.2: **B — PARTIALLY VERIFIED**. Это не `VERIFIED` всего predictor и не разрешение на Phase 5.

## Статус и границы

- **Research-only.** API, роутер, `reqs.txt`, locales и формат ответа **не изменены**. Новые зависимости основного проекта не установлены, тяжёлые модели не скачаны.
- Текущий endpoint остаётся научной эвристикой со статусом **PARTIALLY VERIFIED** (`tests/API/AUDIT_PROGRESS.md`). Настоящий отчёт не повышает этот статус: он добавляет внешний бенчмарк, но не полную проверку стереохимии, протонирования, конформаций и всех растворителей.
- HOSE/JAR PoC: **BENCHMARKED** (Phase 4 + DELTA50 Phase 4.1), но независимость — **PARTIALLY VERIFIED**, не `VERIFIED`. Статус `VERIFIED` не выставляется по зелёным тестам или совпадению части environment keys.
- Итог Phase 4.1: **B — PARTIALLY VERIFIED**. `A` не присваивается из-за подтверждённого пересечения DELTA50 с HOSE; `C` не присваивается, потому что пригодный atom-assigned набор найден и benchmark выполнен.
- Итог Phase 4.2: **B — PARTIALLY VERIFIED**. Provenance установлен точно для локального harness: только 10.0% ¹³C и 15.4% ¹H предсказаний — полный solvent-specific HOSE-ключ; 90.0% и 70.4% — карта `Unreported`; 0% и 14.2% — reduced sphere в карте растворителя. 44/50 молекул имеют доказанный atom mapping, 6 исключены. Независимость benchmark остаётся **BLOCKED**, лицензии — **UNKNOWN**.
- Stage: **STOPPED_BEFORE_PHASE_5**. Финальная модель не выбрана; случайный train/test split внутри nmrshiftdb2 как замена внешнего benchmark не использовался.
- Реализация любого кандидата **требует отдельного одобрения**. Ниже — только метрики, риски и минимальный план.
- `pyOpenMS` в этой работе **не используется**: он относится к MS/isotope distribution, а не к предсказанию 1H/13C chemical shifts.

---

## 1. Краткий вывод и рекомендация

Текущая эвристика полезна как быстрая структурная оценка диапазонов, но **не является предсказателем спектра** в научном смысле: она возвращает широкие интервалы, не имеет параметра растворителя, не моделирует OH/NH, J-константы, конформеры, протонирование и не всегда даёт однозначную привязку 1H-сигнала к атому. На локальном эталоне из измеренных спектров nmrshiftdb2 покрытие диапазонов составило **79.7% для 13C** и **68.6% для 1H**; средние ошибки центра диапазона (midpoint MAE) велики для N-гетероциклов и нитрилов.

**Рекомендация по приоритету:**

1. **Для ближайшего реального предсказателя с atom-level assignment — nmrshiftdb2 predictor (HOSE/stereo-HOSE).** Он открыт, даёт min/mean/max на атом, поддерживает 1H/13C и ограниченный набор растворителей, не требует ML-весов. Публичный CML endpoint пригоден для research/benchmark, но не как production-зависимость: ответ может быть измеренным спектром или prediction fallback, и это нужно различать по `spectrum_id`.
2. **Для максимальной научной точности — NMRNet / IMPRESSION 2 / CASCADE-подобные 3D-GNN модели**, но только после отдельного одобрения на установку PyTorch/TensorFlow/ASE, весов и, возможно, GPU. Эти модели дают суб-ppm MAE в публикациях, но метрики сильно зависят от train/test split; локально в текущем окружении они **не воспроизведены**.
3. **GIAO/DFT — независимое второе мнение, а не замена endpoint.** Точность высокая на узких наборах, но стоимость — минуты/часы на молекулу, конформеры, SCRF и коммерческий Gaussian в исходных схемах расчёта.
4. **NMRShiftDB — данные, а не предсказатель.** Её можно использовать только как источник размеченных спектров для бенчмарка с обязательной фильтрацией `Program`/`NMRProgram`.

**Минимальная интеграция без изменения контракта:** внешний/внутренний адаптер получает atom-indexed сдвиги от выбранного провайдера и заполняет **уже существующие** поля `shift_range`, `group`, `multiplicity`, `integration`, `atom_idx`. Новые JSON-ключи, query-параметры и новые поля ответа не добавляются до отдельного одобрения.

---

## 2. Текущая эвристика: что проверено и что измерено

### 2.1 Контракт

Endpoint `/rdkit/api/nmr` возвращает:

- `smiles`;
- `proton_nmr.shifts[]`: `group`, `shift_range`, `description`, `multiplicity`, `integration`;
- `carbon_nmr.shifts[]`: `atom_idx`, `shift_range`, `description`.

Схема фиксирована в `tests/API/nmr/SPEC.md`. В research-фазе она не расширялась.

### 2.2 Научное состояние

Подтверждено Spec/characterization-тестами на OpenStax 13.4/13.6/13.7/13.11:

- n+1 по **неэквивалентным** соседним протонам;
- группировка эквивалентных протонов с суммарной интеграцией;
- симметричные 13C дают одну линию;
- диапазоны для `CH3`, `CH2`, `CH`, `OCH3`, `CH2-O`, `CH-O`, `Ar-H`, `CHO`, `COOH`.

Не входит в SPEC и не проверено:

- J-константы в Гц;
- OH/NH, кроме уже обнаруживаемого COOH;
- зависимость от растворителя и температуры;
- протонирование и таутомерное состояние;
- конформеры и стереохимическое назначение;
- полноценная оценка точности как у предсказателя.

### 2.3 Независимый локальный бенчмарк

Источник эталона: публичные CML-спектры nmrshiftdb2 через endpoint из `AutomationInterfaces`:

```text
https://nmrshiftdb.nmr.uni-koeln.de/NmrshiftdbServlet/nmrshiftdbaction/searchorpredict/smiles/{smi}/spectrumtype/{typ}
```

Собрано 23 соединения × 1H/13C в `/tmp/opencode/nmr_bench_raw.json`. В evaluator (`/tmp/opencode/nmr_bench_eval.py`) использовались **только измеренные спектры**: `spectrum_id` вида `nmrshiftdb...`. Ответы с `spectrum_id=None` — prediction fallback — исключены и в эталон не попали. Итого вошло:

- **21 соединение с измеренным 13C**, 69 сигналов, все 69 сопоставлены с атомами через изоморфизм графа CML → RDKit;
- **17 соединений с измеренным 1H**, 41 сигнал, 35 сопоставлены, 2 unassigned (OH), 4 спорных случая `multi-ref`/`ambiguous`.

Метрики диапазонного прогноза:

| Ядро | Signals | Mapped | Range coverage | Range-distance MAE / RMSE | Midpoint MAE / RMSE | Другое |
|---|---:|---:|---:|---:|---:|---|
| 13C | 69 | 69 | 55/69 = **0.797** | **3.170 / 10.462** ppm | **13.414 / 19.350** ppm | ошибок назначения 0 |
| 1H | 41 | 35 | 24/35 = **0.686** | **0.405 / 1.215** ppm | **0.661 / 1.372** ppm |multiplicity 3/5; 2 OH unassigned; 4 ambiguous |

Определения:

- `range coverage` — experimental shift попадает в `[lo, hi]`;
- `range distance` — `max(0, lo - x, x - hi)`; это не классический MAE точечного предсказателя;
- `midpoint error` — `|(lo + hi)/2 - x|`; показывает, насколько центр диапазона далёк от эксперимента.

**Важно:** `midpoint MAE` и `range-distance MAE` несравнимы напрямую с MAE ML-моделей, которые предсказывают одно число. Это разные величины.

#### 2.3.1 Происхождение данных, качество и разделение выборок

- Первичный источник эталона — публичный nmrshiftdb2 CML-интерфейс, дата получения **2026-12-01**. Локальный снимок: `/tmp/opencode/nmr_bench_raw.json`.
- HF-датасет `structure-epflai/nmrshiftdb2`: API sha `49d9d7f89952e22f3e042bd027f8f4098f8df4ed`, `lastModified=2026-03-09T13:26:50Z`, 57.4k rows, parquet. В метаданных HF API **нет license tag**; главная страница nmrshiftdb2 заявляет open content для данных, но точная лицензия HF-снимка помечается как **UNKNOWN** и требует проверки перед использованием для обучения.
- Единицы: CML `xValue` с `xUnits=ppm`; дополнительной нормализации не применялось.
- Фильтрация эталона: использованы только записи с `spectrum_id` вида `nmrshiftdb...`; предсказательные fallback (`spectrum_id=None`) исключены. Соответствие графов CML → RDKit проверялось изоморфизмом тяжёлых атомов; спорные `atomRefs` помечены `ambiguous` и в основные метрики не включены; OH-сигналы помечены `unassigned`.
- Утечка данных: для текущей эвристики обучающей выборки нет, поэтому её локальный benchmark не является train/test-оценкой. Для ML-кандидатов опубликованные метрики получены на чужих split-ах и **не переносятся** на наш эталон; проведение независимого внешнего теста с гарантированным отсутствием структур из обучающих выборок в текущем окружении — **BLOCKED/UNKNOWN**.

### 2.4 Стратификация по растворителю

| Ядро | Растворитель | Mol | Сигналов | Покрытие | Range MAE | Midpoint MAE |
|---|---|---:|---:|---:|---:|---:|
| 13C | Unreported | 11 | 24 | 17/24 | 3.27 | 11.83 |
| 13C | CDCl3 | 7 | 29 | 23/29 | 4.74 | 16.19 |
| 13C | DMSO-D6 | 2 | 11 | 10/11 | 0.26 | 13.19 |
| 13C | Unknown | 1 | 5 | 5/5 | 0.00 | 5.38 |
| 1H | CDCl3 | 8 | 18 | 12/15 | 0.45 | 0.70 |
| 1H | Unreported | 3 | 10 | 6/10 | 0.19 | 0.37 |
| 1H | D2O | 2 | 5 | 3/4 | 0.06 | 0.42 |
| 1H | CCl4 | 2 | 3 | 2/2 | 0.00 | 0.11 |
| 1H | C6D6 | 1 | 4 | 0/1 | 2.47 | 3.22 |

Вывод: текущая эвристика **не параметризует растворитель**, поэтому стратификация показывает разброс, но не позволяет сделать solvent-aware вывод.

#### 2.4.1 Результаты по классам химических окружений

Расчёт по тем же 69/35 сопоставленным сигналам. Для 13C класс выведен из диапазона, который реально вернул endpoint; для 1H — из поля `group`.

| Ядро | Класс | Сигналов | Coverage | Range MAE | Midpoint MAE |
|---|---|---:|---:|---:|---:|
| 1H | `CH3` | 13 | 6/13 = 0.462 | 0.625 | 0.789 |
| 1H | `Ar-H` | 12 | 10/12 = 0.833 | 0.208 | 0.508 |
| 1H | `CH2-O` | 3 | 2/3 = 0.667 | 0.260 | 0.593 |
| 1H | `CH-O` | 3 | 2/3 = 0.667 | 0.923 | 1.337 |
| 1H | `OCH3` | 3 | 3/3 = 1.000 | 0.000 | 0.310 |
| 1H | `CH2` | 1 | 1/1 = 1.000 | 0.000 | 0.050 |
| 13C | `sp2/Ar` | 32 | 30/32 = 0.938 | 0.168 | 12.575 |
| 13C | `C-X` | 13 | 9/13 = 0.692 | 4.596 | 17.684 |
| 13C | `alkyl CH3` | 12 | 8/12 = 0.667 | 1.317 | 6.137 |
| 13C | `C=O acid/ester` | 7 | 6/7 = 0.857 | 0.586 | 4.834 |
| 13C | `C=O ketone/aldehyde` | 3 | 1/3 = 0.333 | 25.337 | 35.903 |
| 13C | `alkyl CH2` | 1 | 1/1 = 1.000 | 0.000 | 2.900 |
| 13C | `alkyl CH/quaternary` | 1 | 0/1 = 0.000 | 57.700 | 75.200 |

Диагностика atom mapping: 13C — 0 ошибок назначения на 69 сигналов; 1H — 2 `unassigned` и 4 `ambiguous` на 41 сигнал. Это diagnostic, не расширение API-контракта.

### 2.5 Типичные ошибки назначения

Худшие 13C-отклонения:

| Соединение | Эксперимент | Диапазон | Причина |
|---|---:|---|---|
| acetonitrile, CN | 117.70 ppm | `[25, 60]` | нитрильный C не описан отдельным классом |
| caffeine, N-aryl/N-carbonyl | 148.67, 155.32 ppm | `[190, 220]` | гетероароматический C ошибочно попал в C=O |
| caffeine, N-CH3 | 27.88–33.57 ppm | `[50, 90]` | N-метил попал в класс C–hetero |
| methyl formate, O–C(=O) | 160.90 ppm | `[165, 185]` | пограничный случай |

Худшие 1H-отклонения / пропуски:

- chloroform CH: 7.27 ppm против `[3.3, 4.5]` — галогенированный углерод описан как `CH-O`;
- tert-butanol OH 2.40 ppm и phenol OH 6.76 ppm — unassigned, ожидаемо по SPEC;
- phenol/aspirin/salicylic acid: 4 спорных пика с несколькими `atomRefs`; часть вызвана совпадением сдвигов, часть — неоднозначной нумерацией генерируемых H-атомов в CML. Эти случаи **не используются как доказательство ошибки предсказателя**.

### 2.6 Ограничение привязки 1H

Текущий ответ **не экспонирует** atom-level mapping для 1H: в схеме нет `atom_idx` у протонов. Внутренний diagnostic сопоставляет RDKit canonical ranks, но он не является частью контракта. Для 13C `atom_idx` есть, но consumer не может напрямую сопоставить его с nmrshiftdb2 numbering без structure alignment.

---

## 3. nmrshiftdb2 и NMRShiftDB — разные вещи

### 3.1 nmrshiftdb2 — система и предсказатель

- Сайт: https://nmrshiftdb.nmr.uni-koeln.de/
- Состояние на 2026-12-01: **271819 структур**, **70040 измеренных спектров**, **396583 расчётных спектров**.
- Софт с открытым исходным кодом, данные опубликованы под open content license. Ядро базы — полностью назначенные спектры с raw data и peak lists, рецензируемые советом рецензентов.
- Поддерживает поиск, показ спектров, предсказание и назначение; ядра включают 13C, 1H и другие.
- Документация automation: https://sourceforge.net/p/nmrshiftdb2/wiki/AutomationInterfaces/
- REST docs объявлены на главной (`/api-docs/`), но в текущем окружении Swagger assets (`swagger-initializer.js`, `api-docs.json`, `swagger.json`) вернули 404; рабочий CML-путь — `searchorpredict`.

**Ключевое правило:** `searchorpredict` возвращает измеренный спектр, если он есть, иначе prediction fallback. Измеренные имеют `spectrum_id` вида `nmrshiftdb...`; у prediction `spectrum_id=None`. Смешивать их как экспериментальный эталон **нельзя**.

### 3.2 NMRShiftDB как dataset

- HF: https://huggingface.co/datasets/structure-epflai/nmrshiftdb2
- **57.4k rows**, parquet, поля включают `SMILES`, `INChI key`, `Solvent`, `Temperature [K]`, `Spectrum 1H*`, `Spectrum 13C*`, assignment indices.
- В датасете смешаны экспериментальные и расчётные спектры: нужно фильтровать по `Program` / `NMRProgram`.
- Dataset viewer `/rows` и `/filter` в текущем окружении падали с `Parquet error: Unexpected list/set element type0`; локально нет `pyarrow`, `fastparquet`, `duckdb`, `polars`.
- Это **данные**, а не готовый предсказатель. Использовать как benchmark source можно, но только с фильтрацией и контролем split.

### 3.3 Локальные predictor JARs

Источник: https://sourceforge.net/p/nmrshiftdb2/wiki/PredictorJars/

- `predictorc.jar`, `predictorh.jar`; класс `org.openscience.nmrshiftdb.PredictionTool`; HOSE table внутри jar.
- Java 1.8, CDK 1.4.19 tested, рекомендуется JVM memory ≥256 MB, в примере `-Xmx1g`.
- Молекула должна быть корректно подготовлена: aromaticity detected, explicit H. Для stereo-aware HOSE нужны 2D-координаты; иначе используется обычный HOSE.
- Solvents в jar: `Chloroform-D1 (CDCl3)`, `Methanol-D4 (CD3OD)`, `Dimethylsulphoxide-D6 (DMSO-D6, C2D6SO)`, `Unreported`.
- Batch: один `.mol` на процесс; можно переиспользовать в Java-коде или обернуть в сервис.

### 3.4 Wrapper

`https://github.com/jvansan/nmrshiftdb_predictors_app`:

- FastAPI + Java JARs, `POST /api/predict/proton`, `POST /api/predict/carbon`.
- Поддерживает список SMILES/InChI и каноническую нумерацию атомов — ближе всего к требованию atom-level assignment.
- Лицензии зависимостей: nmrshiftdb **GNU AGPL**, CDK **LGPL 2.1**. У самого wrapper лицензия на GitHub не указана — требуется уточнение.
- Локально требует JDK + Anaconda Python; есть вариант запуска через Docker.
- Последний push 2020-11-05 — неизвестно, совместимо ли с текущими данными nmrshiftdb2, нужно проверять отдельно.

---

## 4. Сравнительная таблица кандидатов

| Кандидат | Реализация / код | Лицензия | Окружение | Ядра / элементы | Локальный запуск | Интернет | Batch | Качество | Независимые результаты | Ограничения | Стоимость |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Текущая эвристика | `rdkit_router.py`, `estimate_nmr`, `_estimate_13c_shift_improved` | репозиторий проекта | RDKit, без новых зависимостей | 1H/13C, organic groups | да | нет | по запросу | local coverage 0.797 (13C), 0.686 (1H) | nmrshiftdb2 measured CML, но не покрывает всю химию | ranges, no solvent/J/OH/conformers | 0 |
| nmrshiftdb2 public CML | Java web app, SourceForge | софт open source; данные open content | public server | 1H/13C + др. ядра | нет как service | да | 1 SMILES/call | HOSE/stereo-HOSE; см. history | наш local benchmark — только как data source | predicted fallback, H numbering, rate/uptime | бесплатно |
| nmrshiftdb2 JARs | Java 1.8 + CDK | nmrshiftdb AGPL; CDK LGPL 2.1 | JDK8, CDK jars, ≥256MB–1GB | 1H/13C, HOSE elements | да | нет после скачивания | loop over `.mol` | stereo HOSE 0.25/2.82; MPNN 0.224/1.355; GNN 0.10/1.26 (split-dependent) | **запущены локально в Phase 4** | solvent list finite; stereo needs 2D; AGPL | 0 |
| HF NMRShiftDB dataset | parquet 57.4k rows | dataset card проверить отдельно | нет parquet reader | данные 1H/13C + др. | нет как сервис | download | да | n/a | n/a | mixed exp/calc; viewer error | 0 |
| nmrshiftdb_predictors_app | FastAPI wrapper | wrapper license unspecified; deps AGPL/LGPL | JDK + conda + FastAPI/uvicorn/RDKit | 1H/13C | да | net only for setup | JSON list | inherited from JARs | не запускался здесь | stale 2020; license unclear | 0 |
| nmrgnn | `ur-whitelab/nmrgnn`, MIT, last push 2022-05-06 | MIT | Python, TF≥2.3, MDAnalysis≥2, nmrgnn-data≥0.7 | protein + organic; H/C/N/CA/etc. | да | model install | trajectory/structures | Mol-H rmsd 0.397; protein-oriented | не воспроизведено | solvent must be removed; organic mostly water; stale | 0 |
| CASCADE | `patonlab/CASCADE`, MIT, last push 2023-03-27 | MIT | TF 1.12/Keras 2.2, RDKit, ASE, Gaussian16, Slurm | 13C primary; 1H DFTNN only | да, heavy | optional web | notebooks | 13C ExpNN-ff MAE 1.43 on 500; DFTNN 1.26 vs DFT | не воспроизведено | Gaussian commercial; old stack; conformers | web free / local license cost |
| GT-NMR | `Anan-Wu-XMU/GT-NMR`, last push 2024-06-05 | **no license** | Python 3.8, torch 2.0.1, PyG, CUDA config | 1H/13C, H/C/O/N/P/S/F/Cl | да | weights download | SMILES / smiles.csv / mol folder | 1H MAE 0.158, 13C MAE 1.189 on nmrshiftdb2 subset; RMSE 0.293/2.206 | published only | no license; nSPS complexity drop; split half test | 0, но legal blocker |
| NMRNet | `Colin-Jay/NMRNet`, MIT, last push 2026-03-23 | MIT | torch 1.13+cu116, sklearn, ase, Uni-Core wheel | 1H/13C; checkpoint-dependent | да, heavy | Zenodo weights/data | demo notebook | QM9-NMR DFT 0.020/0.262 ppm; nmrshiftdb2-2024 experimental 0.181/1.098 ppm | published only | 3D/LMDB data prep, GPU wheel, not installed here | 0 hardware extra |
| GIAO/DFT | Gaussian NMR (GIAO default), ORCA, PSI4 | Gaussian proprietary; ORCA/PSI4 open but check terms | QC package, HPC/Slurm | virtually any element/nucleus | да, if installed | no | job per conformer | 2010 DFT-GIAO 13C MAE 3.29 on 205 mols; 2024 DFT 0.7 on 132 shifts; method-specific | published only | conformers, solvent SCRF, reference, hours | Gaussian license/compute |

Источники метаданных: GitHub API, получено 2026-12-01; README репозиториев; NMRShiftDB2 prediction history; Gaussian NMR docs.

### 4.1 Матрица сравнения Phase 3

| Критерий | A: nmrshiftdb2 HOSE/GNN | B: NMRNet / GT-NMR class | C: GIAO/DFT |
|---|---|---|---|
| ¹H | да | да | да, при корректном reference |
| ¹³C | да | да | да |
| MAE ¹H | опубликовано `0.10–0.25` ppm, зависит от split; GT-NMR `0.158`; **локальный HOSE PoC 0.332 ppm, ретроспективно с вероятной утечкой** | `0.020/0.262` = QM9-NMR DFT; `0.181` experimental nmrshiftdb2-2024; set-supervision `0.1709`/`0.0559`; локально UNKNOWN | локально UNKNOWN; в литературе зависит от метода |
| MAE ¹³C | опубликовано `1.26–2.82` ppm; GT-NMR `1.189`; **локальный HOSE PoC 1.793 ppm, ретроспективно с вероятной утечкой** | `0.262` = QM9-NMR DFT; `1.098` experimental nmrshiftdb2-2024; set-supervision `0.927`/`0.506`; локально UNKNOWN | DFT-GIAO `3.29` ppm на 205 молекулах / 2531 сдвиг; локально UNKNOWN |
| RMSE | GT-NMR `0.293` / `2.206` ppm; остальное UNKNOWN | GT-NMR `0.293` / `2.206`; NMRNet UNKNOWN | UNKNOWN |
| Atom-level привязка | min/mean/max по атомам; wrapper даёт каноническую нумерацию; 1H CML `atomRefs` частично неоднозначны | внутренний atom-level output; у GT-NMR 1H выводится из признаков присоединённого углерода | прямая привязка к ядрам оптимизированной геометрии |
| Стереохимия | stereo-HOSE требует 2D-координат | зависит от 3D/conformer input и обучения | задаётся входной структурой и конформерами |
| Растворитель | 4 опции: CDCl3, CD3OD, DMSO-D6, Unreported | UNKNOWN/checkpoint-dependent; часто не моделируется | SCRF возможен, но должен быть явно задан |
| Локальный запуск | **JAR запущен в Phase 4** | при torch/PyG/ASE + весах; здесь не запускался | при наличии QC-пакета; здесь недоступен |
| CPU | да, JVM ≥256 MB–1 GB | технически да, но тяжело; время выполнения UNKNOWN | да, но минуты/часы на конформер |
| GPU | нет | рекомендуется/требуется для части wheel-пакетов | не требуется для обычного QC, нужен HPC |
| Лицензия | nmrshiftdb AGPL; CDK LGPL 2.1; wrapper UNKNOWN | NMRNet MIT; GT-NMR — **нет лицензии** | Gaussian проприетарный; ORCA/PSI4 с открытым кодом, условия проверить |
| Зависимости | JDK8, CDK JARs, predictor JARs | torch/tf, ASE, PyG, LMDB, Zenodo weights | Gaussian/ORCA/PSI4, conformer tools |
| Время выполнения | секунды–минуты на молекулу в JAR; public CML — сетевой вызов | UNKNOWN локально; опубликованное время inference — секунды–минуты | минуты–часы на конформер |

Все числа в таблице — **опубликованные или взятые из этого research-отчёта**, не независимо воспроизведённые локально. UNKNOWN выставлен там, где подтверждённого значения нет.

### Phase 3 verdict

Финальный выбор модели **не сделан**. Ниже — предварительный shortlist по состоянию на Phase 3; он уточнён результатами Phase 4 выше:

1. **A (nmrshiftdb2 HOSE/GNN)** — минимальный риск интеграции и atom-level assignment, но AGPL/CDK и неоднозначная 1H-нумерация требуют PoC в отдельном окружении.
2. **B (NMRNet/GT-NMR class)** — лучшая заявленная точность, но заблокирована отсутствием весов/ML-стека и, для GT-NMR, отсутствием лицензии.
3. **C (GIAO/DFT)** — независимое второе мнение и источник DFT-данных, но не замена web-endpoint из-за стоимости и конформеров.

---

## 5. ML-предсказатели: что реально даёт точность

### 5.1 История ошибок и сравнимость

NMR prediction history (обновлено до 28/11/2026) прямо предупреждает:

> figures need to be considered with care; training and test sets and their influence need to be considered.

Выборочные строки:

- stereo HOSE: 1H **0.25**, 13C **2.82** ppm;
- MPNN: 1H **0.224**, 13C **1.355** ppm;
- GNN: 1H **0.10**, 13C **1.26** ppm;
- IMPRESSION 2: 1H **0.07**, 13C **0.76** ppm, internal DFT-generated test;
- NMRNet: 1H **0.020**, 13C **0.262** ppm — это QM9-NMR DFT-shieldings, а не экспериментальные nmrshiftdb2-спектры; «4.8 million structures» относится к pre-training.

Эти числа **нельзя** сравнивать как единый leaderboard: у них разные train/test splits, разные ядра, разные фильтры соединений и разные target definitions. Для нашего endpoint они служат ориентиром достижимой точности, а не локальным бенчмарком.

Дополнительные опубликованные пары метрик (1H/13C, если не указано иное), собранные в research-фазе и **не воспроизведённые локально**:

| Подход | Опубликованные метрики | Контекст / почему не сравнимо напрямую |
|---|---|---|
| MPGNN | MAE **0.153 / 1.176** ppm | другой split и фильтр соединений |
| DFT + 3D GNN | MAE **0.185 / 0.944** ppm | DFT-оптимизированные 3D-структуры на входе |
| NMRNet, set supervision | **0.1709 / 0.9270** на NMRShiftDB2 (predefined split) и **0.0559 / 0.5060** на ShiftDB-Lit (4:1 random, set-level) | две разные задачи; не наш эталон |
| DFT-GIAO | 13C MAE **3.29** ppm | 205 молекул / 2531 сдвиг; теоретический расчёт |
| CASPER E(3) | **0.035 / 0.31** ppm | только моносахариды |

Эти строки показывают достижимую точность в узких задачах, но не являются альтернативой нашему измеренному бенчмарку.

### 5.2 GT-NMR — наиболее конкретный воспроизводимый кейс

PMC full text: https://pmc.ncbi.nlm.nih.gov/articles/PMC11590296/

- Dataset: 12806 molecules with 1H, 26905 with 13C; elements H, C, O, N, P, S, F, Cl.
- Train/val/test: original test split 1:1 into validation and test.
- Table 2: GT-NMR **1H MAE 0.158 / RMSE 0.293**, **13C MAE 1.189 / RMSE 2.206**.
- Ограничение из abstract: эффективность падает для сложных молекул с высоким nSPS; при `nSPS >= 38.42` графовые методы заметно теряют точность.
- Inferred 1H: используется не явный H-node label, а features of attached carbon — важно при оценке atom-level mapping.

### 5.3 CASCADE

README: https://github.com/patonlab/CASCADE

- 3D GNN, MMFF conformers, SMILES input, web server `nova.chem.colostate.edu/cascade/predict`.
- DFTNN: 13C MAE 1.26 vs mPW1PW91/6-311+G(d,p).
- ExpNN-dft: 1.25 vs experimental.
- ExpNN-ff (web backend): **1.43** 13C MAE на 500 test molecules.
- 1H model exists only as DFTNN in `predicting_model/C`; production web-сервис ориентирован на 13C.

### 5.4 NMRNet

README: https://github.com/Colin-Jay/NMRNet ; paper: https://doi.org/10.1038/s43588-025-00783-z

- Unified framework: data prep, self-supervised pretraining, fine-tuning, inference.
- Weights/data on Zenodo; web app on AI4EC.
- Локальный inference требует prepared LMDB, torch+cu116 wheel, ase, sklearn, Uni-Core; demo notebook есть.
- Публичные метрики: 0.020/0.262 ppm относятся к QM9-NMR DFT; на экспериментальном nmrshiftdb2-2024 — 0.181/1.098 ppm. Не переносить на наш benchmark без воспроизведения.

### 5.5 nmrgnn

README: https://github.com/ur-whitelab/nmrgnn

- Pretrained model, pip package, `nmrgnn eval-struct` for structures/trajectories.
- Ориентирован на protein NMR; для малых молекул в основном водные растворы; solvent нужно убирать.
- README явно: *“You should not trust peaks coming from model without checking.”*
- Для endpoint с SMILES и solvent это не прямой candidate.

---

## 6. GIAO/DFT: где место в архитектуре

Gaussian NMR docs: https://gaussian.com/nmr/

- GIAO is default method for shielding tensors; also CSGT, IGAIM, SingleOrigin; SpinSpin available for J-couplings.
- Требует optimized structures; good level of theory; large basis sets for accurate CSGT.
- Стоимость SpinSpin ≈ 2× frequency calculation.

CASCADE workflow показывает практическую цену: Gaussian16 + Slurm + ASE + RDKit + Pybel + pandas/numpy/tqdm, то есть HPC pipeline, а не web endpoint.

**Вывод:** GIAO/DFT может служить independent second opinion и source для DFT+ML training, но не заменой `/rdkit/api/nmr` в текущем виде. Нужно явно задавать protonation, stereochemistry, conformer ensemble и solvent model; иначе числа не являются experimental prediction.

---

## 7. Риски и проверки, которые остались открытыми

| Риск | Статус в research | Что означает для решения |
|---|---|---|
| Atom-level 1H assignment | Частично; API не экспонирует mapping; CML H IDs неоднозначны | Любой кандидат должен internally возвращать atom index/group, даже если response schema не меняется |
| Растворитель | Не моделируется эвристикой; эталон смешивает CDCl3/D2O/DMSO/CCl4/C6D6/Unreported | Нужна стратификация; простой MAE по всем спектрам будет вводящим в заблуждение |
| OH/NH | 2 сигнала `unassigned`; SPEC исключает | Требуется отдельная политика; нельзя fill theory as experiment |
| Stereochemistry | Не проверено в этом benchmark | Для HOSE нужны 2D coordinates; для 3D ML — conformers |
| Conformational averaging | Не проверено | CASCADE/NMRNet/DFT depend on conformers; heuristic ignores |
| Protonation / tautomer | Не проверено | Input SMILES determines state; predictor не исправляет chemistry |
| Multiplicity | 3/5 только где experiment had mult | Недостаточно данных для проверки правила n+1 на реальных спектрах |
| Predicted fallback | Исключён через `spectrum_id` | Обязательная фильтрация при любом повторном сборе |
| Лицензия | У GT-NMR и wrapper нет лицензии; в стеке nmrshiftdb — AGPL/LGPL | Юридическая проверка до установки/интеграции |
| Environment | Нет torch/tf/ase/pyscf/psi4/nmrglue; `/usr/bin/orca` — screen reader | Локальный запуск ML/GIAO-пакетов невозможен без отдельного одобрения |

---

## 8. Минимальный план после отдельного одобрения

1. **Сохранить baseline.** Не трогать текущий endpoint и 36 зелёных NMR-тестов; full suite baseline `352 passed, 10 skipped`.
2. **Расширить benchmark, не API.** В отдельном research-only harness:
   - фильтровать только измеренные спектры;
   - стратифицировать по solvent/temperature;
   - хранить atom mapping и unassigned/exchangeable separation;
   - считать coverage, range distance, midpoint MAE/RMSE, multiplicity accuracy.
3. **Proof-of-concept nmrshiftdb2 JAR/wrapper.** Поднять в отдельном окружении с JDK8+CDK, проверить 17 соединений с измеренными 1H и 21 с 13C. Сравнить atom-indexed mean с текущими ranges. Не добавлять зависимости в `reqs.txt`.
4. **Только после результатов — select model.** Если sub-ppm 1H/13C критичен, обсудить установку PyTorch/TensorFlow, весов и GPU для NMRNet/GT-NMR/CASCADE. Для GT-NMR сначала урегулировать лицензию.
5. **Интеграция без ломки контракта.** Адаптер отображает результат провайдера в существующие поля; эвристика остаётся fallback; новые JSON-ключи, query-параметры и изменения UI не добавляются.
6. **Статус.** VERIFIED выставлять только при независимом экспериментальном эталоне и после снятия всех открытых рисков; сейчас статус остаётся **PARTIALLY VERIFIED**.

---

## Источники

- OpenStax 13.4/13.6/13.7/13.11 — цитаты в `../AUDIT_FINDINGS.md`.
- nmrshiftdb2 home: https://nmrshiftdb.nmr.uni-koeln.de/
- Automation interfaces: https://sourceforge.net/p/nmrshiftdb2/wiki/AutomationInterfaces/
- Predictor JARs: https://sourceforge.net/p/nmrshiftdb2/wiki/PredictorJars/
- Prediction history: https://nmrshiftdb2.sourceforge.io/predictionhistory/history.html
- HF dataset: https://huggingface.co/datasets/structure-epflai/nmrshiftdb2
- Wrapper: https://github.com/jvansan/nmrshiftdb_predictors_app
- nmrgnn: https://github.com/ur-whitelab/nmrgnn
- CASCADE: https://github.com/patonlab/CASCADE
- GT-NMR: https://github.com/Anan-Wu-XMU/GT-NMR , https://pmc.ncbi.nlm.nih.gov/articles/PMC11590296/
- NMRNet: https://github.com/Colin-Jay/NMRNet , https://doi.org/10.1038/s43588-025-00783-z
- Gaussian NMR/GIAO: https://gaussian.com/nmr/
- Метаданные GitHub API и все локальные CML/зонды получены 2026-12-01.
