# Stage MS-REAL Phase 0 — Audit and Roadmap for Mass Spectrometry

Дата аудита: 2026-12-01
Ветка: `audit/ms` (создана от актуального `origin/bigpickle`; fast-forward `ddf4c3c → e68acf1`, дерево не изменилось)
Область: только масс-спектрометрия. NMR/HOSE не исследовались и не изменялись.

Phase 0 — это расследование, аудит и планирование. В этой фазе **не изменялся production-код**, не менялись API, JSON schema, зависимости и expected values, не устанавливались пакеты, не создавались синтетические «экспериментальные» спектры. Временные артефакты лежат в `/tmp/opencode/ms_poc/phase_0/` (`evidence.json`).

---

## 1. Инвентаризация существующей MS-функциональности

Масс-спектрометрия в RadoniumAPI представлена **одним** endpoint'ом и не имеет тестов.

| Endpoint | Метод | Файл / строка | Что реально делает |
|---|---|---|---|
| `/rdkit/api/ms` | GET | `rdkit_router.py:1900-1939` | Считает `exact_mass` через RDKit `Descriptors.ExactMolWt`, строит формулу через `rdMolDescriptors.CalcMolFormula`, затем через pyOpenMS `EmpiricalFormula.getIsotopeDistribution(CoarseIsotopePatternGenerator(4))` возвращает изотопный паттерн |

Параметры: `smiles: str`, `lang` (через `get_lang`). Возвращает JSON:

```json
{
  "smiles": "CCO",
  "exact_mass": 46.041865,
  "molecular_formula": "C2H6O",
  "isotope_pattern": [{"m_z": 46.0419, "intensity_percent": 97.5663}, ...]
}
```

Больше нигде в production-коде нет MS-спектральных вычислений:

- `app.py:256-262` (`/api/get_properties`) — только `ExactMolWt`/`MolWt`, это молекулярные свойства, не MS-спектр.
- `rdkit_router.py:622,709,1776` — `MolWt` в properties/Lipinski/RECAP-фрагментах. RECAP-фрагменты — это ретросинтез, **не** fragment ions MS/MS.
- `inorg_router.py` — молярные массы формул через `molmass`, не MS.
- `biochemistry/` — `molecular_weight`/`exact_mass` из KEGG, не MS.

Итого: заявленная в `README.md:42` строка «Mass Spectrometry: Isotopic distribution» соответствует реальности, но это **только** нейтральное изотопное распределение. MS1-обработки, adducts, precursor ions, fragment ions, MS/MS, peak processing, spectrum matching и форматов данных в приложении нет.

Второй MS-компонент — **мёртвый код**: `_calculate_isotope_pattern` (`rdkit_router.py:1941`) и `_calculate_isotope_pattern_fallback` (`rdkit_router.py:1981`). Grep по всему репозиторию показывает, что `_calculate_isotope_pattern` не вызывается ни из одного endpoint'а; единственная ссылка — на fallback внутри него самого. То есть обе функции недостижимы.

---

## 2. Используемые компоненты PyOpenMS и версия

| Параметр | Значение |
|---|---|
| Установленная версия | `pyopenms 3.5.0` |
| Где указана | `reqs.txt:7` — без версии (unpinned), `Dockerfile` ставит `-r reqs.txt` |
| Импорт | ленивый, внутри функций `rdkit_router.py:1915` и `1944` |
| Реально используются классы | `EmpiricalFormula` (`getIsotopeDistribution`, `getMonoWeight`, `setCharge` не вызывается), `CoarseIsotopePatternGenerator(4)`, `IsotopeDistribution.getContainer()` |

Доступность возможностей PyOpenMS 3.5.0 в текущем окружении (проверено `hasattr`):

| Возможность | Класс/метод | Доступно | Используется проектом |
|---|---|---|---|
| Чтение mzML | `MzMLFile` (`load`, `store`, `getOptions`) | да | нет |
| Чтение mzXML | `MzXMLFile` | да | нет |
| Чтение MSP (NIST library) | `MSPFile.load` | да | нет |
| Чтение MGF | `MGFFile` | **нет в 3.5.0** | нет |
| MS experiment | `MSExperiment`, `OnDiscMSExperiment` | да | нет |
| Peak picking | `PeakPickerHiRes`, `PeakPickerChromatogram` | да | нет |
| Deisotoping | `Deisotoper` | да | нет |
| Theoretical fragments | `TheoreticalSpectrumGenerator` | да | нет |
| Spectrum annotation | `SpectrumAnnotator` | да | нет |
| Spectral matching | `MetaboliteSpectralMatching`, `SpectraSTSimilarityScore` | да | нет |
| Binned spectrum | `BinnedSpectrum` | да | нет |
| Isotope pattern | `CoarseIsotopePatternGenerator`, `FineIsotopePatternGenerator`, `EmpiricalFormula.getIsotopeDistribution` | да | **да, только это** |

Вывод: PyOpenMS предоставляет практически весь нужный инструментарий MS1/MS2, но проект использует **один** вызов. MGF-ридера в 3.5.0 нет — это важно для планирования форматов.

---

## 3. Архитектура текущих вычислений

Фактическая цепочка `/rdkit/api/ms`:

1. `Molecule(smiles)` → RDKit `Mol` (общий helper проекта).
2. `Descriptors.ExactMolWt(mol)` → `exact_mass`.
3. `rdMolDescriptors.CalcMolFormula(mol)` → строка формулы (например `C2H6O`, `C2H8N+`, `C2H3NaO2`).
4. `pyopenms.EmpiricalFormula(formula_str)` — парсит **только** строку формулы, без структуры.
5. `CoarseIsotopePatternGenerator(4)` → `formula.getIsotopeDistribution(...)`.
6. Пики берутся как `(peak.getMZ(), peak.getIntensity())`, интенсивность умножается на 100 и округляется до 4 знаков.
7. Всё обёрнуто в `try/except Exception`, любой сбой → HTTP 400 с текстом исключения.

Научно это означает: **структура молекулы после шага 3 больше не используется**. Всё, что влияет на результат, — это строка формулы. Поэтому:
- изотопные метки, заряды и соли теряются/искажаются ещё на шаге 3;
- `exact_mass` (шаг 2) и `isotope_pattern` (шаг 5) считаются **разными движками из разных источников** и могут быть несогласованы;
- нет ни `m/z`-иона, ни adduct'а, ни charge state, ни ionization mode.

---

## 4. Найденные ошибки и научные несоответствия

Все числа ниже воспроизведены в `/tmp/opencode/ms_poc/phase_0/evidence.json`. Expected values не менялись.

### 4.1. Обрезание изотопной огибающей (`CoarseIsotopePatternGenerator(4)`)

`max_isotope=4` ограничивает число изотопных позиций, и для Cl/Br огибающая обрывается. PyOpenMS при этом **перенормирует** усечённый набор, поэтому потеря пиков не видна по сумме интенсивностей.

| Молекула | Endpoint (max_isotope=4) | Полная огибающая (max_isotope=12) | Потеряно |
|---|---|---|---|
| `Br2` | M 33.95, M+2 66.05 | M 25.69, M+2 49.99, **M+4 24.31** | M+4 (24.3%) |
| `CHBr3` | M 25.25, M+2 73.67, M+1/M+3 ≈0.3/0.8 | M 12.88 … **M+4 36.58, M+6 11.86** | M+4, M+6 |
| `CCl4` | M 43.39, M+2 55.54, M+1/M+3 ≈0.5/0.6 | M 32.59 … **M+4 20.02, M+6 4.27** | M+4, M+6 |
| `CH2Cl2` | M 60.31, M+2 38.60 | M 56.77 … **M+4 5.81** | M+4 |
| `C6H4Cl2` | M 57.18, M+2 36.69 | M 53.78 … **M+4 5.57** | M+4 |

Это не косметика: для Br₂ заявленные относительные интенсивности (33.95/66.05) отличаются от истинных (25.69/49.99/24.31), а M+4 отсутствует вовсе. Для бром- и поли-хлор-соединений endpoint выдаёт научно неверный спектр.

### 4.2. Пики с нулевой интенсивностью

Из-за того же лимита в ответ попадают позиции с `intensity_percent: 0.0` (например Br₂ M+1/M+3, SF₆ M+4). Это шум в контракте, а не физические пики.

### 4.3. `m_z` — это не m/z

Поле называется `m_z`, но для нейтральных молекул это **нейтральная моноизотопная масса**, а не отношение масса/заряд иона. Для реального MS нужен ион: `[M+H]+`, `[M+Na]+`, `[M-H]-` и т.п. Adduct'ов, ionization mode и charge state в endpoint'е нет.

### 4.4. Несогласованность `exact_mass` и `isotope_pattern`

`exact_mass` берётся из RDKit, паттерн — из pyOpenMS по строке формулы. Для нейтральных молекул они совпадают, но для заряженных и изотопно-меченых — расходятся:

| Случай | `exact_mass` | Первый пик | Δ | Причина |
|---|---|---|---|---|
| ethanol (нейтраль) | 46.041865 | 46.0419 | ~0 | согласовано |
| `CC[NH3+]` (катион) | 46.065126 | 47.073 | **+1.0079** | pyOpenMS добавляет протон для заряда +1 |
| `C[N+](C)(C)C` | 74.096426 | 75.1043 | **+1.0079** | то же |
| `[13CH4]` | 17.034655 | 16.0313 | **−1.0034** | `CalcMolFormula` теряет метку ¹³C |
| `[2H]`-бензол (D6) | 84.084611 | 78.047 | **−6.0376** | `CalcMolFormula` теряет дейтерий |

То есть в одном ответе `exact_mass` может относиться к меченому/нейтральному виду, а `isotope_pattern` — к другому. Потребитель не может их согласованно использовать.

### 4.5. Изотопные метки теряются

`rdMolDescriptors.CalcMolFormula(mol)` по умолчанию не выводит изотопы: `[13CH4] → "CH4"`, `[2H]`-бензол → `"C6H6"`. PyOpenMS `EmpiricalFormula` при этом вообще не понимает запись `[13C]`/`[2H]` (проверено: `'13CH4'`, `'C[13C]H4'`, `'[13C]H4'` → `RuntimeError`). В результате изотопный паттерн строится по природной распространённости, а `exact_mass` — по метке.

### 4.6. Анионы ломаются

| Вход | Ответ |
|---|---|
| `[Cl-]` | **400** `Could not convert string '-' to an integer value` (сырая ошибка pyOpenMS) |
| `CC(=O)[O-]` (ацетат) | **400** `CoarseIsotopePatternGenerator does not support negative charges (formula: C2H3O2).` |

Отрицательно заряженные виды не поддерживаются генератором вовсе; для MS это критично, т.к. negative mode — половина практики.

### 4.7. Соли и смеси трактуются как одна нейтральная молекула

`CC(=O)[O-].[Na+]` → формула `C2H3NaO2`, паттерн как у единого нейтрала. В реальной MS это отдельные ионы (ацетат, Na⁺-аддукты), а не суммарная формула.

### 4.8. Широкая обработка ошибок маскирует серверные сбои

`except Exception` → HTTP 400 для **любой** ошибки, включая `ImportError` (если pyOpenMS не установлен) и внутренние `RuntimeError`. Клиентская ошибка (400) и серверная (500) не различаются, наружу уходит сырой текст исключения (утечка внутренностей, как в 4.6).

### 4.9. Мёртвый fallback научно некорректен

`_calculate_isotope_pattern_fallback` (недостижим, см. §1) учитывает только пары изотопов, применяет степень `count` к M+1 для всех элементов и неверно масштабирует Cl/Br; использовать его как «упрощённый расчёт» нельзя.

### 4.10. Нет валидации на эталонных данных

Ни одного теста, ни одной сверки с экспериментом. Всё, что подтверждено в этом аудите, — внутренняя согласованность с pyOpenMS и ручные расчёты, а не независимая научная валидация.

---

## 5. Матрица реализованных возможностей

Статусы: `IMPLEMENTED` — есть код; `TESTED` — покрыто тестами; `PARTIALLY VERIFIED` — проверено частично; `VERIFIED` — подтверждено независимыми эталонами; `MISSING` — нет; `BROKEN` — есть ошибка; `BLOCKED` — нельзя проверить.

| Функция | Реализация | PyOpenMS | Тесты | Статус |
|---|---|---|---|---|
| Нейтральная моноизотопная масса | `ExactMolWt` | не нужен | нет | IMPLEMENTED, PARTIALLY VERIFIED (сверено с pyOpenMS `getMonoWeight`) |
| Молекулярная формула | `CalcMolFormula` | не нужен | нет | IMPLEMENTED; **BROKEN для изотопных меток** |
| Нейтральное изотопное распределение | `CoarseIsotopePatternGenerator(4)` | да | нет | IMPLEMENTED; **BROKEN для Cl/Br (усечение)** |
| m/z иона | — | `EmpiricalFormula.setCharge` не используется | нет | MISSING |
| Adducts ([M+H]+, [M+Na]+, [M-H]− и др.) | — | — | нет | MISSING |
| Ionization mode / charge state | — | — | нет | MISSING |
| Изотопные метки (¹³C, ²H) | — | `EmpiricalFormula` не парсит `[13C]` | нет | BROKEN |
| Анионы | — | генератор не поддерживает | нет | BROKEN |
| Соли/смеси как отдельные ионы | — | — | нет | MISSING |
| ppm / Da mass error | — | — | нет | MISSING |
| MS1: mzML/mzXML чтение | — | `MzMLFile`, `MzXMLFile` | нет | MISSING (pyOpenMS готов) |
| MS1: peak picking | — | `PeakPickerHiRes` | нет | MISSING |
| MS1: deisotoping | — | `Deisotoper` | нет | MISSING |
| MS1: isotope fit score | — | — | нет | MISSING |
| MS2: чтение MS/MS | — | `MSExperiment`, `MSPFile` | нет | MISSING |
| MS2: theoretical fragments | — | `TheoreticalSpectrumGenerator` | нет | MISSING |
| MS2: fragment annotation / neutral losses | — | `SpectrumAnnotator` | нет | MISSING |
| Spectrum similarity / library matching | — | `MetaboliteSpectralMatching`, `SpectraSTSimilarityScore` | нет | MISSING |
| MGF | — | `MGFFile` **отсутствует** в 3.5.0 | нет | BLOCKED (нужен сторонний reader) |
| MSP | — | `MSPFile` | нет | MISSING (pyOpenMS готов) |
| Центроидные vs profile спектры | — | `PeakFileOptions` | нет | MISSING |
| Независимая валидация на эталонах | — | — | нет | MISSING / BLOCKED |

Ключевой вывод: `TESTED` и `VERIFIED` не присваиваются **ни одной** строке. Единственный реально работающий сценарий — нейтральная изотопная огибающая лёгких органиков (C/H/N/O/S) без Cl/Br, зарядов и меток.

---

## 6. Доступные независимые datasets

| Источник | Raw spectra | Precursor m/z | MS/MS | Formula / structure | Collision energy | Instrument metadata | Автозагрузка | Пригодность |
|---|---|---|---|---|---|---|---|---|
| **MassBank (Europe/JP)** | да (peak lists) | часто (зависит от записи) | да, MS2 | да: `CH$FORMULA`, `CH$SMILES`, `CH$IUPAC`, InChIKey | часто (`AC$MASS_SPECTROMETRY: COLLISION_ENERGY`) | да (`AC$INSTRUMENT`, `AC$INSTRUMENT_TYPE`) | да: GitHub `MassBank/MassBank-data`, Zenodo DOI `10.5281/zenodo.3378723` | **Высокая** для MS2 |
| **MoNA** | да | да | да | да | часто | да | REST API, но скачивание требует регистрации (401 без токена) | Высокая, но доступ не автоматизирован без аккаунта |
| **GNPS / MassIVE** | да (MGF/MSP-библиотеки, mzML) | да | да | часто | часто | да | да, публичные библиотеки и MassIVE datasets | Высокая, лицензия по библиотеке |
| **NIST MS Library** | да | да | да | да | да | да | **нет** (коммерческая подписка) | **BLOCKED** юридически |
| **mzML из статей** (MassIVE, MetaboLights, PRIDE) | да | да | да | зависит от набора | зависит | да | да, но объём большой | Средняя: хорош для обработки, не для аннотаций |

Проверенный пример реальной записи MassBank (`MSBNK-Tolmar-TOL00001`, Cyanocobalamin, LC-ESI-QTOF, MS2, positive, 40 eV) содержит `CH$FORMULA`, `CH$SMILES`, `CH$EXACT_MASS`, `AC$MASS_SPECTROMETRY` и 178 пиков `PK$PEAK: m/z int. rel.int.` — этого достаточно для независимого MS2-benchmark. Замечание: не в каждой записи MassBank явно присутствует precursor m/z, это надо фильтровать.

Синтетические спектры как доказательство экспериментальной точности **не используются**.

---

## 7. Лицензионные ограничения

| Источник | Лицензия | Ограничение |
|---|---|---|
| MassBank-data repo | GitHub `license: null`; **каждая запись имеет поле `LICENSE`** (в проверенной записи — `CC BY`) | Нужно фильтровать по per-record лицензии; нельзя считать весь корпус единой лицензией |
| MoNA | смешанные per-record лицензии, REST требует авторизации | Юридический статус агрегатора нужно проверять отдельно; `UNKNOWN` без аккаунта |
| GNPS / MassIVE | в GitHub-репозиториях `NOASSERTION`; библиотеки обычно CC0/CC-BY | Требуется проверка лицензии конкретной библиотеки и цитирование |
| NIST | коммерческая | **Нельзя** распространять или встраивать без лицензии; для проекта `BLOCKED` |
| mzML-наборы из статей | зависит от набора (CC0/CC-BY/иное) | Проверять каждый dataset |

Итог: для Phase 1 юридически безопаснее всего начать с **MassBank-записей с явной CC BY/CC0** и GNPS-библиотек с подтверждённой лицензией; NIST исключить. Окончательная юридическая проверка — за владельцем проекта, этот отчёт её не заменяет.

---

## 8. Предлагаемая архитектура MS1

Цель MS1 — корректный теоретический и наблюдаемый изотопный профиль иона, а не нейтральной формулы.

1. **Вход**: структура (SMILES/Mol) + явный ионный контекст: `adduct` (например `[M+H]+`, `[M+Na]+`, `[M-H]-`), `charge`, `ionization_mode`.
2. **Нейтральная формула** из структуры, затем **ионная формула** = нейтраль ± adduct (с учётом протона/электрона). Явно хранить `neutral_formula` и `ion_formula`.
3. **Теоретический изотопный паттерн** через `EmpiricalFormula.getIsotopeDistribution` с достаточным `max_isotope` (не фиксированные 4) либо `FineIsotopePatternGenerator`; проверить, что огибающая не усечена (сумма до сходимости, отсутствие обрыва для Cl/Br).
4. **m/z** = (ионная масса) / |charge| с поправкой на массу электрона; **не** выдавать нейтральную массу под именем `m_z`.
5. **Isotope labels**: либо честно поддерживать (через явную ионную формулу с изотопами, если движок позволяет), либо явно отказывать (`UNSUPPORTED_ISOTOPE_LABEL`), но не молча терять метку.
6. **Salts/mixtures**: разбивать на компоненты, не суммировать в одну формулу.
7. **Наблюдаемый спектр (MS1)**: чтение mzML/mzXML (`MzMLFile`/`MzXMLFile`), `PeakFileOptions` для centroid/profile, peak picking (`PeakPickerHiRes`), deisotoping (`Deisotoper`), определение charge state, сравнение observed vs theoretical (mass error ppm/Da, isotope fit score).
8. **Ошибки**: различать client (400, невалидный ввод) и server (500, внутренний сбой); не отдавать сырые тексты исключений.

## 9. Предлагаемая архитектура MS/MS

1. **Вход**: precursor m/z, precursor charge, collision energy, ionization mode, экспериментальный MS/MS-спектр (mzML/MSP; для MGF — сторонний reader, т.к. `MGFFile` в 3.5.0 нет).
2. **Кандидаты**: структура(ы)/формулы; при необходимости — generation кандидатных формул по precursor mass с ppm-допуском.
3. **Theoretical fragments**: `TheoreticalSpectrumGenerator` (с явной настройкой ионных серий) либо специализированный fragmentation-модуль; neutral losses.
4. **Annotation**: `SpectrumAnnotator` для сопоставления пиков и ионов.
5. **Similarity / matching**: `MetaboliteSpectralMatching` / `SpectraSTSimilarityScore` / косинус по бинам (`BinnedSpectrum`) — с явной нормализацией и порогом.
6. **Валидация**: MassBank/GNPS MS2 с известными формулой/структурой/CE; метрики — доля аннотированных пиков, спектральное сходство, top-k accuracy. NIST не использовать.
7. **Честность**: не выдавать теоретический спектр за экспериментальный; всегда помечать источник данных.

## 10. Приоритетный план следующих фаз

| Фаза | Содержание | Зависимость |
|---|---|---|
| **Phase 1** | Исправить MS1-контракт: adducts, charge, корректный m/z, устранение усечения Cl/Br, обработка изотопных меток и анионов, разделение 400/500 | независима |
| **Phase 2** | Characterization-тесты MS1 на эталонных значениях (MassBank/ручные расчёты с DOI/PMID) | Phase 1 |
| **Phase 3** | MS1-обработка файлов: mzML/mzXML, centroid/profile, peak picking, deisotoping, charge state | Phase 1 |
| **Phase 4** | MS/MS: precursor/product, theoretical fragments, annotation, similarity | Phase 1–3 |
| **Phase 5** | Независимый MS2-benchmark на MassBank/GNPS с фильтрацией лицензий | Phase 4 |
| **Phase 6** | Форматы MSP (и решение по MGF через сторонний reader) | Phase 3–4 |

Порядок безопасный: сначала контракт и корректность MS1, потом данные и обработка, только затем MS/MS и benchmark.

## 11. Файлы, которые потребуется менять на следующих этапах

- `rdkit_router.py` — endpoint `/ms` и удаление/замена мёртвого `_calculate_isotope_pattern*`; вероятно, вынос MS-логики в отдельный модуль.
- Новый модуль, например `ms/` (MS1/MS2-вычисления) — чтобы не раздувать `rdkit_router.py`.
- `i18n.py` / `locales/*.ini` — новые ключи ошибок и описаний.
- `reqs.txt` / `Dockerfile` — **pin версии** pyOpenMS (сейчас unpinned) на более позднем этапе, с согласованием.
- `tests/API/ms/` — новые тесты и baseline-наблюдения.
- `README.md` — честное описание возможностей.

В Phase 0 эти файлы **не изменялись**.

## 12. Результаты pytest

Полный suite на ветке `audit/ms` (после fast-forward на `origin/bigpickle`):

```
352 passed, 10 skipped, 2 warnings in 18.71s
```

Предупреждения — только deprecation (`anyio`, `SQLAlchemy declarative_base`), не связаны с MS. Тестов, покрывающих `/rdkit/api/ms`, **ноль**: grep по `tests/` не находит ни `mass_spectrometry`, ни `/ms`, ни `isotope`. Поэтому прохождение suite **не является** доказательством корректности MS.

## 13. git status и git diff --stat

```
$ git status --short
 M cache.db
?? tests/API/ms/MS_PREDICTOR_RESEARCH.md

$ git diff --stat
 cache.db | Bin 14610432 -> 14610432 bytes
 1 file changed, 0 insertions(+), 0 deletions(-)
```

`cache.db` был изменён до начала этой работы (не трогался). Единственный новый файл — этот отчёт. Production-код, API, schema, зависимости и expected values не менялись.

---

## Статус Phase 0 и границы

- Инвентаризация MS-функциональности: **VERIFIED** (один endpoint, мёртвый код, отсутствие тестов).
- Версия и доступность PyOpenMS: **VERIFIED** (3.5.0; mzML/mzXML/MSP/peak picking/deisotoping/theoretical fragments/matching доступны; MGF отсутствует).
- Научная корректность текущего endpoint'а: **BROKEN** для Cl/Br (усечение), зарядов (несогласованность/отказ), изотопных меток (потеря), m/z (подмена нейтральной массой), анионов (400).
- Независимая валидация: **MISSING / BLOCKED** (нет тестов, NIST юридически закрыт, MassBank/GNPS пригодны, но требуют фильтрации лицензий и загрузки).
- Общий статус Stage MS-REAL Phase 0: **C — AUDIT COMPLETE, IMPLEMENTATION NOT STARTED**. Текущий MS-модуль не является научно корректным MS-инструментом; он реализует только нейтральное изотопное распределение и содержит перечисленные ошибки.

Phase 0 завершён. Реализация не начиналась, Phase 1 не запускалась.

---

# Stage MS-REAL Phase 1 — MS1 Scientific Corrections

Дата: 2026-12-01
Baseline: `e68acf1` (`origin/bigpickle`), ветка `audit/ms`.
PyOpenMS: установленная версия `3.5.0`; `reqs.txt`, `Dockerfile` и зависимости не менялись.

Phase 1 ограничена исправлением MS1. Phase 2 (independent characterization benchmark), MS1 file processing и MS/MS не запускались.

## 1. Повторная проверка Phase 0

Исходный код подтвердил все ключевые наблюдения Phase 0:

- endpoint использовал `CoarseIsotopePatternGenerator(4)`;
- `CalcMolFormula` без `separateIsotopes=True` скрывал isotope labels;
- `m_z` не имел adduct/charge параметров;
- отрицательные заряды приводили к `RuntimeError`;
- общий `except Exception` возвращал все сбои как HTTP 400;
- `_calculate_isotope_pattern*` не имели вызывающих мест.

Дополнительная проверка PyOpenMS 3.5.0 установила, что он принимает изотопные формулы в синтаксисе `(13)C`, `(2)H`, `(15)N`, `(18)O`, `(37)Cl`, `(81)Br`. RDKit может выдать соответствующую информацию через `CalcMolFormula(..., separateIsotopes=True)`. Это позволило исправить потерю isotope labels без самописного расчёта масс.

## 2. Исправления Phase 1

В рамках лимита Phase 1 исправлены три группы наиболее критичных ошибок:

### 2.1. Полная isotope envelope через PyOpenMS

Основным движком остался PyOpenMS. Добавлен `_complete_isotope_distribution`, который увеличивает число слотов генератора `4 → 8 → 16 ...` и проверяет сходимость уже видимых интенсивностей и нового хвоста. Фиксированный лимит 4 больше не используется как конечный результат.

Пики с интенсивностью, округляющейся в публичном ответе до `0.0000`, исключаются. Это сохраняет существующее поле и формат ответа, но не выдаёт нулевые позиции как реальные сигналы.

Проверенные результаты:

| Соединение | Проверенный результат |
|---|---|
| `Br2` | M 25.6948%, M+2 49.9905%, M+4 24.3148% |
| `CHBr3` | присутствуют M+4 = 253.7763 и M+6 = 255.7830 |
| `CCl4` | присутствуют M+4 = 155.8888 и M+6 = 157.8955 |

### 2.2. Сохранение isotope labels

Формула строится через:

```python
rdMolDescriptors.CalcMolFormula(
    mol, separateIsotopes=True, abbreviateHIsotopes=False
)
```

Затем RDKit-токены `[13C]`, `[2H]` и другие преобразуются в синтаксис PyOpenMS `(13)C`, `(2)H`. Поэтому `exact_mass` и isotope pattern относятся к одному isotopologue:

| Вход | Formula перед PyOpenMS | Первый пик |
|---|---|---:|
| `[13CH4]` | `(13)CH4` | 17.0347 |
| `[2H]O[2H]` | `(2)H2O` | 20.0231 |
| `[15NH3]` | `H3(15)N` | 18.0236 |

Естественное распределение остаётся естественным для незаданных атомов. Явно заданная метка не заменяется природной смесью.

### 2.3. Предсказуемые ошибки

Общий механизм обработки ошибок приложения не менялся. В endpoint добавлена локальная классификация:

- `ValueError` от невалидного пользовательского входа → HTTP 400 с существующим сообщением invalid SMILES;
- `RuntimeError` PyOpenMS для неподдерживаемой формулы/заряда → HTTP 400 с безопасным сообщением `Unsupported molecular formula or charge`;
- отсутствие PyOpenMS → HTTP 500 `MS1 engine is unavailable`;
- неожиданный внутренний сбой → логирование через модульный logger и HTTP 500 `MS1 calculation failed`.

Сырые тексты внутренних исключений не возвращаются клиенту. Поведение проверено для невалидного SMILES и отрицательно заряженного ацетата.

## 3. Что намеренно не изменено

Изменение этих функций потребовало бы согласованного изменения публичного контракта, поэтому они зафиксированы как нерешённые:

- `m_z` не переименован и не получил новую семантику молекулярного иона;
- endpoint не получил параметры `adduct`, `charge`, `ionization_mode`;
- neutral mass, ionic mass и m/z для `[M+H]+`, `[M-H]-`, `[M+Na]+`, `[M+K]+`, `[M+NH4]+`, multiply charged ions не разделены в JSON;
- соли и многокомпонентные структуры не получили химически обоснованную политику выбора иона;
- старый мёртвый fallback не удалён в этой фазе.

Фактически PyOpenMS всё ещё получает заряд из строки формулы, когда он поддерживается, но публичный `exact_mass` и поле `m_z` не были молча переопределены. Это оставляет adduct/ionic m/z блокером следующего согласования.

## 4. Regression tests

Добавлен файл `tests/API/ms/test_ms_api.py` с пятью offline-тестами:

1. Br₂, CHBr₃, CCl₄ — отсутствие усечения halogen envelope;
2. `[13C]`, `[2H]`, `[15N]` — сохранение isotope labels;
3. отсутствие нулевых пиков;
4. invalid SMILES → HTTP 400;
5. unsupported negative charge → безопасный HTTP 400.

Эти тесты воспроизводят конкретные ошибки baseline Phase 0. Численные значения сверены с PyOpenMS 3.5.0 и официальной документацией OpenMS API: <https://www.openms.de/doxygen/release/3.5.0/html/> (дата обращения 2026-12-01). Они являются regression/characterization tests текущего движка; независимым экспериментальным benchmark не являются. Такой benchmark отложен в Phase 2 и в этой задаче не выполнялся.

## 5. Результаты тестирования

MS regression tests:

```text
5 passed, 2 warnings
```

NMR и stereochemistry regression suites:

```text
64 passed, 2 warnings
```

Полный pytest:

```text
357 passed, 10 skipped, 2 warnings in 15.22s
```

Warnings — существующие deprecation warnings `anyio` и SQLAlchemy; MS-коду не относятся.

## 6. Изменённые файлы и diff

Изменены/добавлены только два файла Phase 1:

- `rdkit_router.py` — исправленная генерация PyOpenMS envelope, isotope formula conversion, безопасная обработка ошибок;
- `tests/API/ms/test_ms_api.py` — regression tests.

Отчёт дополнен этим разделом в `tests/API/ms/MS_PREDICTOR_RESEARCH.md`.

Текущий `git diff --stat` и статус:

```text
$ git status --short
 M cache.db
 M rdkit_router.py
?? tests/API/ms/
?? tests/API/nmr/NMR_PREDICTOR_RESEARCH.md

$ git diff --stat
 cache.db        | Bin 14610432 -> 14610432 bytes
 rdkit_router.py | ...
```

`cache.db` и незакоммиченный NMR-отчёт существовали до Phase 1 и не изменялись в этой фазе. Коммитов и push не выполнялось.

## 7. Статус Phase 1

- Повторная проверка baseline: **VERIFIED**.
- Halogen envelope и удаление нулевых пиков: **VERIFIED** regression-тестами на PyOpenMS 3.5.0; независимый benchmark не выполнен.
- Isotope labels: **VERIFIED** для проверенных RDKit/PyOpenMS форматов `[13C]`, `[2H]`, `[15N]`.
- Error classification: **PARTIALLY VERIFIED** для проверенных invalid SMILES и unsupported negative charge; инфраструктурные сбои полностью не моделировались.
- Neutral/ionic mass, adducts, m/z и соли: **BLOCKED** до согласования публичного контракта.
- Независимая научная валидация: **BLOCKED** в Phase 1; планируется отдельной Phase 2.
- Общий статус Phase 1: **PARTIALLY VERIFIED**.

Phase 1 завершена в разрешённых границах. Phase 2 и последующие фазы не начинались. Реализация не коммитилась и не отправлялась в remote.

---

# Stage MS-REAL Phase 2.1 — Corrective MS1

**Модель:** DeepSeek V4.1 Flash.

**Режим:** корректирующая фаза. Публичный API, JSON-схема, UI и зависимости не изменялись. Commit и push не выполнялись.

## 1. Baseline и окружение

| Параметр | Значение |
|---|---|
| Ветка | `audit/ms` |
| Baseline commit | `db256712825f262afce618123eaeae3f3d03b637` — `fix(ms): correct MS1 isotope calculations` |
| Python | 3.13.5 |
| RDKit | 2026.03.1 |
| PyOpenMS | 3.5.0 |
| Дата проверки | 2026-12-01 |

Перед изменениями повторно изучены: отчёт Phase 2, реализация `/rdkit/api/ms`, `_pyopenms_formula`, `_complete_isotope_distribution`, тесты Phase 1, фактическое поведение `FineIsotopePatternGenerator` и `ElementDB` в PyOpenMS 3.5.0. Выводы Phase 2 не принимались на веру: ключевые значения пересчитаны независимо по NIST/CIAAW.

## 2. Исходные проблемы, исправленные в Phase 2.1

1. Катионы и многозарядные катионы возвращали HTTP 200 с паттерном, сдвинутым на массу атома водорода на каждый положительный заряд.
2. `CoarseIsotopePatternGenerator` использовал фиксированный шаг 1.003355 Да для всех элементов, поэтому позиции Cl/Br/S/O пиков были смещены.
3. `RuntimeError` и `ValueError` внутренних стадий могли классифицироваться как HTTP 400; текст `ValueError` мог попадать в ответ.

## 3. Что исправлено

### 3.1. Заряженные частицы: явный отказ вместо ложного успеха

Перед расчётом вычисляется суммарный формальный заряд всех атомов RDKit:

```python
net_charge = sum(atom.GetFormalCharge() for atom in mol.GetAtoms())
if net_charge != 0:
    raise HTTPException(
        status_code=400,
        detail="Unsupported molecular formula or charge",
    )
```

Поведение:

| Вход | Было в Phase 1 | Стало в Phase 2.1 |
|---|---|---|
| `CC[NH3+]` | 200, первый пик 47.0730 | 400, контролируемая ошибка |
| `[Na+]` | 200, первый пик 23.9970 | 400 |
| `[K+]` | 200, первый пик 39.9710 | 400 |
| `[NH4+]` | 200, первый пик 19.0417 | 400 |
| `[NH3+]CC[NH3+]` | 200, первый пик 64.0990, без деления на 2 | 400 |
| `C[N+](C)(C)CC[N+](C)(C)C` | 200, первый пик 148.1929 | 400 |
| `CC(=O)[O-]`, `[Cl-]` | 400 | 400 (без регрессии) |

Суммарный заряд `0` не отождествляется с катионом:

| Вход | Поведение |
|---|---|
| `[NH3+]CC(=O)[O-]` (zwitterion) | 200; формула `C2H5NO2`; `exact_mass` 75.032028; первый пик 75.0320, 96.9822 % |
| `[NH4+].[Cl-]` (соль, нетто 0) | 200; нейтральная сумма `H4ClN`; `exact_mass` 53.003227 |

Соли с нетто-зарядом 0 по-прежнему трактуются как суммарная нейтральная формула. Это не ионная политика; ограничение зафиксировано в §5.

### 3.2. Точные позиции изотопных пиков

`CoarseIsotopePatternGenerator` заменён на `FineIsotopePatternGenerator`:

```python
_MS1_FINE_THRESHOLD = 1e-6

return formula.getIsotopeDistribution(
    oms.FineIsotopePatternGenerator(_MS1_FINE_THRESHOLD, False)
)
```

Почему второй аргумент `False`:

- при значении по умолчанию (`use_total_prob=True`) PyOpenMS 3.5.0 для элементов с суммой распространённостей немного меньше 1 (например, Si) возвращает неполный паттерн или нефинитное значение;
- режим `False` использует индивидуальный относительный порог пика и стабилен для TMS/Si;
- порог `1e-6` находится ниже разрешения публичного вывода: интенсивности округляются до 0.0001 %, поэтому видимые пики не отсекаются генератором.

Проверенные точные позиции:

| Молекула | Пик | `m_z` endpoint | Интенсивность, % |
|---|---|---:|---:|
| Br₂ | M | 157.8367 | 25.6948 |
| Br₂ | M+2 | 159.8346 | 49.9905 |
| Br₂ | M+4 | 161.8326 | 24.3148 |
| CHBr₃ | M+4 | 253.7587 | 36.5756 |
| CHBr₃ | M+6 | 255.7567 | 11.8600 |
| CCl₄ | M+4 | 155.8695 | 20.0182 |
| CCl₄ | M+6 | 157.8666 | 4.2700 |
| CCl₄ | M+8 | 159.8636 | 0.3416 |
| CH₂Cl₂ | M+2 | 85.9504 | 36.3271 |
| CH₂BrCl | M+2 (³⁷Cl) | 129.9008 | 36.9490 |
| SF₆ | M | 145.9625 | 94.9300 |
| SF₆ | M+2 | 147.9583 | 4.2900 |
| TMS | M | 88.0708 | 88.2045 |
| Бензол | M | 78.0470 | 93.6847 |
| Этанол | M | 46.0419 | 97.5663 |

Шаг Br₂ M→M+2 теперь 1.9979 Да, CCl₄ M→M+2 — 1.9971 Да, а не 1.003355 Да. Оба значения совпадают с разностью масс соответствующих изотопов Cl/Br.

### 3.3. Классификация ошибок

| Сценарий | HTTP | `detail` |
|---|---:|---|
| Невалидный SMILES | 400 | `Invalid SMILES string` |
| Ненулевой суммарный заряд | 400 | `Unsupported molecular formula or charge` |
| Неизвестный изотоп (`[14CH4]`) | 400 | `Unsupported molecular formula or charge` |
| PyOpenMS недоступен | 500 | `MS1 engine is unavailable` |
| Ошибка генерации распределения (`RuntimeError`/`ValueError`) | 500 | `MS1 calculation failed` |

Внутренний текст исключения не возвращается. `ValueError` больше не перехватывается широко с `str(e)`. Ошибка разбора формулы PyOpenMS (`[14C]`) остаётся контролируемой ошибкой клиента; ошибки стадии распределения относятся к серверным.

Старый цикл сходимости `_complete_isotope_distribution` удалён вместе с его `RuntimeError("isotope distribution did not converge")`. Поэтому конкретная прежняя мисклассификация сходимости больше не существует; любая ошибка стадии распределения теперь даёт 500. Это проверено инъекцией `RuntimeError` и `ValueError`.

## 4. Независимые эталоны и точность

Эталоны получены независимой свёрткой таблиц NIST/CIAAW, без вызова production-кода. Сравнение с endpoint:

| Молекула | max \|Δm\|, Да | max \|ΔI\|, п.п. |
|---|---:|---:|
| Бензол | 0.000000 | 0.0000 |
| Этанол | 0.000010 | 0.0000 |
| Br₂ | 0.000002 | 0.0000 |
| CHBr₃ | 0.000003 | 0.0000 |
| CCl₄ | 0.000000 | 0.0000 |
| CH₂Cl₂ | 0.000000 | 0.0000 |
| CH₂BrCl | 0.000001 | 0.0000 |
| SF₆ | 0.000001 | 0.0600 |
| TMS | 0.000000 | 0.0143 |

Позиции совпадают в пределах 10 µДа (публичный вывод округлён до 0.1 мДа). Остаточные расхождения интенсивностей объясняются различием справочных распространённостей NIST/CIAAW и таблиц `ElementDB` PyOpenMS (S, Si), а не ошибкой свёртки.

### 4.1. Производительность и крупные молекулы

| Молекула | Пиков после округления | Время | Первый пик |
|---|---:|---:|---:|
| C₁₀₀₀H₂₀₀₂ | 125 | 0.0048 s | 14017.6657 |
| C₅₀₀₀H₁₀₀₀₂ | 466 | 0.0262 s | 70104.3465 |

Для C₅₀₀₀ первый пик не равен `exact_mass` (70080.265970): полностью ¹²C-изотополог имеет вероятность порядка 10⁻²⁴ и статистически не наблюдаем. Это корректное свойство распределения, а не ошибка позиционирования. Оно дополнительно показывает, что `exact_mass` и первый пик — разные физические величины для больших молекул.

### 4.2. Источники

Дата обращения — 2026-12-01.

- NIST CODATA 2022: <https://physics.nist.gov/cgi-bin/cuu/Value?mp>, <https://physics.nist.gov/cgi-bin/cuu/Value?me>, <https://physics.nist.gov/cgi-bin/cuu/Value?u>
- NIST Atomic Weights and Isotopic Compositions: <https://physics.nist.gov/PhysRefData/Compositions/>
- CIAAW (IUPAC): <https://www.ciaaw.org/>
- OpenMS 3.5.0 API: <https://www.openms.de/doxygen/release/3.5.0/html/>
- RDKit documentation: <https://www.rdkit.org/docs/>

## 5. Что не исправлено и почему

| Ограничение | Статус | Причина |
|---|---|---|
| `m_z` как истинный m/z для ионов | **BLOCKED** | Требует согласования публичной семантики и, вероятно, новых полей `charge`/`adduct` |
| Adducts `[M+H]+`, `[M-H]-`, `[M+Na]+` и т.д. | **NOT IMPLEMENTED** | Нет параметров и полей; в этой фазе запрещено менять контракт |
| Ионные формы солей | **PARTIALLY VERIFIED** | Соль с нетто-зарядом 0 суммируется в нейтральную формулу; политики активного иона нет |
| `exact_mass` vs первый пик для B, Li, Fe, U, Sn | **BLOCKED** | `exact_mass` — моноизотопная масса по принятой конвенции, первый пик — самый лёгкий изотополог; новые поля не добавлялись |
| UI-подпись `m/z` для `m_z` | **BLOCKED** | UI и JavaScript не изменялись |
| Заряженные виды | **NOT IMPLEMENTED** | Теперь явно отклоняются 400; корректный ionic m/z отложен до согласования контракта |

Значения для элементов, где самый лёгкий изотоп не является самым распространённым:

| Вид | `exact_mass` | Первый пик | Δ, Да |
|---|---:|---:|---:|
| `[B]` | 11.009305 | 10.0129 | −0.9964 |
| `B(OH)3` | 62.017524 | 61.0212 | −0.9963 |
| `[Li]` | 7.016005 | 6.0151 | −1.0009 |
| `[Fe]` | 55.934937 | 53.9396 | −1.9953 |
| `[U]` | 238.050788 | 234.0410 | −4.0098 |
| `[Sn]` | 119.902195 | 111.9048 | −7.9974 |

Эти значения не «смешиваются»: тест отдельно проверяет `exact_mass` и первый пик. Публичная схема не позволяет явно назвать каждую величину, поэтому ограничение остаётся BLOCKED до решения по контракту.

## 6. Тесты и их независимость

`tests/API/ms/test_ms_api.py` переработан:

- все проверки endpoint идут через FastAPI `TestClient`, а не только через прямой вызов функции;
- эталонные массы/интенсивности вычисляются независимой свёрткой NIST/CIAAW прямо в тесте;
- проверяются точные позиции и интенсивности для бензола, этанола, Br₂, CHBr₃, CCl₄, CH₂Cl₂, CH₂BrCl, SF₆, TMS;
- проверяется отсутствие универсального шага 1.003355 Да для Cl/Br;
- проверяется отказ для 6 катионов, включая +2;
- проверяется сохранение безопасного отказа для анионов;
- проверяется zwitterion с нетто-зарядом 0;
- проверяется различие `exact_mass` и первого пика для B/Li/Fe/U/Sn;
- проверяются 500-ветки: `RuntimeError`, `ValueError`, отсутствие PyOpenMS;
- проверяется отсутствие утечки внутреннего текста;
- сохранены проверки изотопных меток и невалидного SMILES.

### 6.1. Mutation-проверка на baseline Phase 1

Новые тесты запущены во временной копии репозитория с `rdkit_router.py` из commit `db25671` (pre-Phase-2.1). Результат: **19 failed, 12 passed**.

Падают на baseline (то есть действительно ловят исправленные дефекты):

- 9 parametrized-тестов точных позиций/интенсивностей (бензол, этанол, Br₂, CHBr₃, CCl₄, CH₂Cl₂, CH₂BrCl, SF₆, TMS);
- тест полноты Cl/Br-огибающей;
- тест шага Cl/Br;
- 6 тестов отказа катионов;
- 2 теста классификации внутренних ошибок (baseline возвращал 400 вместо 500).

Проходят на baseline (не относятся к исправляемым дефектам): анионы, zwitterion, B/Li/Fe/U/Sn, изотопные метки, invalid SMILES, неизвестный изотоп, отсутствие PyOpenMS. Это ожидаемо: данные сценарии либо уже работали, либо не входят в три исправляемые проблемы.

## 7. Результаты pytest

```text
$ python3 -m pytest -q tests/API/ms/test_ms_api.py
31 passed, 2 warnings in 1.63s

$ python3 -m pytest -q
383 passed, 10 skipped, 2 warnings in 14.78s
```

Warnings — существующие deprecation warnings `anyio` и SQLAlchemy; к MS-коду не относятся.

## 8. Изменённые файлы и Git

Изменены только:

- `rdkit_router.py` — единственный production-модуль;
- `tests/API/ms/test_ms_api.py` — regression-тесты;
- `tests/API/ms/MS_PREDICTOR_RESEARCH.md` — этот раздел.

```text
$ git diff --stat
 cache.db                              | Bin 14610432 -> 14610432 bytes
 rdkit_router.py                       | 140 ++++++++++++++++++++++----------------------
 tests/API/ms/MS_PREDICTOR_RESEARCH.md | 274 +++++++++++++++++++++++++++++++++++++
 tests/API/ms/test_ms_api.py           | 309 +++++++++++++++++++++++++++++++++++++-------
 4 files changed, 610 insertions(+), 113 deletions(-)

$ git status --short
 M cache.db
 M rdkit_router.py
 M tests/API/ms/MS_PREDICTOR_RESEARCH.md
 M tests/API/ms/test_ms_api.py
```

`cache.db` был изменён до Phase 2.1, не трогался и не входит в работу. Его MD5 до и после: `b3814f1e7a3c3a4ec24796de20db55d6`. `reqs.txt`, `Dockerfile`, NMR, UI, `chem.db`, endpoint и JSON-схема не изменялись. Commit и push не выполнялись.

## 9. Статусы Phase 2.1

| Свойство | Статус |
|---|---|
| Отказ для катионов и многозарядных катионов | **VERIFIED** |
| Сохранение безопасного отказа для анионов | **VERIFIED** |
| Zwitterion с нетто-зарядом 0 как нейтральный вид | **VERIFIED** |
| Точные позиции изотопных пиков (fine generator) | **VERIFIED** (≤ 10 µДа против NIST/CIAAW-свёртки) |
| Интенсивности изотопных пиков | **VERIFIED** (≤ 0.06 п.п.) |
| Отсутствие универсального шага 1.003355 Да для Cl/Br | **VERIFIED** |
| Классификация 400/500 и отсутствие утечки текста | **VERIFIED** для проверенных веток |
| B/Li/Fe/U/Sn: различие `exact_mass` и первого пика | **PARTIALLY VERIFIED**; семантика полей **BLOCKED** |
| Соли с нетто-зарядом 0 | **PARTIALLY VERIFIED** как нейтральная сумма |
| Ионные соли, adducts, ionic m/z | **NOT IMPLEMENTED** |
| `m_z` как истинный m/z и UI-подпись | **BLOCKED** |
| MS1 в целом | **PARTIALLY VERIFIED**; заряженные виды намеренно не поддерживаются |

## 10. Итог Phase 2.1

Phase 2.1 закрывает три критические проблемы, не меняя публичный контракт:

1. заряженные виды больше не дают правдоподобный неверный результат — они явно отклоняются 400;
2. изотопные пики используют реальные массы изотопов, а не углеродный шаг;
3. внутренние ошибки распределения возвращают 500 и не раскрывают внутренний текст.

Оставшиеся вопросы — не ошибки расчёта, а вопросы публичной семантики: `m_z`, adducts, ionic m/z, `exact_mass` для элементов с аномальным изотопным составом и ионная политика солей. Их нельзя решать скрытым изменением API; требуется отдельное согласование контракта.

**Phase 2.1 остановлена.** mzML/mzXML, MS/MS, MSP/MGF, новые endpoints и зависимости не добавлялись. Commit и push не выполнялись.
