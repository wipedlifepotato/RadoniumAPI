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

Phase 0 завершён. Реализация не начиналась, Phase 1 не запускалась. Останавливаюсь.