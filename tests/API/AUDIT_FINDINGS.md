# AUDIT_FINDINGS — настолько подробно, насколько позволяет доказательство

Все даты получения источников: **2026-12-01**. Наблюдения сняты с commit `fc489e8`, RDKit 2026.03.1.

## F-01. `formula` и `max_theoretical_stereoisomers` выдают 2^N за число стереоизомеров

- **Уровень:** C + S. **Серьёзность:** высокая. **Статус:** BUG CONFIRMED.
- **Воспроизведение:** `GET /rdkit/api/stereoisomers?smiles=OC(=O)C(O)C(O)C(=O)O` → `count: 3`, но `max_theoretical_stereoisomers: 4`, `formula: "2^2 = 4"`.
- **Причина:** `rdkit_router.py:2198` (`2 ** num_chiral`) и `:2214` (`f"2^{num_chiral} = {max_theoretical}"`) подают верхнюю границу как фактическое число; `unique=True` убирает мезо-эквиваленты, но ответ это не объясняет.
- **Доказательство S:** OpenStax, Organic Chemistry 5.7: *"Thus, tartaric acid exists in three stereoisomeric forms: two enantiomers and one meso form."* https://openstax.org/books/organic-chemistry/pages/5-7-meso-compounds
- **Второе воспроизведение:** полностью заданный `C[C@H](O)C(=O)O` → `count: 1`, `formula: "2^1 = 2"`.
- **Минимальное исправление:** оставить ключи и типы, но явно пометить 2^N как upper bound и показать число реально перечисленных уникальных изомеров; исправить докстринг.

## F-02. `chiral_centers_count` недочитывает стереоцентры (legacy CIP)

- **Уровень:** C. **Серьёзность:** высокая. **Статус:** BUG CONFIRMED.
- **Воспроизведение:** 24-атомная цепь `CC(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C(O)C` → API `chiral_centers_count: 10`, `formula: "2^10 = 1024"`.
- **Причина:** `Chem.FindMolChiralCenters(..., includeUnassigned=True)` используется по умолчанию legacy-реализацией (`rdkit_router.py:2196`, `app.py:235`).
- **Доказательство (независимая проверка в той же библиотеке):** `Chem.FindPotentialStereo(m)` → 11 элементов; `FindMolChiralCenters(..., useLegacyImplementation=False)` → 11 центров.
- **Доказательство документации:** RDKit Book: *"The legacy approach uses an adaptation of an approximate algorithm ... the CIP codes which it assigns are only truly correct for simple examples."* https://www.rdkit.org/docs/RDKit_Book.html ; `rdmolops`: *"known to incorrectly assign CIP labels in some cases"* https://www.rdkit.org/docs/source/rdkit.Chem.rdmolops.html
- **Минимальное исправление:** `useLegacyImplementation=False` в двух точках вызова.

## F-03. E/Z не учитываются в `chiral_centers_count` и `max_theoretical_stereoisomers`

- **Уровень:** C. **Статус:** BUG CONFIRMED.
- **Воспроизведение:** `C/C=C/C` и `C/C=C\C` → `chiral_centers_count: 0`, `max_theoretical_stereoisomers: 1`, `formula: "2^0 = 1"`, хотя `Chem.FindPotentialStereo` находит один `Bond_Double` стереоэлемент.
- **Причина:** `FindMolChiralCenters` возвращает только тетраэдрические центры; `EnumerateStereoisomers` перечисляет и двойные связи.
- **Доказательство документации:** RDKit API docs: *"A small example with 3 chiral atoms and 1 chiral bond (16 theoretical stereoisomers)"*, *"double bond stereochemistry is also included"*. https://www.rdkit.org/docs/source/rdkit.Chem.EnumerateStereoisomers.html
- **Минимальное исправление:** считать upper bound как 2^(число всех стереоэлементов `FindPotentialStereo`), не только тетраэдрических центров. Поле `chiral_centers` остаётся списком атомных центров (контракт не меняется).

## F-04. Пример в докстринге невоспроизводим

- **Уровень:** P + C. **Статус:** BUG CONFIRMED.
- `rdkit_router.py:2174-2187`: пример `smiles=CC(O)C` → 2 стереоизомера, 1 хиральный центр. `CC(O)C` — пропан-2-ол; реальный ответ: `count: 1`, `chiral_centers: []`, `stereoisomers: ["CC(C)O"]`.
- **Минимальное исправление:** заменить на `CC(O)C(=O)O` (молочная кислота) с реально наблюдаемыми значениями.

## F-05. `tryEmbedding=True` может терять валидные стереоизомеры

- **Уровень:** C. **Статус:** UNVERIFIED IN PROJECT (риск зафиксирован, не исправляется).
- Документация RDKit: *"NOTE that this is computationally expensive and is just a heuristic that could result in stereoisomers being lost."* https://www.rdkit.org/docs/source/rdkit.Chem.EnumerateStereoisomers.html
- В наших зондах потери не наблюдались. Не выдавать гипотезу за подтверждённый баг; оставить ограничением.

## F-06. `maxIsomers=1024` усекает перечисление без признака в ответе

- **Уровень:** P + C. **Статус:** BUG CONFIRMED IN PROJECT (после проверки на олигосахариде).
- Документация RDKit: *"the maximum number of isomers to yield, if the number of possible isomers is greater than maxIsomers, a random subset will be yielded. If 0, all isomers are yielded."* Default `maxIsomers=1024`.
- **Воспроизведение:** раффиноза без заданной стереохимии (PubChem CID 439242, SMILES с удалёнными `@`) → 14 стереоэлементов, `max_theoretical_stereoisomers: 16384`, `count: 1024`, `formula: "2^14 = 16384 (upper bound; 1024 unique enumerated)"`, время ~128 с. Признака усечки нет; ответ не говорит, что это подмножество.
- Контроль: у 24-атомной цепи уникальных изомеров ровно 1024 и два запроса дали идентичные списки — там усечки нет, недетерминизм не зафиксирован.
- **Минимальное исправление:** при `count == 1024` добавить в уже существующую строку `formula` пометку «cap reached, result may be a subset». Новое поле `truncated` не добавлять. `maxIsomers=0` не включать: полное перечисление 16384 изомеров с `tryEmbedding` непрактично.

## F-09. Циклические сахара и олигосахариды: сверка с реальными структурами

- **Уровень:** C + S. **Статус:** VERIFIED (счётчики совпадают с внешними эталонами).
- Источник структур: PubChem PUG REST, получено 2026-12-01; источник InChI-семантики: InChI Trust Technical FAQ §8.1/§13.1 (*"Tetrahedral stereochemistry is encoded in the /t sublayer"*, *"this block encodes stereochemistry and isotopic substitution information"*).

| Структура | Источник | Реальное число стереоцентров | API `chiral_centers_count` | InChIKey совпал |
|---|---|---|---|---|
| α-D-глюкопираноза | ChEBI:17925 fixture / PubChem | 5 | 5 | да (WQZGKKKJIJFFOK-DVKNGEFBSA-N) |
| β-D-глюкопираноза | PubChem | 5 | 5 | да (WQZGKKKJIJFFOK-VFUOTHLCSA-N) |
| сахароза, CID 5988 | PubChem `DefinedAtomStereoCount` = 9 | 9 | 9 | да (CZMRCDWAGMRECN-UGDNZRGBSA-N) |
| мальтоза, CID 6255 | PubChem = 10 | 10 | 10 | да (GUBGYTABKSRVRQ-QUYVBRFLSA-N) |
| лактоза, CID 6134 | PubChem = 10 | 10 | 10 | да (GUBGYTABKSRVRQ-DCSYEGIMSA-N) |
| раффиноза, CID 439242 | PubChem = 14 | 14 | 14 | да (MUPFEKGTMRGPLJ-ZQSKZDJDSA-N) |

- Циклизация даёт новый C1-стереоцентр: IUPAC Blue Book P-102.3.4.2.1 — *"In the cyclic form, the configuration of the newly created chirality center 'C-1' must be expressed ... The two stereoisomers are called 'anomers' ... 'α' and 'β'"*. И BAC: *"The hemiacetal carbon atom (C-1) becomes a new stereogenic center"* (organicchemistrydata.org/reusch/virtualtext/carbohydrates/).
- Открытая глюкоза без стереохимии: 4 центра → 16 изомеров (RPI/Wayback: *"The six-carbon aldoses have 4 asymmetric centers, and thus 16 stereoisomers (8 D-sugars and 8 L-sugars)"*); циклическая — 5 центров → 32 конфигурации. API дало 16 и 32 соответственно.
- Незаданная сахароза → 512, мальтоза/лактоза → 1024 уникальных изомеров (2^9, 2^10), все уникальны, потерь от `tryEmbedding` не зафиксировано.
- Важное разграничение (Chem Rev 2024, PMC11046441): *"In present living organisms, 3 of the 16 possible aldohexoses are physiologically relevant"*; RDKit docs: *"Because the molecule is constrained, not all of those isomers can actually exist."* Перечисление — конфигурационное пространство, не каталог известных сахаров.

## F-07. `@`/`@@` не тождественны R/S — подтверждено, но в коде не исправляется

- **Уровень:** C + S. **Статус:** VERIFIED (свойство SMILES, а не баг проекта).
- OpenSMILES: *"SMILES uses an atom-centered chirality specification, in which the atom's left-to-right order in the SMILES string itself is used as the basis for the chirality marking."* http://opensmiles.org/opensmiles.html
- Daylight: *"Instead of using a rule-based numbering scheme to order neighbor atoms of a chiral center, orientations are based on the order in which neighbors occur in the SMILES string."* https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html
- Наблюдение: `C[C@H](O)C(=O)O` → CIP `S`; `C[C@@H](O)C(=O)O` → CIP `R`.

## F-08. Сахара: комбинаторное пространство ≠ известные соединения

- **Уровень:** S. **Статус:** VERIFIED как требование к формулировкам.
- OpenStax 25.4: *"Aldohexoses have four chirality centers and a total of 24 = 16 possible stereoisomers, or eight D,L pairs of enantiomers."*; *"Only D-glucose ... and D-galactose ... are widely distributed in nature."* https://openstax.org/books/organic-chemistry/pages/25-4-configurations-of-the-aldoses
- Endpoint перечисляет конфигурационное пространство; он **не** возвращает известные сахара. Докстринг должен явно говорить об этом.

## Не подтверждено / не исправлялось

- IUPAC Gold Book (pseudoasymmetry, lowercase `r`/`s`) — HTTP 403, цитата не получена.
- `/api/similarity`, `/compare`, `/cluster` не используют `useChirality=True`; энантиомеры дают одинаковые отпечатки. Спецификация ожидаемого поведения отсутствует → не исправлять без доказательства.
- `/api/convert` отдаёт `canonical_smiles` без стерео (явно помечено в коде), стерео есть в `isomeric_smiles` — это заявленное поведение, не баг.
- Канонические SMILES нестабильны между версиями RDKit: https://www.rdkit.org/docs/BackwardsIncompatibleChanges.html — тесты не должны сравнивать конкретные строки канонических SMILES между версиями.

## Этап 2 — ЯМР (`/rdkit/api/nmr`)

Все источники получены **2026-12-01**, Observations: `nmr/baseline/observations.json` (24 зонда, commit `18e3d9b`).

### Источники (уровень S)

| Источник | Цитата | Что обосновывает |
|---|---|---|
| OpenStax 13.6 https://openstax.org/books/organic-chemistry/pages/13-6-spin-spin-splitting-in-1h-nmr-spectra | *"As a general rule, called the n + 1 rule, protons that have n equivalent neighboring protons show n + 1 peaks in their NMR spectrum."*; *"RULE 1 Chemically equivalent protons don't show spin–spin splitting."*; Table 13.4: 0 Singlet, 1 Doublet, 2 Triplet, 3 Quartet, 6 Septet | F-10, F-11 |
| OpenStax 13.7 https://openstax.org/books/organic-chemistry/pages/13-7-1h-nmr-spectroscopy-and-proton-equivalence | *"the six –CH3 hydrogens on C1 and C4 are identical ... and would show an identical NMR absorption"*; *"The doublet is due to signal splitting of the six equivalent methyl protons by the single –CHBr– proton ... Integration confirms the expected 6 : 1 ratio."* | F-11 |
| OpenStax 13.4 https://openstax.org/books/organic-chemistry/pages/13-4-chemical-shifts-in-1h-nmr-spectroscopy | Table 13.3: `Alkyl (primary) —CH3 0.7–1.3`, `Alkyl (secondary) —CH2— 1.2–1.6`, `Alcohol, ether 3.3–4.5`, `Aryl Ar—H 6.5–8.0`, `Aldehyde 9.7–10.0`, `Carboxylic acid 11.0–12.0`, `Methyl ketone 2.0–2.4`; *"The –OCH3 protons absorb around 3.5 to 4.0 δ because they are on carbon bonded to oxygen."* | F-12, F-13 |
| OpenStax 13.11 https://openstax.org/books/organic-chemistry/pages/13-11-characteristics-of-13c-nmr-spectroscopy | *"Carbons bonded to oxygen, nitrogen, or halogen absorb downfield (to the left) of typical alkane carbons."*; *"sp3-hybridized carbons generally absorb from 0 to 90 δ, while sp2 carbons absorb from 110 to 220 δ."*; ethyl acrylate: *"The actual absorptions are at 14.1, 60.5, 128.5, 130.3, and 166.0 δ."*; *"a single sharp resonance line is observed for each different carbon atom."* | F-14, F-11 |

### F-10. Мультиплетность захардкожена

- **Уровень:** C + S. **Статус:** BUG CONFIRMED.
- Код: `rdkit_router.py:1519` — `"multiplicity": "s" if is_near_carbonyl else "t"`.
- Наблюдения: молочная кислота CH3 (1 соседний H) → `t`, должен `d`; изопропанол (1 соседний H) → `t`, должен `d`; трет-бутанол (0 соседних H) → `t`, должен `s`; метанол и метилформиат (0) → `t`, должен `s`; ацетальдегид (1) → `s`, должен `d`.
- Контроль: этанол и пропионовая кислота дают `t` случайно (2 соседних H) — characterization сохраняется.
- **Минимальное исправление:** считать `n` по соседним неэквивалентным H; `s/d/t/q/septet/m`.

### F-11. Эквивалентные протоны и симметричные углероды дублируются

- **Уровень:** C + S. **Статус:** BUG CONFIRMED.
- Наблюдения: трет-бутанол — 3 строки CH3 по 3H вместо одной на 9H; ацетон/изопропанол — 2 строки по 3H вместо одной на 6H; бензол — 6 линий 13C вместо одной.
- **Минимальное исправление:** группировать по каноническому рангу RDKit, суммировать `integration`, для 13C оставлять одного представителя.

### F-12. Не обнаруживаются целые классы протонов

- **Уровень:** C + S. **Статус:** BUG CONFIRMED.
- Бензол и циклогексан → `proton_nmr.shifts == []`; этанол не возвращает CH2, лактозо-подобные сахара — ни одного CH/O-CH; молочная кислота не возвращает CH. При этом в `locales/*.ini` уже есть неиспользуемые ключи `nmr_methylene`, `nmr_methine`, `nmr_methoxy`, `nmr_alpha_oxygen`, `nmr_alkene`, `nmr_aromatic`, `nmr_aldehyde`, а README обещает оценку 1H-сдвигов.
- **Минимальное исправление:** добавить обработку CH2/CH/O-CH/OCH3/Ar-H/CHO через уже существующие локализованные ключи; схема ответа не меняется.

### F-13. Метокси- и O-алкильные протоны получают алифатический диапазон

- **Уровень:** C + S. **Статус:** BUG CONFIRMED.
- Метилформиат `COC=O`: OCH3 → `[0.8, 1.2]` + `t`; реально ~3.5–4.0 и синглет. OpenStax 13.4: *"The –OCH3 protons absorb around 3.5 to 4.0 δ"*.
- **Минимальное исправление:** диапазон `3.3–4.5`, мультиплетность по n+1.

### F-14. 13C при гетероатоме не смещён вниз по полю

- **Уровень:** C + S. **Статус:** BUG CONFIRMED.
- Этанол CH2 → `[15, 45]`; метанол → `[10, 30]`; OpenStax: O–C в этилакрилате `60.5 δ`, *"Carbons bonded to oxygen, nitrogen, or halogen absorb downfield"*.
- **Минимальное исправление:** отдельный диапазон `[50, 90]` для углерода, связанного с O/N/галогеном одиночной связью; алкены → `[110, 160]`.

### Не подтверждено / не исправляется

- Точные J-константы: потребовали бы новое поле ответа (запрещено).
- OH/NH за исключением COOH: обменные протоны; OpenStax 13.6 называет OH *"broad one-proton singlet"*. В этой итерации не добавляются, ограничение зафиксировано в SPEC.
- Суб-агент по научным источникам завершился ошибкой «Free usage limit reached»; все цитаты выше получены напрямую основным агентом.
