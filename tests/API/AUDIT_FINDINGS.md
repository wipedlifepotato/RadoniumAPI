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
