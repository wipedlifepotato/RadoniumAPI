# Audit progress

| module | status | tests before | tests after | P | C | E | S | open questions |
|---|---|---|---|---|---|---|---|---|
| environment / baseline | VERIFIED | n/a | 288 passed, 10 skipped | done | - | - | - | pytest installed only in /tmp/opencode venv |
| stereochemistry / stereoisomers | PARTIALLY VERIFIED | 0 | 26 in direction; full suite 314 passed, 10 skipped | done | done | - | meso/E-Z/sugar sources | tryEmbedding heuristic; cap disclosure only in text |
| stereochemistry / get_chiral | PARTIALLY VERIFIED | 0 | same suite | done | done | - | PubChem counts | E/Z not reported by design |
| stereochemistry / cyclic sugars (assigned) | VERIFIED | 0 | 6 PubChem/ChEBI cases | done | done | - | PubChem counts + InChIKeys | none for the checked structures |
| stereochemistry / oligosaccharide enumeration | PARTIALLY VERIFIED | 0 | cap test + observations | done | done | - | RDKit docs + Chem Rev | only 1024 of 16384 configurations for raffinose; cap disclosed in `formula` |
| stereochemistry / render + similarity + cluster | PARTIALLY VERIFIED | 0 | unchanged | observed | - | - | - | no spec for useChirality; not fixed in this iteration |
| NMR / multiplicity, equivalence, groups | PARTIALLY VERIFIED | 0 | 36 in direction; full suite 352 passed, 10 skipped | done | done | - | OpenStax 13.4/13.6/13.7/13.11 | OH/NH and J constants out of scope |
| generic reaction API diagnostics | TESTED | 0 | 42 targeted tests passed | done | done | - | `maxProducts` cap is possible, truncation remains unknown at cap | Stage 2 POST/multi-reactant contract deferred |
| RECAP endpoint/UI | VERIFIED AS RULE-BASED FRAGMENTATION | 0 | 3 RECAP tests; combined targeted suite 45 passed | done | done | - | RDKit node has no stable public broken-bond identifier | Full planner deferred |
| retrosynthesis engine evaluation | DEFERRED | n/a | research notes only | - | - | - | model/data licenses and CPU benchmark remain open | target: i5-6400, 24 GB RAM |

Fail-without-fix: 5 spec-тестов падали на `fc489e8`; отдельный тест `test_spec_cap_reached_is_disclosed` падает на `9421fae` в отдельном worktree. Для ЯМР: 20 spec-тестов падают в отдельном worktree на `18e3d9b` (1 проходит — этанольный `t` как случайно верное поведение), после фикса 36 зелёных. `git stash` не использовался. Characterization-тесты зелёные до и после (два уточнены: они фиксировали баго-поведение — дублирование сигналов; заменены spec-тестами с цитатами OpenStax).

Статусы: NOT AUDITED · AUDITING · BUG CONFIRMED · FIXED · TESTED · VERIFIED · PARTIALLY VERIFIED · BLOCKED.

VERIFIED не выставляется только на основании зелёных тестов: требуется независимый эталон уровня S и отсутствие непроверенных ограничений.
