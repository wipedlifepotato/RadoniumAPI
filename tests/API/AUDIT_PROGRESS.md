# Audit progress

| module | status | tests before | tests after | P | C | E | S | open questions |
|---|---|---|---|---|---|---|---|---|
| environment / baseline | VERIFIED | n/a | 288 passed, 10 skipped | done | - | - | - | pytest installed only in /tmp/opencode venv |
| stereochemistry / stereoisomers | PARTIALLY VERIFIED | 0 | 16 new; full suite 304 passed, 10 skipped | done | done | - | meso/E-Z sources | tryEmbedding heuristic; maxIsomers=1024; no truncation field allowed |
| stereochemistry / get_chiral | PARTIALLY VERIFIED | 0 | same suite | done | done | - | - | E/Z not reported by design |
| stereochemistry / render + similarity + cluster | PARTIALLY VERIFIED | 0 | unchanged | observed | - | - | - | no spec for useChirality; not fixed in this iteration |

Fail-without-fix: 5 spec-тестов падают в отдельном worktree на дофиксном коммите `fc489e8` и проходят после фикса. Characterization-тесты (11) зелёные до и после.

Статусы: NOT AUDITED · AUDITING · BUG CONFIRMED · FIXED · TESTED · VERIFIED · PARTIALLY VERIFIED · BLOCKED.

VERIFIED не выставляется только на основании зелёных тестов: требуется независимый эталон уровня S и отсутствие непроверенных ограничений.
