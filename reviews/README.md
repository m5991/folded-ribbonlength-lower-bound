# What was reviewed, by whom, and what changed

All reviewers were AI systems. None of them is a substitute for a human referee.

| Reviewer | What it saw | Verdict | Changes made |
| --- | --- | --- | --- |
| Referee A (Claude Opus, separate session, no tools) | the full proof, asked only to find errors | no error found, 5 minor points | wording of the collars, of rule (L3) and of the parametrisation of the rods |
| Referee B (Claude Fable, separate session, no tools) | the full proof, asked only to find errors | no error found, 6 small imprecisions | the curve C in Proposition 4 and its isotopy to the core, the remark on diagrams that are not regular |
| Referee C (Claude Opus, fresh agent with programs) | statement, proof, the 22g page and its source preprint | no error found; one small gap in a remark and one wrong reason in an explanatory sentence (neither is used in the proof) | the remark now treats different values of δ; the sentence is corrected; a remark on triangular faces was added |
| Referee D (a separate AI reviewer with web access, 30 December 2026) | the full proof, the 22g page, its source preprint and the literature | no error found in the proof; but the common bound $\sqrt3$ is a corollary of known results (Denne and Patterson, Lemma 3; Schwartz; Montgomery and Schwartz), which the first version had overlooked | the README, the text after the theorem and Section 8 now say that this bound was known, and what is new; the short argument for nonsplit boundary curves was added |

Referees A to D read `PROOF.md` when it proved $\ell\ge\sqrt3\,w$ for Möbius ribbons. The stronger bound for knotted Möbius ribbons (`MOEBIUS.md`) was added later and was read by:

| Reviewer | What it saw | Verdict | Changes made |
| --- | --- | --- | --- |
| Referee E (Claude Fable, separate session, no tools) | `MOEBIUS.md`, asked only to find errors; it recomputed every step | no error found | four explanatory sentences |
| Referee F (an AI system that coordinates this work) | `MOEBIUS.md`, with its own floating-point check of every constant | no error found; one missing credit (Brown and Schwartz, arXiv:2310.10000) | the credit was added to the README and to Section 8 of `PROOF.md` |
| Referee G (a fresh agent with programs that saw only the statement and the proof) | `MOEBIUS.md` and its interface to Proposition 4; it also read the lift and the part on annuli once | no error found; every formula recomputed; one missing half sentence (neighbourhoods inside the open set of generic directions) and points of notation | repaired; its own program for the constants is now `checks/moebius_second_check.py` |

Referee C also attacked the statements with its own programs (`../experiments/`, floating point):

* Lemma 2: about 32,000 random Möbius bands with a valid layer order; two disjoint perpendicular rods always exist. Without a layer order
  they can be missing, as expected.
* The shortest Möbius band found with a valid layer order has length 1.73208 (3 folds); without a layer order 1.642 is possible.
* Proposition 4: 22,244 pairs of a ribbon and a valid layer order; whenever some direction has no four alternating rods, the invariants computed for the centreline are those of
  the unknot. All 733 pairs with a nontrivial invariant have the four rods in every tested direction.
* The lift of Section 2 never failed when the rules (L1) to (L3) hold, and it does fail in many cases when a rule is dropped.

Limits of these tests: the knot test uses two values of the Alexander polynomial only, so a knot with trivial values would pass as an unknot.

Referee G also tested `MOEBIUS.md` with its own programs (floating point, evidence only): the lemmas on 3035 random motions and 483,216 pairs; the proof of the main inequality replayed step by step on 2186 motions; the whole chain of estimates on 373 motions with the property of Proposition 4; and Proposition 4 itself on
folded ribbons: the pentagram has its first layer order that gives a knot exactly at the length $5\cot(\pi/5)=6.8819$, where the property of Proposition 4 also begins, and 267 random knotted ribbons, shrunk to their critical width, have the property in every tested direction. No violation was found.
