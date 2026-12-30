# Every nontrivial knot has folded ribbonlength more than 1.795

Let a flat folded ribbon of width $w$ and length $\ell$ have a nontrivial knot as its centreline. This repository contains a complete proof, by hand, that

* (a) $\ell>1.795\,w$ if the ribbon is a Möbius band (`MOEBIUS.md`; exactly: $2\ell\ge(\pi+0.4489)\,w$),
* (b) $\ell\ge A^*w$ if the ribbon is an annulus, where $A^*=2.0597\ldots$ solves $A=4\cos(A/2)$ (`PROOF.md`).

So the constant $C_{22g}$ ("least folded ribbonlength of a nontrivial knot") of the list
[teorth/optimizationproblems](https://teorth.github.io/optimizationproblems/constants/22g.html) satisfies $C_{22g}\ge1.795$.

## What was known and what is new

**Known, from published papers:** $C_{22g}\ge\sqrt3=1.7320\ldots$. We do not claim this number as new. It follows from three papers, although the page of the constant did not mention it on
30 December 2026 (it had the lower bound $5/22$, starred).

* E. Denne and T. Patterson, [arXiv:2509.18370](https://arxiv.org/abs/2509.18370), Lemma 3 (the paper gives an outline of the proof): every folded ribbon knot is a limit of
  smooth embedded paper bands whose centre lines have the same knot type and whose aspect ratios tend to its folded ribbonlength.
* R. E. Schwartz, *The optimal paper Moebius band*, Ann. of Math. 201 (2025): the aspect ratio of a smooth embedded paper Möbius band is more than $\sqrt3$. With Lemma 3 this
  gives $\ell\ge\sqrt3\,w$ for Möbius bands, knotted or not.
* N. Montgomery and R. E. Schwartz, [arXiv:2309.14033](https://arxiv.org/abs/2309.14033), Theorem 1.1: the aspect ratio of a smooth embedded paper cylinder is more than $2$ if its
  two boundary curves form a nonsplit link. With Lemma 3 this gives $\ell\ge2w$ for annuli with a knotted core (Section 8 of `PROOF.md`).

**Known without a number:** B. E. Brown and R. E. Schwartz, *The crisscross and the cup*, [arXiv:2310.10000](https://arxiv.org/abs/2310.10000), point out that the Triangular Limit Theorem of Schwartz implies that there
is *some* $\eta>0$ such that every paper Möbius band with knotted boundary has aspect ratio at least $\sqrt3+\eta$. They did not compute an $\eta$. They conjecture that the aspect ratio is more than $3$. With Lemma 3 their remark shows that
$\sqrt3$ is not sharp for knotted Möbius ribbons.

**Known, but not refereed:** the page of the neighbouring constant 22f lists the lower bound $2.060$ (starred: computer-assisted, awaiting verification;
[pull request 1665](https://github.com/teorth/optimizationproblems/pull/1665) of andrewaschoen, merged on 30 December 2026) for smooth paper Möbius bands with a *knotted boundary*. The boundary of a Möbius band
with a knotted core is knotted. So if this bound is right, Lemma 3 gives $\ell\ge2.060\,w$ for knotted Möbius ribbons. That is stronger than (a). We found no text that draws this conclusion for 22g.

**New, as far as we know.**

* **(a)** gives an *explicit* constant above $\sqrt3$ for knotted Möbius ribbons with a complete proof by hand, beside the larger but unrefereed computer-assisted number $2.060$. The method is different from the one for 22f:
  while the rod turns once, both of its ends also have to move back, and this costs at least $0.4489\,w$ in $2\ell$. The only computations are rational bounds for a list of 70 numbers.
* **(b)** The constant $A^*=2.0597\ldots$ for annuli in place of $2$. The number $2$ is best possible for unknotted twisted annuli (Montgomery and Schwartz), so the improvement has to use the knot.
* **Both together with 22f:** if the unrefereed bound $2.060$ holds, then (b) decides, and $C_{22g}\ge A^*=2.0597\ldots$ instead of $2$.
* The common tool, Proposition 4 of `PROOF.md`: a ribbon whose centreline is knotted has, for *every* direction, four rods that lie alternately above and below one common level.
* The proof as a whole works directly with flat foldings and their layer order, needs no smoothing, and contains a complete proof that such a folding lifts to an embedded ribbon in space.

## Status

| | |
| --- | --- |
| Proved in `PROOF.md` and `MOEBIUS.md` | (a) and (b), for the definition on the 22g page (layer rules L1 to L3, annular and Möbius ribbons, nested folds allowed). The proof is complete and does not use any unrefereed result. |
| Assumed | Standard facts only (listed in Section 8 of the proof): Tietze's theorem, continuous arguments of maps into the punctured plane, elementary facts about isotopies of polygonal knots. |
| Computed | $2.0597<A^*<2.0598$, in exact arithmetic by two programs that share no code. For `MOEBIUS.md`: values and bounds of sines, cosines and Fourier coefficients, with rational intervals (`checks/moebius_constants.py`, `checks/moebius_constants2.py`). |
| Not checked | **No human has checked the proof.** It was read by AI referees (see `reviews/`). They found no error in the proof, only points of wording, which were repaired. One of them found that the bound $\sqrt3$ is a corollary of known results; the first version of this text had overlooked that. The search for earlier work was done by AI systems too and may have missed more. |
| Not claimed | That the bounds are sharp, or that $1.795$ is the largest number that anybody has claimed (see 22f above). The best Möbius rod motion that we know numerically would give $3.469$, and the shortest knotted ribbon that we know has length about $2+2\sqrt2=4.83$ (also claimed in [pull request 1692](https://github.com/teorth/optimizationproblems/pull/1692)). |

## Borrowed

The idea for Möbius bands (two disjoint perpendicular rods, found by an argument of Borsuk–Ulam type, and the length estimate that follows) is from the paper of Schwartz named above. It is
proved here again for flat foldings, not quoted. The model and the plan of the lift to space follow Section 5 of M. Yaromych, *Bridge number bounds ribbonlength from below*
(preprint, 28 December 2026); Section 2 of `PROOF.md` is a complete proof, so nothing rests on that preprint. Section 8 of the proof names further related work, including
the starred bound for the neighbouring constant 22f.

## Files and commands

| File | What it is | Command |
| --- | --- | --- |
| `PROOF.md` | definitions, the lift to space, Proposition 4, annuli, $\sqrt3$ for all Möbius bands | |
| `MOEBIUS.md` | the bound $1.795$ for knotted Möbius ribbons | |
| `checks/check_a_star.py` | exact check of $A^*$, rational cosine series | `python3 checks/check_a_star.py` |
| `checks/check_a_star.c` | second check, integer arithmetic, different formula | `cc -O2 -o /tmp/a_star checks/check_a_star.c && /tmp/a_star` |
| `checks/moebius_constants.py` | all constants of Sections 1 to 8 of `MOEBIUS.md`, rational intervals | `python3 checks/moebius_constants.py` |
| `checks/moebius_constants2.py` | the same for Section 9 | `python3 checks/moebius_constants2.py` |
| `checks/moebius_second_check.py` | all constants of `MOEBIUS.md` again, written by a referee from the text alone (needs mpmath, about one minute) | `python3 checks/moebius_second_check.py` |
| `checks/moebius_broken.py` | damaged claims must be rejected by the three programs above (needs mpmath) | `python3 checks/moebius_broken.py` |
| `experiments/` | floating-point tests of every lemma on tens of thousands of random and special ribbons. **Not part of the proof.** | `python3 experiments/tests.py NAME` (names are in the file; results in `log.txt`) |
| `reviews/` | what the AI referees looked at and what was changed | |

The checks print `PASS`. The two programs for $A^*$ reject wrong brackets, for example `python3 checks/check_a_star.py 2.0598 2.0599` prints `FAIL`.
The experiments need Python 3 only.

## How this was made

All mathematics, programs and texts in this repository were produced by an AI system (Claude, Anthropic), which worked on its own on a request to improve
one of the open constants of the list. The person who made the request has not verified the mathematics. Please treat the result
as an unrefereed claim until somebody has checked it. Corrections are welcome.

## Licence

Text: CC BY 4.0. Programs: MIT. See `LICENSE`.
