Archive: https://doi.org/10.5281/zenodo.25680492 (Concept DOI: https://doi.org/10.5281/zenodo.25680491)

# From stationary currents to the KPZ fixed point for totally asymmetric zero-range processes

**Peiwei Wu and Qian Peng** · December 27, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

We study a totally asymmetric zero-range process at a fixed rate and a fixed interior fugacity. Along a characteristic, time of order $n$, space of order $n^{2/3}$ and height of order $n^{1/3}$ give the KPZ fixed point. The limit includes an initially empty half-line fed by a reservoir, where the rescaled initial height is finite at just one point.

## Main results

| Location | Conclusion and hypotheses |
| --- | --- |
| Theorem 1 and Section 13 | Under a common linear upper bound, local hypograph convergence gives locally uniform convergence in law of the height field at positive times. Hypograph convergence extends to time zero. Locally uniform convergence to continuous initial data gives height convergence down to time zero. |
| Section 13.2 | For random inputs independent of the future clocks, with tight upper constants, the conditional output laws converge jointly with the inputs. |
| Theorem 2 and Section 14 | Conditions (34) and (35) allow positive curvature up to a separated characteristic. For a twice differentiable macroscopic profile the initial trace is `λ F″(0) x²`. A uniform subquadratic upper bound suffices on every finite horizon. |
| Theorems 3 and 4 | The rate conditions extend from geometric decay of increments to (36) and (38). They include `g(k) = k/(k+1)`. The local comparison fails for `g(k) = min(k,2)`, leaving convergence for this rate undecided. |
| Theorem 5 | With a common linear upper bound, finitely many inputs driven by the same clocks converge jointly at one common endpoint. Each fixed shifted maximum also converges as a field. The full coupled transition map remains open. |

Sections 1–8 establish stationary tightness, a comparison of evolving maxima and a weak current identity. Section 9 develops the positive-viscosity comparison of Gräfner, Gubinelli and Perkowski and proves the selection step used here. Section 10 recovers the vertical coordinate. Sections 11–13 pass from equilibrium to general inputs by cutting profiles into intervals and propagating a lower bound from one cut.

## Reproduction

Run these commands in the directory containing the five files. The Python program uses the standard library only. Tectonic needs its TeX resources in the local cache for offline compilation.

```sh
python3 -I -B verify.py
tectonic --only-cached main.tex
```

The program prints a JSON summary followed by `PASS | finite algebra and diagnostics only` on success. A failed check raises an exception. It uses no external datasets or random samples.

| Part of the argument | Selected exact finite checks |
| --- | --- |
| Discrepancies and mixed sites | 882 crossings including 94 mixed sites, 4,862 coupled color updates and 4,725 tag cases |
| Joining intervals | 53,760 tail comparisons for prescribed schedules, including 2,145 nonzero tails |
| Conditional block laws | 8,517 bridge states, 32 split laws, 768 coupled quantiles and the degree-40 differentiation formula |
| Gaussian and viscous calculations | 495 Hermite products in four modes, 4,096 multiplier arrays and 25 conditional product examples |
| Propagation and separated characteristics | 360 flux comparisons, 153 annulus inequalities and 9,006 bounded-slope majorants |
| Rate extensions | 25,926 local tests for the rational rate and 13,530 comparisons using the last red increment |

These computations test identities and examples. Tightness, the infinite-dimensional trace estimates, the selection argument and the stochastic limits are proved analytically. The program does not verify the cited theorems.

## Citation

Please use the manuscript entry under `preferred-citation` in [CITATION.cff](CITATION.cff). The [prospective repository](https://github.com/zxcipo753/unconditional-kpz-fixed-point-tazrp-general-initial-data) is listed for citation metadata. All files needed for the finite checks are included here.
