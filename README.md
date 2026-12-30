# The KPZ fixed point for totally asymmetric zero-range processes and finite-range exclusion

**Peiwei Wu and Qian Peng** · December 27, 2026

Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)  
[Revised manuscript source](main.tex) · [Published v2.0.0 PDF](main.pdf) · [Finite checks](verify.py) · [Citation file](CITATION.cff)

**Source status.** The revised source includes a larger two-residue regime in Theorem 7, the two capacity corrections in Propositions Q.1 and Q.2 and an explicit finite-time selection criterion in Section S9. The PDF here is the unchanged [v2.0.0 deposit](https://doi.org/10.5281/zenodo.25692150). It predates these revisions. Build from the source to read them in typeset form. The checksums cover these two files separately.

The [concept DOI](https://doi.org/10.5281/zenodo.25680491) covers the series. The [first release](https://doi.org/10.5281/zenodo.25680492) appeared under the title *From stationary currents to the KPZ fixed point for totally asymmetric zero-range processes*. The date is the original release date. The version number in the metadata identifies the latest deposit. The revised sources have no separate release or version DOI.

A single large queue and several adjacent large queues can have the same limiting height profile. If a departing customer can skip a server, their currents can already differ at the scale of the law of large numbers. For exclusion with overtaking, the difficulty is different. A jump can reverse the order of two heights driven by the same clocks. A logarithmic bound on that order error suffices to identify their joint limiting field.

## Guide to the manuscript

| Location | Result |
| --- | --- |
| Part I, Theorems S.1–S.5 | The scalar nearest-neighbor zero-range limit includes singular starts, conditional laws, separated characteristics, the service classes (S36) and (S38), and several inputs observed at one endpoint. |
| Part II, Theorems 1–3 and Appendix B | The four-argument kernel converges locally uniformly off the diagonal. For nearest-neighbor exclusion with changing bias, the kernel needs the shift (1) in the stationary window and the effective trace uses cell averages on the exponential scale. The unshifted universal window is smaller. |
| Theorems 4–6 | The all-time criterion combines local hypograph convergence and upper tail control. The positive-time field determines the initial law. Cumulative priority fields share a landscape up to a shear within one group of velocities. Separated groups have independent landscapes. |
| Theorem 7 | For alternating data and any fixed fast kernel of drift one and support gcd two, the integrated centering error is given by (38) when the slow rates reach the other residue and \(1\ll n\varepsilon\ll\varepsilon^{-1/5}\). The sharp equivalence in (36) concerns Euler scale. |
| Appendices L and F, Theorems L and F | The pairwise order criterion leads to an equilibrium comparison. For every fixed finite-range exclusion kernel of nonzero drift whose support generates the integers, reflection and time normalization give the unshifted kernel and ordinary-cut trace theorem. No nearest-neighbor arrow is required. |
| Appendix Q, Theorem Q and Propositions Q.1–Q.2 | With the first moment of the jump rates normalized to one, the ordinary-cut theorem for every interior density and every admissible start under (S38) holds exactly for unit jumps. At equality a finite stack satisfying the width and deficit conditions of Q.1 gives an excess quadratic in its supply deficit. For wider stacks with a downstream queue at full traffic and service deficit asymptotic to \(A k^{-\alpha}\) in units of limiting service one, \(0<\alpha<1/4\), a delay of order \(n^{1/(1+2\alpha)}\) persists even under permanent supply. Equations (Q10)–(Q11) give its profile. These deterministic corrections leave the residual fluctuations undetermined. |
| Appendix I, Theorem I | At several observed stopping times, the past kernel at the last start controls joint convergence. The conditional-law criterion uses the random law of that past given the microscopic list. Section I3 separates the arguments developed here following Gräfner–Gubinelli–Perkowski, Dauvergne–Zhang and Xuyang Peng from the external mathematical inputs. |

## Dependence on the clocks

The full-kernel assertion for a random list assumes joint independence of the list from the two-sided clocks. For a single input independent only of its future, the assertion concerns the future kernel. The stopping-time theorem allows later starts to depend on earlier increments.

In Section F6 the upper comparison runs first from the greatest integer height satisfying deterministic caps. The pre-existing cylinder can be paired with that height at the actual start time. A separate global comparison (F2) transfers the bound to each admissible initial state. This preserves the shared trial probability estimate.

## Reproduction

Use Python 3.9 or later with the standard library, and a TeX distribution with pdfLaTeX, Latin Modern, AMS packages, geometry, microtype, hyperref and bookmark. Run the following commands in this directory. The PDF build writes temporary files to a separate directory.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
build_dir="$(mktemp -d)"
for pass in 1 2 3; do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory="$build_dir" main.tex || exit 1
done
~~~

The 39 suites comprise 15 scalar checks, 13 kernel and changing-rate checks, three for L, four for F, three for Q and stopped information, and one for I2. They check exact finite examples of couplings, identities, comparisons and exponents, including the signed interval sum in (43), the residue decomposition in Q5 and the tangent loss in Q6, and the traffic balance and matching variational costs in Q7. The infinite-volume arguments, independence at stopping times, tightness and convergence to the directed landscape are proved analytically.

Check the staged files before rebuilding. Compilers may embed different timestamps in rebuilt PDFs.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
~~~
