# The critical torus partition function and correlation lengths for hard hexagons

Peiwei Wu, Qian Peng · December 30, 2026

[Zenodo record for all releases](https://doi.org/10.5281/zenodo.25765767)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

The paper studies the nearest-neighbor exclusion gas on the triangular lattice. Its infinite-volume starting point is Peng and Wu, [Gibbs Measures for the Hard-Hexagon Model at All Activities](https://doi.org/10.5281/zenodo.25776873), which gives the complete Gibbs-measure classification.

## Results

For periods $(n,0),(a,m)$ with $3\mid n,a,m$, let $(a+m e^{i\pi/3})/n$ tend to $\tau$ in the upper half-plane. At $z_c=((1+\sqrt5)/2)^5$, equation (57) gives the bulk-normalized partition function

$$
e^{-nm p(0)}Z_{n,m,a}\ \longrightarrow\
|\chi_0+\chi_3|^2+|\chi_{2/5}+\chi_{7/5}|^2+2|\chi_{1/15}|^2+2|\chi_{2/3}|^2.
$$

The characters are evaluated at $\tau$. The paper derives their multiplicities from finite traces.

| Question | Result | Where to look |
| --- | --- | --- |
| Which cylinder states occur first? | The vacuum correction is $\pi\sqrt3/15$ in row units. The first two nonzero dimensions are $2/15$ twice and $4/5$ once. | Sections 5–6 and 10–12 |
| What changes under a color twist? | A nonlocal projection on a whole cut selects a chiral weight $2/3$ with multiplicity one for each orientation. | Section 14 |
| Which observables satisfy exact identities? | Signed winding at spins $17/5$ and $23/5$ modulo six, and integrated cylinder and torus Ward identities for a local insertion. | Sections 2, 8–9 and 13 |
| How large are occupation fluctuations? | Plane tightness at normalization $N^{-6/5}$ and a positive cylinder susceptibility amplitude at order $n^{2/5}$. | Sections 3 and 7 |
| Which correlation length is controlled? | In each pure phase the slowest local exponential length has exponent $5/6$. The test can depend on activity and stays fixed as distance increases. | Sections 15–18 |
| What follows for the spin? | The log-activity response has exponent $1/3$. The ordered spin susceptibility has a lower bound of order $t_0^{-13/9}$. Three fixed occupation tests share an axial spectral edge. | Sections 19–20 |

The critical plane spin two-point law $|x|^{-4/15}$, a matching upper bound on the ordered spin susceptibility, nondegeneracy of the plane thermal limit, and RSW, SLE and CLE results for hard hexagons remain open here. The trace counts eigenstates. A local correlation also depends on their weights in the chosen observation.

## Stage-1 formalization

The accompanying archive `HardHexagon-lean4-stage1-v101.tar.gz` contains 14 subject modules and one import module. Its 168 named declarations include 105 theorems. For example, the finite torus trace identity counts legal rows at positive activity for every positive height and integer shear. The modular pairing argument assumes commutation with the two displayed matrices and a normalized vacuum entry.

Eight numbered results have partial coverage. None of the nine is proved in full in Lean. Lemma 8 on vacuum local statistics remains open in Lean. The critical torus limit, Gibbs classification and passage to local correlation lengths depend on analytic arguments. The open-path limit in `Rogers.lean` is supplementary. The archive's `SCOPE.md` identifies the hypotheses and missing steps for each result.

After extracting the archive, run these commands in its root, supplying the path to either manuscript source (1.0.0 or 1.0.1).

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -I -B -W error check_scope.py /path/to/main.tex
~~~

## Reproduction

In the manuscript directory, check the distributed files before recompiling. The deterministic build uses a populated Tectonic cache.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
python3 -I -B -W error verify.py
python3 -O -I -B -W error verify.py
SOURCE_DATE_EPOCH=0 tectonic --only-cached -Z deterministic-mode main.tex
~~~

The program uses Python 3.8 or later and only the standard library. It exits with status zero after all checks pass. Exact computations test path and contour algebra, finite transfer identities, character transformations, the rotated trace and expansion coefficients. Numerical diagnostics compare finite spectra, integrals, response derivatives and projected sectors with the formulas. Analytic continuation, estimates uniform in circumference, and the infinite-volume limits are proved in the manuscript. The program does not certify them.

## Citation and license

The [project repository](https://github.com/zxcipo753/hard-hexagon-c45-torus-partition-critical-exponents) contains the paper, its source and finite verification program. The materials are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Correspondence may be addressed to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
