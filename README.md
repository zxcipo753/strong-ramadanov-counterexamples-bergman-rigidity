# Strong Ramadanov counterexamples in dimensions N ≥ 6

*Bergman logarithms and rigidity on Reinhardt and Hartogs domains*

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Published version on Zenodo](https://doi.org/10.5281/zenodo.25667320) · [Read the paper](main.pdf) · [LaTeX source](main.tex) · [Lean 4 archive](ramadanov-lean4-l89.tar.xz) · [Exact calculations](verify.py) · [Citation metadata](CITATION.cff)

## Two conditions on the boundary

For a bounded strictly pseudoconvex domain with smooth boundary in complex dimension $N$, the **strong** hypothesis is $C^{N+2}$ regularity up to the boundary of the admissible Cheng–Yau defining function. The **classical** hypothesis is infinite-order vanishing of the logarithmic coefficient $\Psi$ of the diagonal Bergman kernel.

### Counterexamples and the logarithmic jet

Theorem 1 constructs domains with real analytic defining solution and no spherical boundary patch for every $N=5+k\ge6$. The domains retract onto $S^5$. Theorem 2 measures the order of $\Psi$ along the inward radial curve in the zero section at **every** collapse point of this family. We write the logarithmic term as $+\Psi\log v_+$ with $v_+>0$ inside.

| Dimensions | Conclusion |
| --- | --- |
| $N\ge6$ | Section 8 sharpens the bound $5\binom{2k+16}{4}$ in Theorem 2 to $9\binom{k+9}{4}$. |
| $6\le N\le20$ | The order is at most one by coprimality of two moment polynomials. |
| $N=6$ | The trace is positive, with the value in equation (2). |
| $13\le N\le16$ | The trace is negative. |

Thus this family fails the classical hypothesis. Theorem 1 also constructs a family with core $S^6$ for $N\ge7$. Theorem 2 concerns only the first family.

### Classical rigidity

| Result | Domain class | Characterization of log-flatness |
| --- | --- | --- |
| Theorem 3 | Complete Reinhardt domains in $N\ge2$ | $\sum_i \lvert z_i\rvert^2/R_i^2<1$ in the given coordinates |
| Theorem 4 | Hermitian ellipsoid fibers over an annulus | $A(s)=\sin(s)\,C\exp(sH)C^*$ with constant invertible $C$ and Hermitian $H$ |
| Theorem 5 | Hermitian ellipsoid fibers over a ball of any dimension | $A(y)=(1-y)A(0)$ |

Completeness in Theorem 3 means closure under independent decreases of the coordinate moduli. For real analytic boundary, a zero log jet at one point on each axis suffices. In Theorems 4 and 5 the fiber inequality is $\xi^*A^{-1}\xi<1$. The matrix depends on the base radius and collapses simply at the indicated ends. No common eigenbasis is assumed. The annular result gives local sphericity and fundamental group $\mathbb Z$. The ball result gives a complex linear image of the ball.

### Strong rigidity

Theorem 6 concerns $|\xi|^2<t(z)$ over an arbitrary smooth bounded planar domain, with $t$ smooth, positive inside and vanishing simply at the boundary. For $\xi\in\mathbb C^k$ set $g=(-\log t)_{z\bar z}>0$ and $K=-g^{-1}(\log g)_{z\bar z}$. Equations (40)–(42) characterize the strong condition without any curvature restriction or rotational symmetry in $z$. In each of the following ranges the condition is equivalent to $K=-2$ and gives local sphericity through collapse.

| $N=k+1$ | Sufficient curvature range |
| --- | --- |
| 2 | Unrestricted |
| 3 | $K\le4/3$ |
| 4 | $K\le0$ |
| 5 | $-15\le K\le0$ |
| All $N\ge2$ | $\lVert K+2\rVert_\infty\le\epsilon_k$ for some $\epsilon_k>0$ depending only on $k$ |

The argument following (45) enlarges the ranges in dimensions 3, 4 and 5 to $K\le15/4$, $K\le1$ and $-15\le K\le1/8$, respectively. These refinements are proved in the text only.

Theorem 7 removes the bounds for rotational annuli in dimensions two through five. Theorem 8 gives a rational ball map for rational squared radii over a planar base. Theorem 9 treats real ellipsoids in every dimension. Section 16 applies a conormal criterion to convex profiles, perturbations of real ellipsoids and thin tubes about totally real surfaces in complex dimension two.

The unrestricted strong problem in dimensions two through five and the unrestricted classical problem in higher dimensions remain outside these results.

## Scope of the Lean 4 proofs

The [Lean library](ramadanov-lean4-l89.tar.xz) proves parts of Theorems 1 and 2 and selected implications of Theorems 3–9. None of the nine numbered statements is formalized in full under the definitions of the paper.

- **Theorem 1.** Both analytic defining solutions and the stated topology are proved in all the indicated dimensions. The proof excludes local ambient biholomorphic sphere charts. Extending an intrinsic CR equivalence to such a chart remains external.
- **Theorem 2.** For the $S^5$ family, the radial bounds as stated in Theorem 2 hold for the series on the right of (17). Their transfer to the Euclidean Bergman kernel assumes the harmonic system, its addition law, the vanishing of the complementary functions on the zero section, exact norm identities and density. Constructing this system for the domains remains external.

To check the archived evidence with Python 3 and its standard library, run

```sh
tar -xJf ramadanov-lean4-l89.tar.xz
(cd LEAN_BUNDLE && python3 -B check_bundle.py)
```

The checker reads the complete compressed export and verifies its SHA-256, the declaration index, source inventory, axiom reports and saved kernel transcripts. It runs no new kernel replay. Inside the archive, read the scope clarifications in `README.md` together with `SCOPE_MANIFEST.md` and the types in `verification/statements.log`. The manuscript hash there identifies the published source used for the audit. The nine theorem statements are unchanged. Line references in the archive refer to that source. The sharper bound at the end of Section 8 and the extension to positive tensor powers in Section 9 are proved in the text only.

## Reproduce the calculations

The verifier uses only the Python standard library. It was tested on CPython 3.8.10 and 3.13.5. Run from the directory containing this file.

```sh
export OMP_NUM_THREADS=1
python3 -I -B -W error verify.py
```

A successful run prints 23 lines beginning with `PASS`, a scope notice and exits with status zero. No data files, network access or third-party modules are required. To display the coefficients of $h^{m+1}G_{m+1}$ in ascending powers of $h^2$ for the density $\sinh^{m-1}r\cosh^b r$, use the optional mode below.

```sh
python3 -I -B -W error verify.py --density 5 0
python3 -I -B -W error verify.py --density 4 1
```

Appendix B distinguishes finite computations used in the proof from checks on specific examples.

| Calculation | Scope |
| --- | --- |
| Radial equation and lift | Direct and inverse round and projective recursions, flat and trigonometric tests, symbolic round residuals for base dimensions 2–5, and the Euclidean determinant in dimension six |
| Logarithmic jets | Free coefficient cancellation, comparison of moment formulas, exact polynomial gcds through dimension 20, and discriminants for the four negative traces |
| Reinhardt and matrix moments | Simplex factors, Mellin residues, finite prime shifts, a skipped inverse power, spherical transforms, spectral sums, and a determinant-preserving shear |
| Planar base | Coefficients, energies and direct local residuals on two test metrics for $1\le k\le4$, Sturm counts, and linear response for $1\le k\le20$ |
| Other rigidity checks | Annular Jacobian and variations for $1\le k\le4$, constant-curvature identity through $k=16$, cubic model in dimensions 2–10 and conormal algebra |

The analytic and geometric proofs include the all-dimensional order bound, analytic continuation, the limiting prime average, the argument with arbitrary symmetric powers, the integrations by parts and the global maps. The program checks finite algebra only.

## Build and integrity

The bibliography is included in the source. With Tectonic and the standard LaTeX packages available, run

```sh
mkdir -p build
tectonic --keep-logs --reruns 3 --outdir build main.tex
shasum -a 256 -c SHA256SUMS.txt
```

The manifest covers the eight other release files, including the Lean archive. The build directory is separate from the distributed files.

Copyright © 2026 Peiwei Wu and Qian Peng. The manuscript and verification program are distributed under [Creative Commons Attribution 4.0 International](LICENSE).
