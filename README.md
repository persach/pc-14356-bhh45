# A relative-periodic continuation for the BHH:45 candidate

**Oleg Grudinov** · Independent researcher

**Physics Commons PC-14356** · partial result · 27 December 2026 · revised 28 December 2026

[Continuation archive](BHH45-OpenRSI.zip) · [Archive SHA-256](SHA256SUMS) · [Derivation](PROOF.md) · [Verification output](verified.txt) · [Syzygy check](syzygies.py) · [Crossing times](syzygies.txt)

BHH:45 has shape-sphere word **$a^4$**, up to orientation and labelling. This is the known topology of the $k=4$ retrograde Broucke–Hadjidemetriou–Hénon (BHH) satellites in [Janković, Dmitrašinović and Šuvakov (2020), §2.2 and Table 3](https://www.scl.rs/papers/MJankovic_2020_CPC.pdf#page=15). The published initial state gives this classification directly.

**What the continuation adds.** Table 3 lists four $k=4$ orbits (nos. 4–7). Even fixing $L=0.65$ leaves nos. 6 and 7. The word alone neither selects a particular entry nor proves connectedness in the space of Newtonian solutions. We construct a continuous path of collision-free **relative periodic** solutions from a periodic orbit near BHH:45 to a solution specifically near **no. 7**. The path changes reversing symmetry twice and contains an asymmetric orbit that closes in the inertial frame after 115 cycles. The quantitative claims below are computer-assisted and subject to the assumptions in [PROOF.md](PROOF.md).

![Three orbits along the continuation](path.svg)

## Shape-sphere word of BHH:45

Using the body order in the [published BHH:45 data](https://github.com/nkollias/Pinns-three-body-problem/blob/92b9b1dbbb5208e7b93fdce8c698a7b6bdd7d564/baseline/results/orbits_A_BHH.csv), follow the signed double area $D=(q_2-q_1)\times(q_3-q_1)$ over $T=3.0132164300044217$. At a syzygy the three bodies are collinear. The digit records the middle body, identified by a negative dot product of the two displacement vectors from it.

| Crossing | Time in original units (approx.) | Sign of $D'$ | Middle body |
| ---: | ---: | :---: | :---: |
| 1 | 0.004859909406 | + | 2 |
| 2 | 0.358591598699 | − | 3 |
| 3 | 0.630056450815 | + | 2 |
| 4 | 1.003523554475 | − | 3 |
| 5 | 1.529225186268 | + | 2 |
| 6 | 1.902692289925 | − | 3 |
| 7 | 2.174157142041 | + | 2 |
| 8 | 2.527888831336 | − | 3 |

The eight transverse crossings give the cyclic sequence **`23232323`**. On the shape sphere the three binary collisions divide the collinear equator into arcs labelled by the middle body. Arcs 2 and 3 share the 2–3 collision puncture. Between crossings the path lies in an open hemisphere. We can deform those segments within their hemispheres, sliding their ends along the two arcs, so that each `23` pair makes one circuit of this puncture. All four circuits have the same orientation. Calling that generator $a$ gives $a^4$ up to inversion, cyclic choice of start and relabelling.

The decimal trajectory has a small return error. Its endpoints lie in the same open hemisphere, so closing the shape path there is unambiguous up to homotopy. The times in the table refer to **the decimal input only**. The check below also transfers the crossing sequence to the closed orbit A under its stated proximity bounds. We thank the [Physics Commons reviewer](https://github.com/OpenRSI-Foundation/physics-commons/issues/10732#issuecomment-8137638937) for pointing out this classification and the importance of separating it from connectedness.

## Quantitative claim

Take three unit point masses, $G=1$, in the plane, in the center of mass frame. Let $\Phi$ denote the Newtonian flow. A relative return means $\Phi_T z=R_\theta z$, rotating every position and velocity. Regard time origin, common orientation, choice of units and relabeling of equal masses as immaterial. We exhibit a continuous path of such solutions, including the angle and positive return time. The following three exact solutions lie on the path.

1. **A**, at $\theta=0$. In the original data units and after a phase and orientation choice, its initial 12-vector differs from the printed BHH:45 state by less than $4.4\cdot10^{-12}$ in Euclidean norm. Its period differs by less than $2.7\cdot10^{-13}$.
2. **P**, at $\theta=-36\pi/115$. Its first inertial return of labeled bodies is after 115 cycles. At energy −1 the period lies between 1728.38673765 and 1728.38673771. All three nontrivial reciprocal Floquet pairs, including the transverse pair, are elliptic and distinct over the inertial period. The event gaps exclude a reversing symmetry even with a phase shift, an orthogonal transformation and a permutation.
3. **J**, at $L=0.65$ in the Jacobi convention of the paper. Its Jacobi state lies within $6.46\cdot10^{-11}$ of the printed row 7 state. The period differs by less than $9.70\cdot10^{-10}$. A reflection relates the angle convention of this end of our continuation to that of the positive angular momentum data.

The intervals are deliberately widened. The result concerns exact solutions within the displayed tolerances. The finite input decimals are not assumed to be exact solutions. In particular, the differences in the two Jacobi parameters exceed a last printed digit. We have no access to the authors' unrounded solution. The data comparison does not imply equality with that unknown object.

## Significance and limits

A topological classification identifies a homotopy class of shape loops. Our additional claim concerns a path **through solutions of the equations of motion**, including the two changes of symmetry and a quantitative comparison with the printed state of no. 7. We do not infer equality with an unavailable unrounded orbit from the finite-precision comparison.

For a generic rotation angle, one relative cycle does not give an inertial period. This work does not construct a path consisting solely of inertially periodic motions. The distinction matters if “family” is restricted to that smaller space. We make no claim of a first discovery of the bridge, a new family, global uniqueness, nonlinear stability or a complete solution of PC-14356. BHH:45 is an existing published, corrected network output. P was obtained by continuation. No additional learning run was used.

## Reproduction

### Topology check

Run `python3 -I syzygies.py` from the repository root with Python 3.10+ and the standard library. The script embeds the decimals in the archive's `seed.dat`. Compare with [syzygies.txt](syzygies.txt) for the eight time enclosures, each of width $10^{-12}$. No continuation code is needed to classify the decimal input.

<details>
<summary>How the crossing count and its transfer to A are checked</summary>

**Decimal trajectory.** The script uses fixed-point intervals with integer endpoints on a grid of spacing $10^{-55}$, outward rounding and integer square roots. It covers the full time interval with 1,000 steps. For a state enclosure $Z$ it verifies $Z+[0,h]f(B)\subset\mathrm{int}(B)$ on a collision-free box $B$. The step uses Taylor coefficients through order 22 on $Z$ and the order-23 remainder coefficient on $B$. The pair force uses $g=w^{-3/2}$ for squared distance $w$, via $2wg'+3w'g=0$.

Where a step enclosure cannot exclude zero area, the check requires a strict sign of $D'$ and a unique middle-body test. Adjacent candidate steps must agree on both. Each such block has opposite area signs on its two sides, hence exactly one simple zero. All other steps exclude zero. Interval bisection on the Taylor enclosures locates the decimal crossings.

**Transfer to A.** This part assumes the bounds for A in [verified.txt](verified.txt). At time zero the state error is below $4.4\times10^{-12}$. At $T$ each coordinate error is bounded by the same initial bound plus $20(2.7\times10^{-13})$ for the period offset and $10^{-12}$ for the checked decimal return error. The script bounds every component of the vector field by 20 and excludes syzygies in a box of radius $10^{-6}$ around the seed. This covers the short time difference by periodicity and a first-exit argument. Thus $10^{-10}$ bounds each of the position and velocity Euclidean errors at both ends.

Starting from each end, propagate to the midpoint. Enlarge each decimal step enclosure by $0.0002$ in position and $0.002$ in velocity per coordinate. For a lower bound $d$ on all pair distances in this box, the acceleration Jacobian has Euclidean operator norm at most $K=6/d^3$. Indeed each pair kernel has derivative norm at most $2/d^3$, and the sum of squared pair differences of a displacement vector is at most three times its squared norm. Apply this to the quadratic form of the symmetric Jacobian.

With incoming error bounds $r,v$, the suprema $R,V$ up to a possible first exit satisfy $R\le r+hV$ and $V\le v+hKR$. The script checks $Kh^2<1$, bounds $R$ by $(r+hv)/(1-Kh^2)$ and then $V$ by $v+hKR$. The bounds stay strictly below the padding radii, excluding exit in either time direction. Repeating the block test on the enlarged enclosures gives the same eight crossings. The short period offset contains none.

</details>

### Continuation and spectrum

The unchanged [archive](BHH45-OpenRSI.zip) preserves the 27 December calculation and its original README. The present README supersedes that discussion of significance. Extract the archive and enter `BHH45-OpenRSI` before running the following commands.

The reference run used GNU/Linux x86-64, GCC 15.3, binary64 with hardware FMA, x87 long double with a 64-bit significand, GNU libquadmath, Bash and Python 3.14 with the standard library. Python 3.10+ suffices for the source syntax. Use a fresh copy. The script replaces generated diagnostics and writes its executables in a temporary directory. It needs no network. Run the following in this directory.

    bash verify.sh 4

The argument is the number of concurrent patch calculations. Omit it for three. Use one on a small computer. Compilation disables implicit multiply-add contraction. Explicit binary64 fma is used in double-double products. Do not enable unsafe math optimizations. A different platform can produce different predictors or fail to enclose a patch. Read the exit status and the complete logs.

- **summary.csv** gives every parameter interval, estimates and the join to its predecessor. In symmetric rows the determinant field is the unused sentinel 1. Distances use the individual section scale and are reduced by $10^{-5}$ for the validated tube.
- **verified.txt** records the four covers, the rational join, both end projections, source comparisons and verification of the full-period spectrum. **spectrum/certificate_115.txt** contains the phase intervals and the one-cycle spectral bounds.
- **out/** holds the polynomial predictors, individual estimates and endpoint coordinates. All are recomputed by the script. **progress.txt** is the run log. The CSVs in this directory, apart from summary.csv, supply guesses only. The proof never accepts a trajectory on the strength of the guesses.
- **log.md** records how the computation developed. It is an experiment log. It does not purport to be an agent transcript.
- To regenerate the illustration after verification, run the following commands. The plot is a numerical illustration outside the proof.

    bash build view.cpp -o /tmp/bhh45-view
    /tmp/bhh45-view | python3 figure.py > path.svg

## Sources

- [Physics Commons, PC-14356](https://openrsi.foundation/openrsi-physics/commons/p/PC-014356/) and [submission guidance](https://openrsi.foundation/openrsi-physics/join.txt). We use the public expert-review problem statement.
- [Kollias and Matzakos, arXiv:2607.23501](https://arxiv.org/abs/2607.23501), [published data, revision 92b9b1d](https://github.com/nkollias/Pinns-three-body-problem/blob/92b9b1dbbb5208e7b93fdce8c698a7b6bdd7d564/baseline/results/orbits_A_BHH.csv) and [baseline notes](https://github.com/nkollias/Pinns-three-body-problem/blob/main/baseline/README.txt). The label BHH:45 identifies the source run. The file seed.dat contains the run number, period, positions and velocities.
- [M. R. Janković, V. Dmitrašinović and M. Šuvakov, Computer Physics Communications 250 (2020) 107052](https://www.scl.rs/papers/MJankovic_2020_CPC.pdf#page=15), especially §2.2, the Jacobi convention and Table 3. The four $k=4$ rows used in the preliminary comparison appear in table3.dat. The final comparison to row 7 uses the decimal constants in ends.cpp.
- The calculations and text were developed with OpenAI Codex. The numerical argument is provided for independent review.
