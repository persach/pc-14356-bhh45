# A relative-periodic continuation for the BHH:45 candidate

**Oleg Grudinov** · Independent researcher

[Download the complete calculation](BHH45-OpenRSI.zip) · [SHA-256](SHA256SUMS) · [Derivation](PROOF.md) · [Verification output](verified.txt)

The archive is the executable source distribution. Extract it and enter the directory named BHH45-OpenRSI before running the commands below.

**Physics Commons PC-14356 • partial result • 27 December 2026**

BHH:45 is a useful test of whether a catalogue mismatch establishes a new family. We find a continuous path of collision-free **relative** periodic Newtonian three-body solutions from a periodic solution near that learned candidate to a solution near no. 7 in Table 3 of Janković, Dmitrašinović and Šuvakov (2020). The middle part of this path breaks the reversing symmetries of its two end sections. A particular asymmetric member closes in the inertial frame after 115 cycles. The computation provides a reproducible computer-assisted argument, subject to the arithmetic and implementation assumptions in [PROOF.md](PROOF.md). It has not undergone independent review.

![Three orbits along the continuation](path.svg)

## Quantitative claim

Take three unit point masses, $G=1$, in the plane, in the center of mass frame. Let $\Phi$ denote the Newtonian flow. A relative return means $\Phi_T z=R_\theta z$, rotating every position and velocity. Regard time origin, common orientation, choice of units and relabeling of equal masses as immaterial. We exhibit a continuous path of such solutions, including the angle and positive return time. The following three exact solutions lie on the path.

1. **A**, at $\theta=0$. In the original data units and after a phase and orientation choice, its initial 12-vector differs from the printed BHH:45 state by less than $4.4\cdot10^{-12}$ in Euclidean norm. Its period differs by less than $2.7\cdot10^{-13}$.
2. **P**, at $\theta=-36\pi/115$. Its first inertial return of labeled bodies is after 115 cycles. At energy −1 the period lies between 1728.38673765 and 1728.38673771. All three nontrivial reciprocal Floquet pairs, including the transverse pair, are elliptic and distinct over the inertial period. The event gaps exclude a reversing symmetry even with a phase shift, an orthogonal transformation and a permutation.
3. **J**, at $L=0.65$ in the Jacobi convention of the paper. Its Jacobi state lies within $6.46\cdot10^{-11}$ of the printed row 7 state. The period differs by less than $9.70\cdot10^{-10}$. A reflection relates the angle convention of this end of our continuation to that of the positive angular momentum data.

The intervals are deliberately widened. The result concerns exact solutions within the displayed tolerances. The finite input decimals are not assumed to be exact solutions. In particular, the differences in the two Jacobi parameters exceed a last printed digit. We have no access to the authors' unrounded solution. The data comparison does not imply equality with that unknown object.

## Significance and limits

The problem asks for a learned initial condition in a previously unreported family and requires accounting for continuations. A comparison restricted to one reversing symmetry can miss a connection. Here one can follow the path from A through two symmetry changes to the neighborhood of a historical catalogue entry. This supplies a quantitative reason to withhold a claim of a separate family based on BHH:45 alone.

For a generic rotation angle, one relative cycle does not give an inertial period. This work does not construct a path consisting solely of inertially periodic motions. The distinction matters if “family” is restricted to that smaller space. We make no claim of a first discovery of the bridge, a new family, global uniqueness, nonlinear stability or a complete solution of PC-14356. BHH:45 is an existing published, corrected network output. P was obtained by continuation. No additional learning run was used.

## Reproduction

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
- [M. R. Janković, V. Dmitrašinović and M. Šuvakov, Computer Physics Communications 250 (2020) 107052](https://www.scl.rs/papers/MJankovic_2020_CPC.pdf#page=15), especially the Jacobi convention and Table 3. The four $k=4$ rows used in the preliminary comparison appear in table3.dat. The final comparison to row 7 uses the decimal constants in ends.cpp.
- The calculations and text were developed with OpenAI Codex. The numerical argument is provided for independent review.
