# A quadratic transfer for gaps between cube-full integers

[Read the paper (PDF)](output/pdf/cubefull.pdf) · [中文导读](paper/README.md) · [LaTeX source](paper/cubefull.tex) · [Download the reproduction kit](output/cubefull-reproduction.zip?raw=true)

Can two consecutive positive integers both be cube-full? This project studies the [two-cube-full variant of Erdős problem 366](https://github.com/google-deepmind/formal-conjectures/blob/ea085ee0475d03a3d69f2dd007a0fb1fcb1ce60a/FormalConjectures/ErdosProblems/366.lean). A positive integer is cube-full if every prime dividing it occurs at least three times. We include 1.

**Research status** — This AI-assisted working paper is open for review. The classification over all heights depends on an external spectral inequality. The question remains unresolved unconditionally in this work.

## The idea

If $n$ and $n+1$ are cube-full, then $4n(n+1)$ is cube-full as well. Its successor is a square.

$$
4n(n+1)+1=(2n+1)^2.
$$

This turns an adjacent pair into a mixed pair at roughly the square of the original height. A bound of $2^{84}$ on the larger member of the mixed pair would reduce the adjacent case to a search through $2^{41}$. That finite search visits 53,914 cube-full integers and finds no adjacent pair. Section 2 treats larger gaps, including the loss of prime multiplicities after dividing by the common factor.

## Results and assumptions

| Scope | What the paper establishes | Where to look |
| --- | --- | --- |
| Unconditional | The quadratic map $4z(1-z)$ is the unique rational map of degree at least two that meets the paper's local weight criterion. A second rigidity result treats real maps with additional poles. | §5, especially Theorems 5.2 and 5.3 |
| Finite computation | Five pairs have gap at most 10 through $2^{80}$. For gap 7 the search extends to $2^{87}$. | [Search data](results/gap_ten_80.json), [gap 7](results/gap_seven_87.json), [second implementation](src/gap_referee.py) |
| Conditional on J | For cube-full $a<c$, the bound $c<(2^{43}+1/2)(c-a)^{15.162}$ holds. The five pairs below exhaust gaps up to 10 at every height. | §§2–3 |
| Conditional on K | A separate comparison gives a bound in terms of the common factor and the radical of the gap, without a relative gap condition. | §4 |

Hypothesis J is [Proposition 4, equation (6), of *Explicit gaps between cube-full and powerful integers*](https://hexagonmath.org/pdf/2612.02830v1#page=3). K requires the earlier comparison on a wider domain. The paper states both inputs explicitly. Its internal checks do not constitute external peer review.

| Gap | Smaller | Larger |
| ---: | ---: | ---: |
| 3 | 125 | 128 |
| 5 | 27 | 32 |
| 7 | 1 | 8 |
| 8 | 8 | 16 |
| 10 | 2,187 | 2,197 |

The same pairs appear in [G-tech702's larger finite table](https://github.com/G-tech702/cubefull-consecutive/blob/f2ff7ae7e55d84cf71a18565518ca9f57c7fe5d5/README.md#L124-L138). This project examines the conditions under which the list is complete for arbitrary heights.

## Reproduce the computations

Run the commands from the directory containing the source and results folders. The first two checks use only the Python standard library. Python 3.12.7 was used for the recorded runs.

~~~sh
python src/ordered_full.py 2199023255552
python src/gap_bounds.py
~~~

Compare the count, empty pair list and digest with the [ordered search record](results/gap_heap_41.json). Compare the scaled rational intervals with [the bound checks](results/gap_bounds.json).

For the full runs, work in a copy because the scripts rewrite their result files. Keep assertions enabled. Run the commands sequentially on a 64-bit machine with sufficient free memory for a 6.8 GB buffer plus working space.

~~~sh
python -m pip install -r requirements.txt
python src/small_gaps.py
python src/gap_referee.py all
python src/dyadic_gaps.py
python src/dyadic_replay.py
~~~

The [second run log](results/gap_referee.txt) and [dyadic replay](results/dyadic_replay.json) document the cross-checks. Section 6 explains completeness, modular wraparound and exact reconstruction. The [checksum manifest](SHA256SUMS) covers the 25 original research files in the reproduction kit.

## Formal checks

[GapLift.lean](proofs/GapLift.lean) proves the adjacent transformation and a reduction with explicit height and finite-search premises. [Rigidity.lean](proofs/Rigidity.lean) checks arithmetic steps of the geometric argument. The external spectral inputs and the exhaustive searches remain outside Lean.

Use Lean 4.33.1 with a built [FormalConjectures checkout](https://github.com/google-deepmind/formal-conjectures/tree/9097e2f90e66d2f6244209cb1c07f7120d17ec53). Run each file with the checkout's Lean environment. Recorded dependencies are in [lean-gap.txt](results/lean-gap.txt) and [lean-rigidity.txt](results/lean-rigidity.txt).

[中文复核记录](proofs/gap_referee.md) · [Reference problem](https://www.erdosproblems.com/366)
