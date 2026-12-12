# A one-sided asymptotic Reed bound for the dichromatic number

**Peiwei Wu and Qian Peng**  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Results

Let $W(D)$ be the largest order of a bidirected clique and $\vec{\chi}(D)$ the minimum number of acyclic colour classes. For integers $1\le W\le N$ with $W(D)\le W$, put $g=N-W$ and $B(n)=128\lceil\log_2 n\rceil\lceil n^{3/4}\rceil$.

**One-sided bound.** If $\min\{\Delta^+(D),\Delta^-(D)\}\le N-1$ and $g\ge1$, then

$$
\vec{\chi}(D)\le\min\left\{N,\left\lceil\frac{N+W}{2}\right\rceil+2B(\min\{N,100g\})\right\}.
$$

The opposite degree is unrestricted. For $g=0$ the greedy bound is $N$. Equal clique blowups of a directed triangle show that the asymptotic saving of half the gap is best possible.

**Rounding.** Put $P=1+\max_v\sqrt{d^+(v)d^-(v)}$. For sufficiently large $N$, if $P\le N$ and $0\le g\le N^{1/1000}$, then $\vec{\chi}(D)\le\lfloor(N+W)/2\rfloor$. For every fixed $0\le c<1/2$, the bound $\lceil(1-c)N+cW\rceil$ holds uniformly in $W$ for sufficiently large $N$ when both maximum degrees are at most $N-1$. Under the one-sided hypothesis it holds for all sufficiently large gaps.

**Oriented graphs.** For $\delta=\max_v\min\{d^+(v),d^-(v)\}$, every oriented graph satisfies $\vec{\chi}(D)\le\delta/2+O((\delta+1)^{3/4}\log(\delta+2))$. This resolves [Problems 8 and 9 of Kawarabayashi and Picasarri-Arrieta](https://arxiv.org/abs/2607.06928). A split-clique construction shows why the midpoint with $\delta+1$ and $W(D)$ fails for general digraphs.

**Geometric mean.** Section 11 gives a nonlinear estimate and the uniform bound $\vec{\chi}(D)\le\lceil(1-c)P+cW(D)\rceil$ for each fixed $0\le c<(9-\sqrt{17})/16$ and sufficiently large $P$. The asymptotic half bound holds when $W(D)=O(P^{3/4}\log(P+1))$. The unrestricted geometric-mean half bound remains open for large gaps.

## Repository layout

| File | Contents |
| --- | --- |
| [`main.tex`](main.tex) | Manuscript source with bibliography |
| [`main.pdf`](main.pdf) | Compiled preprint |
| [`verify_digraph_reed_half.py`](verify_digraph_reed_half.py) | Standalone exact-arithmetic checks |
| [`CITATION.cff`](CITATION.cff) | Citation metadata |
| [`.zenodo.json`](.zenodo.json) | Deposit metadata |

## Build

Run the following command from the repository root.

```sh
tectonic main.tex
```

## Finite checks

The verifier uses only the Python standard library. Both commands should end with `PASS`.

```sh
OMP_NUM_THREADS=1 python3 -W error -I -B verify_digraph_reed_half.py
OMP_NUM_THREADS=1 python3 -O verify_digraph_reed_half.py
```

The exhaustive sweep covers 4,165 labelled digraphs of orders one through four, 8,411 maximum partial colourings with holes up to colour relabelling, and 23,361 proposal patterns. Further checks include 33,866 conflict-graph and distinguished-set pairs, 1,079,847 core tuples, 344,520 geometric parameter triples, and 15 negative controls. All general results are proved analytically in the manuscript.

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.

## Licence

The preprint is licensed under [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). The verification script retains the MIT notice for the code it adapts.
