# Collisions in Ordered-Factorization Profiles

**Spicy Shark** · Preprint v1.6 · December 17, 2026 · No peer review claimed

[Read the paper (22 pages)](paper.pdf) · [Full proofs and appendices (58 pages)](paper/anc/full_manuscript_v16.pdf) · [Verification guide](paper/anc/README.md)

How many ordered-factorization counts do you need to recover the exponents in an integer’s prime factorization?

Take the exponent patterns **(1, 5, 5)** and **(2, 2, 7)**. Both describe integers with three distinct prime factors and eleven prime factors counted with multiplicity. Each integer has 72 divisors, so each has 70 ordered factorizations into two factors greater than one. Counting factorizations into three factors separates them.

| Exponents | One factor | Two factors | Three factors |
|---|---:|---:|---:|
| (1, 5, 5) | 1 | 70 | 1,110 |
| (2, 2, 7) | 1 | 70 | 1,083 |

## When can reconstruction first fail?

Fix the number of distinct primes and the total number of prime factors counted with multiplicity. A *collision at depth* $m$ occurs when two different exponent multisets with those totals agree on all ordered-factorization counts from 1 through $m$. Write $C(m)$ for the smallest total weight of such a pair, allowing the common number of distinct primes to vary.

For example, the first five counts determine the exponent multiset through weight **789**. At weight **790**, two [different patterns of length 17](paper/anc/certificates/c5_upper_witness_790.json) agree.

| Depth $m$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lower bound | 4 | 11 | 39 | 121 | 790 | 2,251 | 5,026 | 5,026 |
| Upper bound | 4 | 11 | 39 | 121 | 790 | 3,509 | 20,060 | 163,751 |

Theorem 3.1 gives $C(m)>m^3/5$ for all sufficiently large $m$. A separate effective estimate gives $C(m)>m^3/100$ for every integer $m\ge187081$. The paper also gives $\log C(m)\le 2m+O(\sqrt m)$. Whether $C(m)/m^3$ tends to infinity remains open in this work.

## Reproduce the computations

Download the [versioned source archive](https://github.com/spicysharkco/ordered-factorization-profiles/archive/refs/tags/v1.6.zip) or clone this repository. From its root, run the following command with Python 3.10 or later. The checks use the standard library and work offline.

```sh
python3 -I -B verify.py
```

The runner checks the file inventory, enumerates the smaller partitions for depths 1–3, verifies explicit collisions through depth 8, regenerates the 200 scalar cells, tests all 138 finite-chain rows and checks the lower-bound certificates for depths 4–7. The depth-8 lower bound follows from monotonicity. All 21 [branch certificate files](paper/anc/components/) are included.

These computations check the finite parts of the argument. The analytic estimates and limiting arguments require reading the proofs. The [verification guide](paper/anc/README.md) describes each checker and the limits of the supplementary records.

## Sources and citation

The [core manuscript](paper/main.tex) includes a [prepared bibliography](paper/main.bbl). The [full manuscript](full/factorization_profiles_v16.tex) and [chain table](supplementary/chain_table_v16.tex) have separate sources. To rebuild with Tectonic, use an output folder outside the verified archive.

```sh
mkdir -p build
tectonic -X compile --outdir build paper/main.tex
tectonic -X compile --outdir build full/factorization_profiles_v16.tex
tectonic -X compile --outdir build supplementary/chain_table_v16.tex
```

Spicy Shark (2026). *Collisions in Ordered-Factorization Profiles*. [Preprint, version 1.6](https://github.com/spicysharkco/ordered-factorization-profiles/releases/tag/v1.6).

**AI assistance.** ChatGPT and Claude contributed to research, proofs, computation, literature searches and drafting throughout the manuscripts. Codex assisted with the release and computational verification. Each manuscript describes this work before the references.
