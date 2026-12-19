# Collisions in Ordered-Factorization Profiles

**Spicy Shark** · Number theory preprint · v1.6 · December 17, 2026

[Read the paper · 22 pages](paper.pdf) · [Full proofs and appendices · 58 pages](paper/anc/full_manuscript_v16.pdf) · [Download code and certificates](https://github.com/spicysharkco/ordered-factorization-profiles/archive/refs/tags/v1.6.zip)

**How many ways can you make 12 by multiplying two whole numbers greater than 1?**

**2 × 6 &nbsp; · &nbsp; 6 × 2 &nbsp; · &nbsp; 3 × 4 &nbsp; · &nbsp; 4 × 3**

That’s **four** ways if order matters. With three numbers, you get **three** ways by putting the 3 first, second or last in 2 × 2 × 3. Four numbers won’t work because even 2 × 2 × 2 × 2 is already 16.

Now hide the 12. If all you knew were those counts, could you tell which number we started with?

**18 gives exactly the same counts.** To see why, break both numbers down into primes.

**12 = 2 × 2 × 3** &nbsp; and &nbsp; **18 = 2 × 3 × 3**

In both numbers, one prime appears twice and another appears once. Swap the roles of 2 and 3 and every way to make 12 becomes a way to make 18. The full list of counts always reveals the pattern of repeats, even when it can’t tell you the number.

**What if you only get the first few counts?**

[![Each bar is one prime exponent. The two patterns each have 17 exponents summing to 790. Their largest exponents are 206 and 181.](figures/depth-five.svg)](paper/anc/certificates/c5_upper_witness_790.json)

Each bar shows how many times one prime appears. No orange bar is the same height as any teal bar. Yet the two patterns agree on the first five counts, down to the last digit of the **76-digit** fifth count. The sixth count finally tells them apart.

We wanted to know how small a pair like this could be. Both lists add up to **790**. The paper shows that no smaller total works for two different lists of equal length and equal sum that match all five counts.

[Background](#background) · [A small example](#a-small-example) · [Abstract](#abstract) · [See the two lists](#the-790-example) · [Explore the bounds](#how-large-must-a-collision-be) · [Run the checks](#verify-the-finite-results)

## Background

An *ordered factorization* writes a number as a product of whole numbers greater than 1, with different orders counted separately. Here’s the full comparison for 12 and 18.

| Factors | Ways to make 12 | Ways to make 18 | Count for each |
|---:|---|---|---:|
| 1 | 12 | 18 | 1 |
| 2 | 2 × 6, 3 × 4, 4 × 3, 6 × 2 | 2 × 9, 3 × 6, 6 × 3, 9 × 2 | 4 |
| 3 | 2 × 2 × 3, 2 × 3 × 2, 3 × 2 × 2 | 2 × 3 × 3, 3 × 2 × 3, 3 × 3 × 2 | 3 |
| 4 or more | None | None | 0 |

Read down the last column. The sequence **(1, 4, 3, 0, …)** is the *ordered-factorization profile* of both numbers. Write $12=2^2\cdot3^1$ and $18=2^1\cdot3^2$. Sort the exponents from smallest to largest and you get the same *exponent pattern* **(1, 2)** in both cases.

How many counts are enough? [Appendix L of the full manuscript](paper/anc/full_manuscript_v16.pdf) gives a useful example. If there are at most three distinct primes and you know the total number of prime factors counting repeats, the first three counts suffice.

Without a limit on the number of distinct primes, no fixed number of counts works for every integer. We ask how small two different patterns can be and still match the first few counts, even when we know their length and sum.

<details>
<summary>Where the question came from · divisor counts and infinite products</summary>

The project began with an infinite product containing one term $1-z^2/(ab)^2$ for each ordered pair of integers $a,b\ge 2$. At $z=12$, exactly four terms vanish, one for each pair in the 12 column. The multiplicity of that zero is the two-factor count. Using triples instead gives the three-factor count.

The counting problem has a long history. [Egger and Steiner, equation (174)](https://arxiv.org/pdf/1104.1364#page=33) study a related product weighted by the divisor function. [Sprittulla](https://arxiv.org/abs/1610.04826) studies ordered factorizations with a fixed number of factors. Our question goes in the other direction. Starting from the counts, what can we deduce about the integer?

</details>

## A small example

Consider $2^1\cdot3^5\cdot5^5$ and $2^2\cdot3^2\cdot5^7$. Both have three distinct primes and eleven prime factors counted with repetition. Their exponent patterns are $(1,5,5)$ and $(2,2,7)$.

![The exponent lists (1, 5, 5) and (2, 2, 7) both give 70 ordered pairs. The first gives 1,110 ordered triples and the second gives 1,083.](figures/ordered-pairs.svg)

Both integers have 72 divisors because $(1+1)(5+1)(5+1)=(2+1)(2+1)(7+1)=72$. Each divisor determines the first factor of an ordered pair. Excluding 1 and the integer itself leaves **70 pairs** on each side. The triple counts differ by **27**.

This is a *collision at depth two*. The first two counts agree even though the exponent patterns differ. The third count resolves the ambiguity between these two patterns.

## Abstract

For an integer $n\ge 2$, let $a_r(n)$ count the ordered factorizations of $n$ into exactly $r$ factors greater than one. We study how much of the multiset of prime exponents can be recovered from $a_1,\ldots,a_m$ when its length and sum are known. Let $C(m)$ be the smallest common sum for which two distinct multisets of equal length give the same first $m$ counts.

We show that such collisions exist at every depth and that, for all sufficiently large $m$,

$$
\frac{m^3}{5} \lt C(m) \le \exp(2m+O(\sqrt m)).
$$

The proof of the cubic lower bound combines constraints on prime divisibility with a weighted sum of logarithms. The first five thresholds are exactly 4, 11, 39, 121 and 790. We also give certified bounds at depths six through eight. Whether $C(m)$ grows faster than every constant multiple of $m^3$ remains open in this work.

## The 790 example

The [depth-five certificate](paper/anc/certificates/c5_upper_witness_790.json) gives these two lists, each sorted here from smallest to largest.

```text
A    4  6  6  8   9   9  18  20  25  33  47  47  59  61   65  167  206
B    5  5  5  7  11  11  19  22  24  30  31  48  53  54  132  152  181
```

Both give the following number of ordered factorizations into five factors.

```text
5615547652091608236057763874425710364747396760053914436315231576575897600005
```

<details>
<summary><strong>Check all six counts in Python</strong> · standard library only</summary>

Run this from the repository root. To count factorizations into $k$ slots with ones allowed, distribute each prime exponent independently among the slots. Inclusion–exclusion then removes the factorizations with one or more empty slots.

```python
import json
from math import comb, prod
from pathlib import Path

path = Path("paper/anc/certificates/c5_upper_witness_790.json")
pair = json.loads(path.read_text())
a, b = pair["positive_pattern"], pair["negative_pattern"]

def count(exponents, r):
    return sum(
        (-1)**(r - k) * comb(r, k) * prod(comb(e + k - 1, e) for e in exponents)
        for k in range(1, r + 1)
    )

for r in range(1, 7):
    x, y = count(a, r), count(b, r)
    print(r, len(str(x)), "match" if x == y else "differ")
```

The columns give the number of factors, the number of digits in the first count, and the comparison.

```text
1 1 match
2 25 match
3 44 match
4 61 match
5 76 match
6 90 differ
```

</details>

## How large must a collision be?

The **weight** of an exponent list is its sum. Let $C(m)$ be the least weight at which two different exponent multisets of equal length and weight agree on the first $m$ counts.

If the length and weight are known, the first five counts uniquely determine every pattern through weight **789**. The example at **790** shows exactly where that guarantee ends. The 17 entries count distinct primes. Their sum, 790, counts prime factors with repetition.

![Exact values of C(m) for depths one through five are 4, 11, 39, 121 and 790. The intervals for depths six, seven and eight are 2,251 to 3,509, 5,026 to 20,060 and 5,026 to 163,751.](figures/collision-bounds.svg)

Each step along the horizontal axis multiplies the weight by ten. At depth six, the [lower-bound certificate](paper/anc/certificates/c6_T2250_branch.json) rules out every weight through 2,250. A [specific pair](paper/anc/certificates/c6_upper_witness_3509.json) works at 3,509. The exact value of $C(6)$ remains open in this work. Depth eight inherits its lower bound from depth seven because matching eight counts requires matching seven.

<details>
<summary>Exact values and bounds as a table</summary>

| Depth | Lower bound | Upper bound |
|---:|---:|---:|
| 1 | 4 | 4 |
| 2 | 11 | 11 |
| 3 | 39 | 39 |
| 4 | 121 | 121 |
| 5 | 790 | 790 |
| 6 | 2,251 | 3,509 |
| 7 | 5,026 | 20,060 |
| 8 | 5,026 | 163,751 |

[Machine-readable record and evidence](paper/anc/finite_record.json)

</details>

## Beyond the finite cases

**Theorem 3.1** gives $C(m)>m^3/5$ for all sufficiently large $m$. In other words, once $m$ is large enough, the first $m$ counts uniquely identify every pattern of weight at most $m^3/5$ when its length and weight are known. The proof leaves the starting depth unspecified. A separate estimate gives $C(m)>m^3/100$ for every integer $m\ge187081$.

The key reduction turns a counting question into a comparison of products. For a list $E$ of prime exponents, define

$$
P_E(x)=\prod_{e\in E}(x+e).
$$

For lists of equal length, matching the first $m$ counts is equivalent to matching these products at $x=1,\ldots,m-1$. In the small example, the products agree at 1 but give **147** and **144** at 2. Section 2 derives the equivalence. Section 3 combines the prime divisibility constraints with a weighted sum of logarithms to prove the cubic bound.

The paper also gives $\log C(m)\le 2m+O(\sqrt m)$. **Does $C(m)/m^3$ tend to infinity?** Section 8 gives sufficient conditions and leaves the question open.

## Verify the finite results

From the root of the [v1.6 archive](https://github.com/spicysharkco/ordered-factorization-profiles/archive/refs/tags/v1.6.zip), run the following command with Python 3.10 or later. It works offline with the standard library.

```sh
python3 -I -B verify.py
```

The [runner](verify.py) checks the archive and then verifies three parts of the work.

- **Examples.** Check the collision pairs at depths one through eight.
- **Lower bounds.** Enumerate smaller partitions for depths one through three and replay the certificates for depths four through seven, including all [21 branch components](paper/anc/components/).
- **Cubic estimates.** Regenerate 200 scalar cells and test all 138 rows of the [finite chain](paper/anc/chain_table_v16.pdf).

A successful run ends with `PASS. Archive integrity and the main finite certificates verified.` The analytic estimates and limiting arguments require reading the proofs. The [verification guide](paper/anc/README.md) describes the scope of each check.

<details>
<summary>Rebuild the PDFs with Tectonic</summary>

The [core manuscript](paper/main.tex) uses a [prepared bibliography](paper/main.bbl). The [full manuscript](full/factorization_profiles_v16.tex) and [chain table](supplementary/chain_table_v16.tex) have separate sources. Write the outputs outside the verified archive.

```sh
mkdir -p build
tectonic -X compile --outdir build paper/main.tex
tectonic -X compile --outdir build full/factorization_profiles_v16.tex
tectonic -X compile --outdir build supplementary/chain_table_v16.tex
```

</details>

## Citation and research process

Spicy Shark (2026). *Collisions in Ordered-Factorization Profiles*. [Preprint, version 1.6](https://github.com/spicysharkco/ordered-factorization-profiles/releases/tag/v1.6) · [Citation metadata](CITATION.cff)

**AI assistance.** ChatGPT and Claude contributed to research, proofs, computation, literature searches and drafting throughout the manuscripts. Codex assisted with this README, the release, figures and computational verification. Each manuscript describes the research assistance before the references.
