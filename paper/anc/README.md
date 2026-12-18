# Ancillary certificates and finite records

This directory accompanies *Collisions in Ordered-Factorization Profiles*, version 1.6. The files contain the two finite ingredients of the cubic lower-bound proof, finite collision certificates and witnesses, and supplementary finite records.

## Current finite bounds

| Depth \(m\) | Lower bound | Upper bound | Lower-bound evidence | Upper-bound evidence |
|---:|---:|---:|---|---|
| 1 | 4 | 4 | Exhaustive partitions | Pair in the full manuscript |
| 2 | 11 | 11 | Exhaustive partitions | Pair in the full manuscript |
| 3 | 39 | 39 | Exhaustive partitions | Pair in the full manuscript |
| 4 | 121 | 121 | Complete exact certificate at budget 120 | Polynomial identity in the manuscripts |
| 5 | 790 | 790 | Complete exact certificate at budget 789 | `certificates/c5_upper_witness_790.json` |
| 6 | 2251 | 3509 | Closed chain at budget 2250; all components included | `certificates/c6_upper_witness_3509.json` |
| 7 | 5026 | 20060 | Closed chain at budget 5025; all components included | `certificates/c7_upper_witness_20060.json` |
| 8 | 5026 | 163751 | Monotonicity: \(C(8)\ge C(7)\ge5026\) | `certificates/c8_upper_witness_163751.json` |

The complete lower-bound chains for depths 6 and 7 use [21 files](components/) whose hashes are pinned in two manifests. Depth 6 uses 12 files and depth 7 uses 9. The depth-8 lower bound depends on the same depth-7 certificate through monotonicity, with no separate depth-8 exclusion in this finite record.

`finite_record.json` states the bounds and their evidence separately. `certificate_index.json` identifies every data, code and documentation file by its path, byte count and SHA-256 digest. The supporting PDFs are pinned by `SHA256SUMS`, which covers every other file in this directory.

## Reproducible verification

Run the commands below from this ancillary directory. `witness_verification.json` specifies the exact upper-witness command, the checker and input hashes, the expected exit code, and the expected result fields for depths 5, 6, 7 and 8. It is a command-and-expected-results specification. The default replay checks that specification against the included metadata; the exact witness command evaluates the mathematical identities.

The scalar cells, sufficient-test chain and lower-exclusion certificates each have a separate mathematical replay command below. Hash and transcription checks identify their files and printed parameters. The large-kernel command checks selected stored vectors; the availability notes distinguish those witnesses from complete onset, rank and minimum certificates.

## Default integrity and transcription check

Run from this directory:

```sh
python3 -I -B replay.py
```

This command uses only the Python standard library. It checks the exhaustive `SHA256SUMS` inventory, all certificate-index hashes, the 138 chain-table rows against their certificate, the printed integer parameter rule and joins, the 200 scalar-cell records and recorded maximum, the current finite bounds, the component availability record, and the upper-witness command and expected-result specification. It does not run any mathematical certificate program or search. Exit code 0 means that these artifact and transcription checks passed; it is not a fresh verification of lower bounds, minimum stopping sets or analytic interval computations.

All components are included. The integrity check expects zero missing components for depths 6 and 7 and rejects changes to this inventory. Run the commands with `-B` to avoid creating bytecode files here.

## Exact upper-witness check

```sh
python3 -I -B code/verify_finite_witnesses.py
```

With no arguments this checks exactly the four included depth-5 through depth-8 collision witnesses. The command reconstructs both exponent multisets from `signed_support`, checks their equal lengths and weights, evaluates every required shifted product, checks every valuation row, and verifies the displayed polynomial quotient coefficient by coefficient. It checks the displayed ordered-factorization counts when present. A successful command returns exit code 0 and JSON with `status` equal to `PASS`, `mode` equal to `collision_upper_witnesses`, and the four expected checks in `witness_verification.json`. Each JSON file uses `integer-collision-witness-v1`. `signed_support` is a sorted list of pairs `[e, h]` with positive exponent `e` and nonzero integer multiplicity `h`; positive and negative multiplicities specify the two disjoint exponent multisets. Each file includes the two expanded patterns and their weight and length. Polynomial coefficient arrays are in ascending order; decimal strings preserve arbitrary-size exact integers.

| Depth | Common weight | Common reduced length | Union support size | Largest exponent | Signed multiplicity gcd | Quotient degree | Quotient content |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 5 | 790 | 17 | 28 | 206 | 1 | 11 | 2 |
| 6 | 3509 | 31 | 52 | 777 | 1 | 24 | 2 |
| 7 | 20060 | 97 | 154 | 1339 | 1 | 89 | 1 |
| 8 | 163751 | 506 | 438 | 1648 | 1 | 497 | 1 |

The root field `signed_multiplicity_gcd` is the positive greatest common divisor of the signed multiplicities \(h_e\), calculated by `math.gcd(*signed.values())`. The polynomial field `quotient_content` is the positive greatest common divisor of the integer coefficients of \(R=(P_\lambda-P_\nu)/\prod_{j=1}^{m-1}(X-j)\). These are distinct quantities: all four witnesses have signed multiplicity gcd 1, while their quotient contents are 2, 2, 1 and 1. The term **quotient content** and the key `quotient_content` refer only to the polynomial \(R\). A successful check proves the stated upper bound only. Optimality and lower bounds require their separate evidence.

## The cubic sufficient-test chain

`cubic_chain_m187081.json` contains the 138 exact parameter records. Its SHA-256 digest is:

```text
77981c1aefac988205a1379e32f1b4eee1065813a1204a8922fb14f1147ccc6f
```

`chain_table_v16.csv` and `chain_table_v16.pdf` print the columns `i`, `m_i`, `T_i`, `l_i` and `q_i` for every index \(0\le i<138\). The rule is

\[
r_i=2\left\lfloor\frac{m_i-1}{2}\right\rfloor,
\qquad q_i=r_i/2-\ell_i-1.
\]

The value \(m_{138}=2^{100}\) is the terminal sentinel, not a tested row. Exact integer joins require \(T_i\ge\lfloor(m_{i+1}-1)^3/100\rfloor\); the minimum integer join slack is zero. The manuscript retains the distinct strict inequality \(8748/10000<7/8\).

The optional mathematical replay is:

```sh
python3 -I -B code/cubic_finite_chain.py verify cubic_chain_m187081.json
```

It evaluates the stored finite sufficient test with exact fractions and 160-digit Decimal logarithm enclosures widened by \(10^{-140}\), within its explicit 13,000-bit logarithm-input bound. It verifies every sufficient test and the coverage joins. The analytic argument for depths at least \(2^{100}\) is in the manuscript. No claim is made that 187081 is a least onset.

## The scalar cells

`scalar_cells.json` gives the 200 scalar cells. Its SHA-256 digest is:

```text
dc81a80377660c927634b3ce3123c2874e6f29b799a2f6ec064ac22b72094c27
```

The recorded maximum is \(983856135437/10^{12}=0.983856135437<0.99\), attained at cell 199 with midpoint \(799/4000\). `code/verify_scalar_cells.py` uses 320-bit outward integer intervals, the stated 101-term series, 128 terms per cell, a Lipschitz bound of 169 and the exact remainder bounds described in the manuscript.

An optional replay that writes a newly computed output outside this archive is:

```sh
python3 -I -B code/verify_scalar_cells.py --out /tmp/recomputed_scalar_cells.json
```

Its source SHA-256 is `676457b3c97f60cbb34304acae650387a2ae60da75afa1f2cd087d1488d36c2e`. The optional computation is distinct from the default integrity check.

## Exact lower exclusions and branch certificates

The complete depth-4 and depth-5 lower-bound certificates can be replayed with:

```sh
python3 -I -B verify_collision_cert.py -m 4 -T 120 certificates/c4_T120.json
python3 -I -B verify_collision_cert.py -m 5 -T 789 certificates/c5_T789.json.gz
```

`certificates/c5_T300.json` gives the weaker budget-300 exclusion. Its replay command is `python3 -I -B verify_collision_cert.py -m 5 -T 300 certificates/c5_T300.json`. The depth-5 lower bound 790 uses the budget-789 certificate.

The branch manifests are:

- `certificates/c6_T2250_branch.json`: 12 unique component paths under `components/c6_T2250/`.
- `certificates/c7_T5025_branch.json`: 9 unique component paths under `components/c7_T5025/`.

Each manifest pins the SHA-256 digest of every component and input file. Paths are relative to the directory containing `verify_branch_cert.py`. The depth-6 files use `cascade/` and `push/` subdirectories; the depth-7 files use `cascade/`, `compress1/`, `compress2/` and forest files. `certificate_index.json` lists all 21 paths and hashes.

Run both chains from this directory.

```sh
python3 -I -B verify_branch_cert.py certificates/c6_T2250_branch.json
python3 -I -B verify_branch_cert.py certificates/c7_T5025_branch.json
```

The checker reconstructs the valuation matrix, all relevant dual bounds and the branch/compression operations with exact arithmetic. It imports the adjacent standard-library `verify_collision_cert.py`. For the pinned components, the expected conclusions are \(C(6)\ge2251\) and \(C(7)\ge5026\), respectively, with exit code 0.

## Full-paper finite records

`full_manuscript_v16.pdf` gives the extended manuscript. Its finite supplementary remarks use these records:

- `large_row_onsets.json`, `data/large_row_profile_summary.json`, and `data/large_row_kernel/first_large_m7.json` through `first_large_m13.json` describe the finite large-row onsets for \(m=7,\ldots,14\). The seven stored integer vectors establish existence in the \(p>m\) kernel when checked. They do not establish firstness, nullity or minimum stopping-set size by themselves. The complete prefix-rank certificates and the depth-14 kernel vector are not included.
- `stopping_set_records.json`, `data/stopping_results_summary.json`, and the files under `data/stopping/` contain the displayed unsigned and signed witnesses, endpoint summaries and witness-cover records. Complete LRAT, VIPR, dual-tree and rank proof packages for their minimum and onset assertions are not included. Unsigned forced-onset minima have their maximum fixed at the onset; they do not show size growth in a fixed polynomial window. The ranges at \((m,E)=(7,930)\), \((8,1534)\), and the unsigned depth-12 onset remain \(27\ldots32\), \(48\ldots61\), and \(400\ldots412\), respectively.
- `supplementary_records.json` distinguishes exact rank and peeling records, a finite residual example, numerical continuum screening, solver-only raw data, and sufficient support-window tests. Its numerical tables carry their stated evidence levels; the corresponding unavailable proof objects are listed in the availability fields.

The row models are distinct: **strict** uses \(p>m\); **boundary** uses \(p\ge m\); **all** additionally uses every residue class modulo \(p<m\). The 43-point signed witness at \((7,930)\) is valid in the strict model and when the small-prime residue rows are added, but fails the boundary row \(p=7,j=3\), residue 4. Its negative entries in that row are 53, 60, 116 and 284, with no positive entry.

For an optional check of one stored large-prime kernel vector:

```sh
python3 -I -B code/verify_finite_witnesses.py --large-kernel data/large_row_kernel/first_large_m7.json
```

The `--large-kernel` option may be repeated. This mode checks only the \(p>m\) rows of the selected vectors. It does not check affine or small-prime rows, and it does not establish a full collision, a minimum, an onset, a rank or a nullity.
