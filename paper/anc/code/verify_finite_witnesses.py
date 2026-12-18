#!/usr/bin/env python3
"""Exact, standard-library verification of supplied finite witnesses.

With no arguments, verify the four current collision upper witnesses in
../certificates relative to this script.  Repeated --large-kernel FILE options
instead verify only the selected large-prime kernel witnesses.  The latter
mode checks the rows (p, j) with p > m, 1 <= j < m.  It does not check affine
rows, small-prime rows, the prime p = m, or minimality of any endpoint.

The default checks cover depths 5, 6, 7 and 8. Use the ancillary SHA256SUMS
separately to pin the input files. Every successful result also records the
file's SHA-256. Verification proves only the supplied upper witnesses and
does not prove lower bounds or optimality.
"""

from __future__ import annotations

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re
import sys
from typing import Any


class VerificationError(Exception):
    """An input or certificate check failed."""


def require(condition: bool, message: str) -> None:
    if not condition:
        raise VerificationError(message)


def exact_int(value: Any, name: str, minimum: int | None = None) -> int:
    require(type(value) is int, f"{name} must be a JSON integer")
    if minimum is not None:
        require(value >= minimum, f"{name} must be at least {minimum}")
    return value


def unique_object(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    result: dict[str, Any] = {}
    for key, value in pairs:
        require(key not in result, f"duplicate JSON key: {key}")
        result[key] = value
    return result


def read_certificate(path: Path) -> tuple[dict[str, Any], str]:
    raw = path.read_bytes()
    obj = json.loads(raw.decode("utf-8"), object_pairs_hook=unique_object)
    require(type(obj) is dict, f"{path.name}: certificate must be an object")
    return obj, hashlib.sha256(raw).hexdigest()


def coefficients(exponents: list[int]) -> list[int]:
    """Ascending coefficients of the monic product prod(X + e)."""
    poly = [1]
    for exponent in exponents:
        product = [0] * (len(poly) + 1)
        for degree, coefficient in enumerate(poly):
            product[degree] += exponent * coefficient
            product[degree + 1] += coefficient
        poly = product
    return poly


def trim(poly: list[int]) -> list[int]:
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    return poly


def divide_by_root(poly: list[int], root: int) -> list[int]:
    """Divide ascending integer coefficients by X - root, requiring zero remainder."""
    require(len(poly) >= 2, f"difference has insufficient degree at root {root}")
    quotient = [0] * (len(poly) - 1)
    quotient[-1] = poly[-1]
    for degree in range(len(quotient) - 2, -1, -1):
        quotient[degree] = poly[degree + 1] + root * quotient[degree + 1]
    require(poly[0] + root * quotient[0] == 0,
            f"shifted-product identity fails at shift {root}")
    return trim(quotient)


def canonical_decimal(value: Any, name: str) -> int:
    require(type(value) is str and re.fullmatch(r"0|-?[1-9][0-9]*", value) is not None,
            f"{name} must be a canonical decimal integer string")
    return int(value)


def display_path(path: Path) -> str:
    root = Path(__file__).resolve().parents[1]
    try:
        return path.resolve().relative_to(root).as_posix()
    except ValueError:
        return path.name


def check_collision(path: Path, expected: dict[str, int]) -> dict[str, Any]:
    obj, digest = read_certificate(path)
    require(obj.get("format") == "integer-collision-witness-v1", "unsupported collision format")
    for name in ("m", "largest_exponent", "weight", "length", "support_size"):
        value = exact_int(obj.get(name), name, 1)
        require(value == expected[name], f"{path.name}: unexpected {name}")
    m, endpoint, weight = obj["m"], obj["largest_exponent"], obj["weight"]
    entries = obj.get("signed_support")
    require(type(entries) is list and bool(entries), "signed_support must be a nonempty list")
    signed: dict[int, int] = {}
    previous = 0
    for index, entry in enumerate(entries):
        require(type(entry) is list and len(entry) == 2, f"invalid signed entry {index}")
        exponent = exact_int(entry[0], f"signed_support[{index}][0]", 1)
        multiplicity = exact_int(entry[1], f"signed_support[{index}][1]")
        require(exponent > previous and multiplicity != 0,
                "signed_support must have increasing exponents and nonzero multiplicities")
        signed[exponent] = multiplicity
        previous = exponent
    require(len(signed) == obj["support_size"], "wrong union support size")
    lam, nu = obj.get("positive_pattern"), obj.get("negative_pattern")
    require(type(lam) is list and type(nu) is list, "the two patterns must be lists")
    require(bool(lam) and len(lam) == len(nu), "patterns must have equal positive lengths")
    require(len(lam) == expected["length"], "unexpected common reduced length")
    for side_name, side in (("positive_pattern", lam), ("negative_pattern", nu)):
        for index, exponent in enumerate(side):
            exact_int(exponent, f"{side_name}[{index}]", 1)
        require(sum(side) == weight, f"{side_name} has the wrong weight")
        require(side == sorted(side), f"{side_name} is not sorted")
    left_counts, right_counts = Counter(lam), Counter(nu)
    require(left_counts != right_counts, "the exponent multisets are identical")
    require(not (left_counts & right_counts), "the supplied witness is not reduced")
    require(signed == {e: left_counts[e] - right_counts[e]
                       for e in sorted(left_counts.keys() | right_counts.keys())},
            "signed_support does not specify the two displayed patterns")
    require(max(signed) == endpoint, "largest_exponent differs from the support")
    require(exact_int(obj.get("least_exponent"), "least_exponent", 1) == min(signed),
            "least_exponent differs from the support")
    require(exact_int(obj.get("maximum_multiplicity"), "maximum_multiplicity", 1)
            == max(abs(h) for h in signed.values()), "maximum_multiplicity differs")
    require(exact_int(obj.get("signed_multiplicity_gcd"), "signed_multiplicity_gcd", 1)
            == math.gcd(*signed.values()), "signed_multiplicity_gcd differs")

    products = []
    for shift in range(1, m):
        product = math.prod(e + shift for e in lam)
        require(product == math.prod(e + shift for e in nu),
                f"shifted products differ at shift {shift}")
        products.append(product)
    encoded_products = obj.get("common_shifted_products_decimal")
    require(type(encoded_products) is list and len(encoded_products) == m - 1,
            "wrong number of displayed shifted products")
    require([canonical_decimal(v, "common_shifted_products_decimal") for v in encoded_products]
            == products, "displayed common shifted products differ")
    if "common_d_1_through_m_decimal" in obj:
        encoded_d = obj["common_d_1_through_m_decimal"]
        require(type(encoded_d) is list and len(encoded_d) == m, "wrong d-count array length")
        for k, encoded in enumerate(encoded_d, start=1):
            count = math.prod(math.comb(e + k - 1, e) for e in lam)
            require(count == math.prod(math.comb(e + k - 1, e) for e in nu),
                    f"ordered-factorization counts differ at k={k}")
            require(canonical_decimal(encoded, f"d_{k}") == count, "displayed d-count differs")

    valuation_rows: dict[tuple[int, int], int] = {}
    for e, h in signed.items():
        for shift in range(1, m):
            for prime, valuation in prime_factorization(e + shift):
                key = (prime, shift)
                valuation_rows[key] = valuation_rows.get(key, 0) + h * valuation
    require(all(value == 0 for value in valuation_rows.values()), "nonzero valuation-row residual")
    if "nonzero_valuation_rows_checked" in obj:
        require(exact_int(obj["nonzero_valuation_rows_checked"], "nonzero_valuation_rows_checked", 1)
                == len(valuation_rows), "stored valuation row count differs")

    left_poly, right_poly = coefficients(lam), coefficients(nu)
    difference = trim([a - b for a, b in zip(left_poly, right_poly)])
    require(difference != [0], "the polynomial difference is zero")
    require(len(difference) - 1 <= len(lam) - 2,
            "leading terms did not cancel with equal length and weight")
    quotient = difference
    for shift in range(1, m):
        quotient = divide_by_root(quotient, shift)
    degree = len(quotient) - 1
    content = math.gcd(*quotient)
    polynomial = obj.get("polynomial")
    require(type(polynomial) is dict and polynomial.get("coefficient_order") == "ascending",
            "polynomial metadata must specify ascending coefficients")
    for key, value in (("quotient_degree", degree), ("quotient_content", content)):
        require(exact_int(polynomial.get(key), key, 0 if key == "quotient_degree" else 1)
                == expected[key] == value, f"incorrect {key}")
    require(exact_int(polynomial.get("difference_degree"), "difference_degree", 0)
            == len(difference) - 1, "incorrect difference degree")
    divisor = polynomial.get("divisor_coefficients")
    require(type(divisor) is list and all(type(x) is int for x in divisor),
            "divisor_coefficients must be JSON integers")
    require(divisor == coefficients([-j for j in range(1, m)]), "incorrect divisor polynomial")
    encoded_quotient = polynomial.get("quotient_coefficients_decimal")
    require(type(encoded_quotient) is list and len(encoded_quotient) == degree + 1,
            "incorrect quotient coefficient count")
    require([canonical_decimal(v, "quotient coefficient") for v in encoded_quotient] == quotient,
            "displayed quotient coefficients differ")

    return {
        "file": display_path(path),
        "sha256": digest,
        "status": "PASS",
        "claim": f"C({m}) <= {weight}",
        "scope": "collision upper witness only; no lower bound or optimality check",
        "m": m,
        "weight": weight,
        "common_reduced_length": len(lam),
        "union_support_size": len(signed),
        "least_exponent": min(signed),
        "largest_exponent": endpoint,
        "maximum_multiplicity": max(abs(h) for h in signed.values()),
        "shifted_products_equal": list(range(1, m)),
        "valuation_rows_checked": len(valuation_rows),
        "displayed_polynomial_coefficients_checked": True,
        "displayed_ordered_factorization_counts_checked": "common_d_1_through_m_decimal" in obj,
        "quotient_degree": degree,
        "quotient_content": content,
    }


def prime_factorization(n: int) -> list[tuple[int, int]]:
    """Return every prime factor and its exact valuation by trial division."""
    factors: list[tuple[int, int]] = []
    prime = 2
    while prime * prime <= n:
        valuation = 0
        while n % prime == 0:
            n //= prime
            valuation += 1
        if valuation:
            factors.append((prime, valuation))
        prime = 3 if prime == 2 else prime + 2
    if n > 1:
        factors.append((n, 1))
    return factors


def check_large_kernel(path: Path) -> dict[str, Any]:
    obj, digest = read_certificate(path)
    require(obj.get("format") == "first-large-kernel-v1", "unsupported kernel format")
    m = exact_int(obj.get("m"), "m", 2)
    require(7 <= m <= 13, "this replay accepts the supplied m = 7..13 kernel family")
    lower = exact_int(obj.get("A"), "A", 1)
    endpoint = exact_int(obj.get("E"), "E", lower)
    require(lower == m * m, "the supplied family uses A = m^2")
    entries = obj.get("h")
    require(type(entries) is list and bool(entries), "h must be a nonempty list")

    support: dict[int, int] = {}
    for index, entry in enumerate(entries):
        require(type(entry) is list and len(entry) == 2, f"invalid h entry {index}")
        exponent = exact_int(entry[0], f"h[{index}][0]", lower)
        require(exponent <= endpoint, f"h[{index}] is outside [A, E]")
        require(exponent not in support, f"duplicate exponent at h[{index}]")
        encoded = entry[1]
        require(type(encoded) is str and re.fullmatch(r"-?[1-9][0-9]*", encoded) is not None,
                f"h[{index}][1] must be a nonzero canonical decimal integer string")
        support[exponent] = int(encoded)

    rows: dict[tuple[int, int], int] = {}
    for exponent, coefficient in support.items():
        for shift in range(1, m):
            for prime, valuation in prime_factorization(exponent + shift):
                if prime > m:
                    key = (prime, shift)
                    rows[key] = rows.get(key, 0) + valuation * coefficient
    for (prime, shift), residual in rows.items():
        require(residual == 0, f"nonzero large-prime row residual at p={prime}, j={shift}")

    return {
        "file": display_path(path),
        "sha256": digest,
        "status": "PASS",
        "claim": "the displayed nonzero integer vector balances every row with p > m",
        "scope": "kernel witness only; no onset, rank, nullity, or minimality claim",
        "unchecked_row_families": ["all-ones", "exponent", "prime rows with p <= m"],
        "m": m,
        "A": lower,
        "E": endpoint,
        "support_size": len(support),
        "support_minimum": min(support),
        "support_maximum": max(support),
        "large_prime_rows_checked": len(rows),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--large-kernel", type=Path, action="append", default=[],
                        metavar="FILE", help="verify only these large-prime kernel files; may repeat")
    args = parser.parse_args()
    # The supplied exact kernel coordinates can contain thousands of digits.
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    try:
        if args.large_kernel:
            mode = "large_prime_kernel_witnesses"
            checks = [check_large_kernel(path.resolve()) for path in args.large_kernel]
        else:
            mode = "collision_upper_witnesses"
            certificates = Path(__file__).resolve().parents[1] / "certificates"
            checks = [
                check_collision(certificates / "c5_upper_witness_790.json",
                                {"m": 5, "largest_exponent": 206, "weight": 790, "length": 17,
                                 "support_size": 28, "quotient_degree": 11, "quotient_content": 2}),
                check_collision(certificates / "c6_upper_witness_3509.json",
                                {"m": 6, "largest_exponent": 777, "weight": 3509, "length": 31,
                                 "support_size": 52, "quotient_degree": 24, "quotient_content": 2}),
                check_collision(certificates / "c7_upper_witness_20060.json",
                                {"m": 7, "largest_exponent": 1339, "weight": 20060, "length": 97,
                                 "support_size": 154, "quotient_degree": 89, "quotient_content": 1}),
                check_collision(certificates / "c8_upper_witness_163751.json",
                                {"m": 8, "largest_exponent": 1648, "weight": 163751, "length": 506,
                                 "support_size": 438, "quotient_degree": 497, "quotient_content": 1}),
            ]
        print(json.dumps({"status": "PASS", "mode": mode, "checks": checks}, indent=2))
        return 0
    except (VerificationError, OSError, UnicodeError, ValueError, TypeError) as exc:
        print(json.dumps({"status": "FAIL", "error": str(exc)}, indent=2))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
