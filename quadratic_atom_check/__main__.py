"""Command-line interface for quadratic-atom-check."""

import argparse
import json
from dataclasses import asdict

from . import Order


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="quadratic-atom-check",
        description="Classify a + b*w in Z[w], where w^2 = t*w + u and t^2 + 4u < 0.",
    )
    parser.add_argument("t", type=int, help="linear coefficient in w^2")
    parser.add_argument("u", type=int, help="constant coefficient in w^2")
    parser.add_argument("a", type=int, help="constant coordinate of the element")
    parser.add_argument("b", type=int, help="w-coordinate of the element")
    parser.add_argument("--json", action="store_true", help="print a JSON result")
    args = parser.parse_args()
    try:
        order = Order(args.t, args.u)
    except ValueError as exc:
        parser.error(str(exc))

    result = order.check((args.a, args.b))
    if args.json:
        print(json.dumps(asdict(result)))
    else:
        print(f"{result.status} (norm {result.norm})")
        if result.factors is not None:
            x, y = result.factors
            print(f"{(args.a, args.b)} = {x} * {y}")


if __name__ == "__main__":
    main()
