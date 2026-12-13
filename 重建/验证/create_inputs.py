"""Create the deliberately chosen ISO command cases before invoking either executable."""

from pathlib import Path

CASES = {
    "p1-gamma": (1, "GM1", None),
    "pbar1-even-gamma": (2, "GM1+", None),
    "pbar1-odd-gamma": (2, "GM1-", None),
    "p1-generic": (1, "GP1GQ1", "1/4,1/5,1/6"),
    "pbar1-odd-period": (2, "GP1", "1/3,1/5,1/7"),
    "pbar1-equivalent-fractions": (2, "GP1", "2/6,3/15,2/14"),
    "pbar1-coupled-coordinates": (2, "GP1", "1/3,1/3,1/5"),
    "pbar1-even-period": (2, "GP1", "1/4,1/6,1/8"),
    "cubic-polar": (221, "GM4-", None),
    "cubic-axial": (221, "GM4+", None),
    "cubic-trivial": (221, "GM1+", None),
}

CONTROLS = {
    "unsupported-parent": (5, "GM1", None),
    "special-k-in-generic-route": (2, "GP1", "1/2,0,0"),
    "excessive-period": (2, "GP1", "1/4096,1/3,0"),
    "zero-denominator": (2, "GP1", "1/3,1/0,1/7"),
    "misplaced-k": (221, "GM4-", "1/3,0,0"),
    "p1-wrong-generic-label": (1, "GP1", "1/4,1/5,1/6"),
}


def command_stream(parent, irrep, k):
    yield "PAGE NOBREAK"
    yield "SCREEN 132"
    yield "LABEL ELEMENT INTERNATIONAL"
    yield "LABEL VECTOR CONVENTIONAL"
    yield f"VALUE PARENT {parent}"
    yield f"VALUE IRREP {irrep}"
    if k is not None:
        yield f"VALUE KVALUE 3,{k}"
    yield "SHOW SUBGROUP"
    yield "SHOW DIRECTION"
    yield "SHOW BASIS"
    yield "SHOW ORIGIN"
    yield "SHOW SIZE"
    yield "SHOW ELEMENTS"
    yield "DISPLAY ISOTROPY"
    if k is not None:
        yield ""  # Accept native missing-cache prompt in a fresh reference directory.
    yield "QUIT"


def main():
    verification = Path(__file__).resolve().parent
    for label, queries in (("inputs", CASES), ("controls", CONTROLS)):
        for key, spec in queries.items():
            destination = verification / label / f"{key}.in"
            destination.write_text("\n".join(command_stream(*spec)) + "\n", encoding="ascii")

    overlong = verification / "controls" / "overlong-record.in"
    test = list(command_stream(*CASES["pbar1-odd-period"]))
    index = next(i for i, line in enumerate(test) if line.startswith("VALUE KVALUE"))
    test[index] = test[index].ljust(2048) + "INVALID"
    overlong.write_text("\n".join(test) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
