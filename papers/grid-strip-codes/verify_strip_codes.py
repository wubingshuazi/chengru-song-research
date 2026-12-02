"""Verify the strip-code constructions using Python 3.10 or later.

A column mask records omitted vertices, with the least significant bit
for the top row. This checks all Hamming distances directly from the
graph. The lower bounds and the all-length insertion argument are in
strip_codes.tex.
"""

from itertools import combinations

OPEN_SEEDS = ("00600", "006000", "0028200", "00600600", "002820600", "0060240600")
CIRCULAR_SEEDS = ("06042", "028206", "0282060", "02820602", "028206042", "0282060282")
PERIOD = "028206"


def layout(rows, length, circular):
    """Return the omission masks for one optimal layout at length >= 5."""
    if length < 5 or rows not in (3, 4):
        raise ValueError("Expected three or four rows and at least five columns")

    if rows == 3:
        start = 0 if circular else 2
        stop = 2 * (length // 2) if circular else length - 2
        omitted_columns = range(start, stop, 2)
        return tuple(2 if col in omitted_columns else 0 for col in range(length))

    seeds = CIRCULAR_SEEDS if circular else OPEN_SEEDS
    repeats, residue = divmod(length - 5, 6)
    base = seeds[residue]
    for period in (PERIOD, PERIOD[4:] + PERIOD[:4]):
        cut = base.find(period[:3])
        if cut >= 0:
            return tuple(map(int, base[:cut] + period * repeats + base[cut:]))
    raise ValueError(f"Seed has no insertion site: {base}")


def minimum_distance(rows, omissions, circular):
    """Return the minimum distance among all fault and no-fault signatures."""
    length = len(omissions)
    signatures = [0]
    offsets = ((0, 0), (-1, 0), (1, 0), (0, -1), (0, 1))
    for col in range(length):
        for row in range(rows):
            signature = 0
            for dr, dc in offsets:
                r, c = row + dr, col + dc
                if circular:
                    c %= length
                if 0 <= r < rows and 0 <= c < length and not omissions[c] & (1 << r):
                    signature |= 1 << (c * rows + r)
            signatures.append(signature)
    return min((left ^ right).bit_count() for left, right in combinations(signatures, 2))


def verify():
    cases = 0
    for rows in (3, 4):
        for circular in (False, True):
            for length in range(5, 81):
                masks = layout(rows, length, circular)
                if rows == 3:
                    expected = (length if circular else length - 3) // 2
                else:
                    expected = (5 * length - (0 if circular else 13)) // 6
                actual = sum(mask.bit_count() for mask in masks)
                distance = minimum_distance(rows, masks, circular)
                if len(masks) != length or actual != expected or distance < 3:
                    raise AssertionError((rows, length, circular, actual, expected, distance))
                cases += 1
    print(f"Verified {cases} constructions at lengths 5 through 80.")
    print("Each attains the claimed omission count and has minimum distance >= 3.")


if __name__ == "__main__":
    verify()

