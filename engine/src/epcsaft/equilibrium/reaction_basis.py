"""Construct reaction declarations from explicit elemental formulas."""

from collections.abc import Mapping, Sequence
from fractions import Fraction
from math import lcm


def generate_reaction_basis(
    formulas: Mapping[str, Mapping[str, int]],
    charges: Mapping[str, int],
    primary_species: Sequence[str],
) -> list[dict[str, int]]:
    """Return a primitive integer stoichiometry mapping per secondary species.

    Supply nonnegative integer atom counts by species and element, and a signed
    integer charge for each species (zero for a neutral species). Omitted
    element counts are zero. The primary species must form an independent
    spanning set of the element-and-charge columns. Secondary species follow
    formula declaration order, with a positive coefficient for the secondary
    species in its reaction. Zero coefficients are omitted.

    Raises ValueError for invalid declarations or an invalid primary set.
    Pass each mapping to Reaction with a target for its signed coefficients.

    Examples
    --------
    >>> from epcsaft.equilibrium import generate_reaction_basis
    >>> generate_reaction_basis(
    ...     {"H2": {"H": 2}, "O2": {"O": 2}, "H2O": {"H": 2, "O": 1}},
    ...     {"H2": 0, "O2": 0, "H2O": 0}, ["H2", "O2"],
    ... )
    [{'H2': -2, 'O2': -1, 'H2O': 2}]
    """
    if not formulas:
        raise ValueError("declare at least one species formula")
    if charges.keys() != formulas.keys():
        raise ValueError("declare a charge for exactly the species in formulas")
    for species, counts in formulas.items():
        if type(charges[species]) is not int:
            raise ValueError(f"charge for {species!r} must be an integer")
        for element, count in counts.items():
            if type(count) is not int or count < 0:
                raise ValueError(f"count of {element!r} in {species!r} must be a nonnegative integer")
        if charges[species] == 0 and not any(counts.values()):
            raise ValueError(f"species {species!r} must declare at least one nonzero element count or charge")

    primary = tuple(primary_species)
    if len(set(primary)) != len(primary):
        raise ValueError(f"duplicate primary species in {primary!r}")
    for species in primary:
        if species not in formulas:
            raise ValueError(f"unknown primary species {species!r}")
    primary_set = set(primary)
    secondary = [species for species in formulas if species not in primary_set]
    columns = [*primary, *secondary]
    elements = dict.fromkeys(element for counts in formulas.values() for element in counts)
    matrix = [[formulas[species].get(element, 0) for species in columns] for element in elements]
    matrix.append([charges[species] for species in columns])

    # Admit independent rows in declaration order and reduce their primary block to identity.
    pivots: dict[int, list[Fraction]] = {}
    for values in matrix:
        row = [Fraction(value) for value in values]
        for index, pivot_row in pivots.items():
            factor = row[index]
            if factor:
                row = [value - factor * pivot for value, pivot in zip(row, pivot_row, strict=True)]
        column = next((index for index, value in enumerate(row) if value), None)
        if column is None:
            continue
        if column >= len(primary):
            raise ValueError(f"primary species {primary!r} do not span the element and charge rows")
        scale = row[column]
        row = [value / scale for value in row]
        for index, pivot_row in pivots.items():
            factor = pivot_row[column]
            if factor:
                pivots[index] = [value - factor * pivot for value, pivot in zip(pivot_row, row, strict=True)]
        pivots[column] = row
    if len(pivots) != len(primary):
        raise ValueError(f"dependent primary species {primary!r}")

    reactions = []
    for column, species in enumerate(secondary, start=len(primary)):
        coefficients = [-pivots[index][column] for index in range(len(primary))]
        # The secondary coefficient starts at one, so clearing denominators gives primitive integers.
        denominator = lcm(*(value.denominator for value in coefficients))
        stoichiometry = {
            name: value.numerator * (denominator // value.denominator)
            for name, value in zip(primary, coefficients, strict=True) if value
        }
        stoichiometry[species] = denominator
        if any(sum(value * stoichiometry.get(name, 0) for name, value in zip(columns, row, strict=True))
               for row in matrix):
            raise ArithmeticError(f"reaction for {species!r} does not conserve elements and charge")
        reactions.append(stoichiometry)
    return reactions
