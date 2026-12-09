"""Translate association volumes on a common length basis."""


def rescale_volume(volume: float, source_diameter: float, target_diameter: float) -> float:
    """Preserve volume times diameter cubed."""
    return volume * (source_diameter / target_diameter) ** 3


def geometric_to_arithmetic_volume(volume: float, sigma_a: float, sigma_b: float) -> float:
    """Translate the geometric diameter basis while preserving legacy packet rounding."""
    return float(volume * (sigma_a * sigma_b) ** 1.5 / ((sigma_a + sigma_b) / 2) ** 3)
