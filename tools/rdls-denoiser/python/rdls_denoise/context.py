"""Per-call context handed to every denoising algorithm."""

from dataclasses import dataclass, field
from typing import Dict


@dataclass(frozen=True)
class Context:
    """What the codec told us about the band being denoised.

    width, height: size of the band (the samples are row-major, x runs along
        a row).
    level:   decomposition level, 0 = finest.
    step_id: DWT step: 3/5 vertical predict/update, 7/11 horizontal on the
        low-pass rows, 8/12 horizontal on the high-pass rows.
    forward: True while encoding. The decoder repeats the same call on the
        reconstructed samples (forward=False), so an algorithm must not
        depend on this flag to produce different results.
    params:  the --param key=value pairs of the command line.
    """

    width: int
    height: int
    level: int
    step_id: int
    forward: bool
    params: Dict[str, str] = field(default_factory=dict)

    def get_int(self, name: str, default: int) -> int:
        raw = self.params.get(name)
        if raw is None:
            return default
        try:
            return int(raw)
        except ValueError:
            raise ValueError("parameter %s=%r is not an integer" % (name, raw))

    def radii(self):
        """Window radii (rx, ry) from the params rx and ry (default 1, 1)."""
        rx, ry = self.get_int("rx", 1), self.get_int("ry", 1)
        if rx < 0 or ry < 0:
            raise ValueError("window radii must not be negative")
        return rx, ry
