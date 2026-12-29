from typing import Any

import numpy as np
from numpy.typing import NDArray

def solve(
    x: NDArray[np.float64],
    start: NDArray[np.int32],
    end: NDArray[np.int32],
    price: NDArray[np.float64],
    weight: NDArray[np.float64],
    lower: float,
    upper: float,
    k_min: int,
    k_max: int,
    seed: int,
    effort: float,
    seconds: float,
    cores: int,
) -> dict[str, Any]: ...
def pieces(n: int, start: NDArray[np.int32], end: NDArray[np.int32]) -> NDArray[np.int32]: ...
def noise(count: int, seed: int) -> NDArray[np.float64]: ...
