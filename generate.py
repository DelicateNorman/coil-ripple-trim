"""Generate a finite current setting and a polynomial for a separate lower bound."""

import json
import numpy as np

j = np.arange(-15, 16)
k = np.arange(16)
scale = 10**14


def cosine(alt):
    shift = np.sign(j) * ((-1.0) ** j if alt else 1) / 25
    phase = 2 * np.pi * (j + shift) / 31
    return np.cos(np.outer(phase, k))


# Even geometry: solve the sixteen cosine equations on the nonnegative half.
mat = cosine(False)[15:, :].T.copy()
mat[:, 1:] *= 2
w = np.rint(scale * np.linalg.solve(mat, 31 * np.eye(16)[0])).astype(np.int64)
w[0] = 31 * scale - 2 * w[1:].sum()
# Polynomial approximately one at the central node, zero elsewhere.
q = np.rint(scale * np.linalg.solve(cosine(True)[15:, :], np.eye(16)[0]))
print(
    json.dumps({"weights": w.tolist(), "test": q.astype(np.int64).tolist()}, indent=2)
)
