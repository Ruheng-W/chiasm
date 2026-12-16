"""Optional CUDA acceleration for batch CHIASM statistical scoring.

Pure-CPU installations work with zero GPU dependencies; when CuPy and a CUDA-capable
NVIDIA GPU are available, `batch_log_sfbb_null` executes exact vectorized CUDA GPU
kernels via `cupyx.scipy.special.gammaln` matched within < 1e-6 to the C++20/OpenMP
reference implementation.
"""
from __future__ import annotations

from typing import Tuple
import numpy as np

try:
    import cupy as cp  # type: ignore
    from cupyx.scipy.special import gammaln as _cp_gammaln  # type: ignore
    _HAS_CUPY = cp.cuda.runtime.getDeviceCount() > 0
except Exception:
    cp = None
    _cp_gammaln = None
    _HAS_CUPY = False


def cuda_available() -> bool:
    """Return True iff a CUDA GPU and CuPy are available."""
    return bool(_HAS_CUPY)


def batch_log_sfbb_null_cpu(
    k0: np.ndarray,
    n0: np.ndarray,
    k1: np.ndarray,
    n1: np.ndarray,
    e0: np.ndarray,
    kappa0: np.ndarray,
    e1: np.ndarray,
    kappa1: np.ndarray,
) -> np.ndarray:
    """Exact C++20 reference evaluation of Strand-Factored Beta-Binomial null."""
    from ._core import log_sfbb_null

    N = len(k0)
    out = np.empty(N, dtype=np.float64)
    for i in range(N):
        out[i] = log_sfbb_null(
            int(k0[i]), int(n0[i]), int(k1[i]), int(n1[i]),
            float(e0[i]), float(kappa0[i]), float(e1[i]), float(kappa1[i]),
        )
    return out


def _cuda_log_bb(k, n, e, kap):
    k_c = cp.clip(k, 0, n).astype(cp.float64)
    n_f = n.astype(cp.float64)
    a = cp.maximum(1e-4, e * kap)
    b = cp.maximum(1e-4, (1.0 - e) * kap)
    ll = (
        _cp_gammaln(n_f + 1.0)
        - _cp_gammaln(k_c + 1.0)
        - _cp_gammaln(n_f - k_c + 1.0)
        + _cp_gammaln(k_c + a)
        + _cp_gammaln(n_f - k_c + b)
        - _cp_gammaln(n_f + a + b)
        - _cp_gammaln(a)
        - _cp_gammaln(b)
        + _cp_gammaln(a + b)
    )
    return cp.where(n > 0, ll, 0.0)


def batch_log_sfbb_null(
    k0: np.ndarray,
    n0: np.ndarray,
    k1: np.ndarray,
    n1: np.ndarray,
    e0: np.ndarray,
    kappa0: np.ndarray,
    e1: np.ndarray,
    kappa1: np.ndarray,
    use_cuda: bool | None = None,
) -> Tuple[np.ndarray, str]:
    """Compute batch Strand-Factored Beta-Binomial null log-likelihoods on CUDA (if available) or CPU."""
    want_cuda = _HAS_CUPY if use_cuda is None else bool(use_cuda)
    if want_cuda and _HAS_CUPY:
        d_k0 = cp.asarray(k0, dtype=cp.int32)
        d_n0 = cp.asarray(n0, dtype=cp.int32)
        d_k1 = cp.asarray(k1, dtype=cp.int32)
        d_n1 = cp.asarray(n1, dtype=cp.int32)
        d_e0 = cp.asarray(e0, dtype=cp.float64)
        d_kap0 = cp.asarray(kappa0, dtype=cp.float64)
        d_e1 = cp.asarray(e1, dtype=cp.float64)
        d_kap1 = cp.asarray(kappa1, dtype=cp.float64)
        d_out = _cuda_log_bb(d_k0, d_n0, d_e0, d_kap0) + _cuda_log_bb(d_k1, d_n1, d_e1, d_kap1)
        cp.cuda.Stream.null.synchronize()
        return cp.asnumpy(d_out), "cuda"
    return batch_log_sfbb_null_cpu(k0, n0, k1, n1, e0, kappa0, e1, kappa1), "cpu"
