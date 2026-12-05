r"""Micro-Doppler: slow-time extraction and STFT spectrograms.

For a range bin (or band) the slow-time signal y[m] = Σ_r X_k[m, r] of
channel(s) k is taken from consecutive frames (contiguous when
``frame_period = M·Te``). Its short-time Fourier transform

    S(t, f) = |Σ_m y[m]·w[m − t]·exp(−j2πfm·Te)|²

is mapped to radial velocity v = f·λ/2 (positive = receding). A rotating
blade of length L at f_rot Hz has maximum micro-Doppler
f_max = 2·v_tip/λ = 4π·f_rot·L/λ (Chen, *The Micro-Doppler Effect in Radar*, 2019).

Gaps (S2-F7): with frame_period > M·Te the frames are *not* contiguous. ``slow_time(...,
return_times=True)`` gives the true sample times t = t_frame + m·Te + tx·Tc, and
``spectrogram(..., times=t)`` places the samples on the uniform 1/PRF grid, zero-fills the idle
gaps and reports wall-clock segment times plus the per-column data coverage. Joining non-contiguous
frames without times emits a :class:`MicroDopplerWarning`.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import scipy.signal

from ..config import RadarConfig
from .windows import get_window


class MicroDopplerWarning(UserWarning):
    """Slow time assembled from non-contiguous frames without true sample times."""


def frames_contiguous(cfg: RadarConfig) -> bool:
    """True when frame_period == M·Te (gap-free slow time)."""
    return abs(cfg.frame_period - cfg.n_chirps * cfg.te) <= 1e-9 * cfg.frame_period


def slow_time_times(cfg: RadarConfig, n_frames: int, t0: float = 0.0, tx: int = 0,
                    frame_times: "np.ndarray | None" = None) -> np.ndarray:
    """True slow-time sample times t = t_frame + m·Te + tx·Tc for consecutive frames."""
    tf = t0 + np.arange(n_frames) * cfg.frame_period if frame_times is None else np.asarray(frame_times, float)
    return (tf[:, None] + np.arange(cfg.n_chirps)[None] * cfg.te + tx * cfg.chirp_period).reshape(-1)


def slow_time(rfft_frames: np.ndarray | list[np.ndarray], range_bins: int | slice | np.ndarray,
              channels: int | slice | np.ndarray | None = 0, cfg: RadarConfig | None = None,
              tx: int = 0, return_times: bool = False, t0: float = 0.0,
              frame_times: "np.ndarray | None" = None):
    """Concatenate the slow-time signal of selected range bins over frames.

    rfft_frames : list of range-FFT cubes (K, M, Nr) or a single one.
    range_bins : bin index, slice or array (coherently summed). Prefer a
        single bin: with a Hann range window, adjacent bins of one tone
        alternate in phase, so their coherent sum nearly cancels and depends
        on the sub-bin position (it approximates the windowed first sample).
    channels : channel(s) to coherently sum (None = all). With a multi-TX
        ``cfg`` only channels of TX ``tx`` are used so samples are spaced Te.
    return_times : also return the true sample times (needs ``cfg``; frames start at
        ``t0 + i·frame_period`` or at ``frame_times``). Without it, joining non-contiguous frames
        (frame_period ≠ M·Te) emits a :class:`MicroDopplerWarning`.
    """
    frames = [rfft_frames] if isinstance(rfft_frames, np.ndarray) and rfft_frames.ndim == 3 else list(rfft_frames)
    y = []
    for X in frames:
        if cfg is not None and cfg.n_tx > 1:
            X = X[tx * cfg.n_rx:(tx + 1) * cfg.n_rx]
        Xc = X if channels is None else X[np.atleast_1d(np.arange(X.shape[0])[channels])]
        rb = np.atleast_1d(np.arange(X.shape[-1])[range_bins])
        y.append(Xc[..., rb].sum(axis=(0, 2)))
    y = np.concatenate(y)
    if return_times:
        if cfg is None:
            raise ValueError("return_times needs cfg")
        return y, slow_time_times(cfg, len(frames), t0, tx, frame_times)
    if cfg is not None and len(frames) > 1 and not frames_contiguous(cfg):
        warnings.warn(f"slow_time: frames are not contiguous (frame period {cfg.frame_period * 1e3:.3g} ms > "
                      f"M·Te = {cfg.n_chirps * cfg.te * 1e3:.3g} ms); the concatenated signal has no true time axis. "
                      "Use return_times=True and spectrogram(..., times=t).", MicroDopplerWarning, stacklevel=2)
    return y


@dataclass
class Spectrogram:
    """times [s] (centre of each STFT segment), velocity axis [m/s],
    frequency axis [Hz], power (n_freq, n_time) linear."""

    times: np.ndarray
    velocity: np.ndarray
    freq: np.ndarray
    power: np.ndarray
    coverage: np.ndarray | None = None     # fraction of real (non-gap) samples per column

    @property
    def power_db(self) -> np.ndarray:
        return 10 * np.log10(np.maximum(self.power, 1e-300))


def spectrogram(y: np.ndarray, prf: float, wavelength: float, nperseg: int = 128,
                noverlap: int | None = None, window: str = "hann", nfft: int | None = None,
                times: np.ndarray | None = None) -> Spectrogram:
    """Two-sided STFT spectrogram of a complex slow-time signal.

    prf = 1/Te [Hz]; frequency axis fftshifted; velocity v = f·λ/2.
    times : optional true sample times (from ``slow_time(..., return_times=True)``). The samples are
        placed on the uniform grid t0 + i/prf (nearest index), idle gaps are zero-filled, and the
        returned ``times`` are wall-clock segment centres; ``coverage`` is the fraction of real
        samples in each segment (0 inside a gap)."""
    noverlap = nperseg * 7 // 8 if noverlap is None else noverlap
    w = np.asarray(get_window(window, nperseg))
    t0 = 0.0
    mask = None
    if times is not None:
        times = np.asarray(times, float)
        if times.shape != y.shape:
            raise ValueError("times must match y")
        t0 = float(times[0])
        idx = np.rint((times - t0) * prf).astype(np.int64)
        if np.any(np.abs((times - t0) * prf - idx) > 1e-3) or np.any(np.diff(idx) <= 0):
            raise ValueError("sample times are not on a 1/prf grid")
        yy = np.zeros(int(idx[-1]) + 1, complex)
        yy[idx] = y
        mask = np.zeros(yy.size)
        mask[idx] = 1.0
        y = yy
    f, t, Z = scipy.signal.stft(y, fs=prf, window=w, nperseg=nperseg, noverlap=noverlap,
                                nfft=nfft, return_onesided=False, boundary=None, padded=False)
    f = np.fft.fftshift(f)
    Z = np.fft.fftshift(Z, axes=0)
    cov = None
    if mask is not None:
        step = nperseg - noverlap
        nseg = Z.shape[1]
        cov = np.array([mask[i * step:i * step + nperseg].mean() for i in range(nseg)])
    return Spectrogram(t + t0, f * wavelength / 2, f, np.abs(Z) ** 2, cov)


def blade_alias_check(cfg: RadarConfig, tip_speed: float) -> dict:
    """Tip-speed readout and aliasing flag (S7-F2): f_tip = 2·v_tip/λ; the blade band aliases when
    PRF = 1/Te < 2·f_tip (i.e. v_tip > vmax)."""
    f_tip = 2 * abs(tip_speed) / cfg.wavelength
    prf = 1 / cfg.te
    return {"tipSpeed": float(abs(tip_speed)), "fTipHz": float(f_tip), "prfHz": float(prf),
            "vmax": float(cfg.max_velocity), "aliased": bool(prf < 2 * f_tip),
            "foldFactor": float(2 * f_tip / prf)}


def doppler_extent(spec: Spectrogram, threshold_db: float = -25.0, noise_floor_db: float | None = None
                   ) -> tuple[float, float]:
    """(min, max) velocity whose time-maximum power exceeds
    ``max(peak + threshold_db, noise_floor + 6 dB)`` (micro-Doppler envelope)."""
    p = spec.power_db.max(axis=1)
    thr = p.max() + threshold_db
    if noise_floor_db is not None:
        thr = max(thr, noise_floor_db + 6)
    idx = np.where(p >= thr)[0]
    return float(spec.velocity[idx.min()]), float(spec.velocity[idx.max()])
