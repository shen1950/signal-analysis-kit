"""signal-analysis-kit DSP 核心库（纯 Python 标准库，零第三方依赖）。

提供：FFT（radix-2 + Bluestein，任意长度）、窗函数（Hann/Hamming/Blackman/Flat-top）、
幅度谱与峰值插值、窗函数单频幅度估计、去均值/线性去趋势、Hilbert 包络（可选频带）、
常用滤波器（移动平均/中值/一阶低通/二阶 Butterworth biquad）、阶次跟踪重采样、滑动 RMS。

说明：FFT、Hilbert 与窗函数的设计思路参考了同一作者 MIT 许可的
motor-test-diagnostics 项目中的 dsp_core.py（作者自研，非第三方代码），
本文件是面向通用信号分析的独立实现，不依赖 numpy 等任何第三方包。
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Tuple

TWO_PI = 2.0 * math.pi


class DspError(ValueError):
    """DSP 参数或输入数据错误（中文消息）。"""


def _as_float_list(values: Sequence[float]) -> List[float]:
    out: List[float] = []
    for i, v in enumerate(values):
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise DspError(f"第 {i} 个采样值不是数值：{v!r}")
        f = float(v)
        if not math.isfinite(f):
            raise DspError(f"第 {i} 个采样值不是有限数值：{v!r}")
        out.append(f)
    return out


def _validate_signal(values: Sequence[float], min_len: int = 1, name: str = "信号") -> List[float]:
    x = _as_float_list(values)
    if len(x) < min_len:
        raise DspError(f"{name}至少需要 {min_len} 个采样点，当前只有 {len(x)} 个")
    return x


def _validate_fs(fs: float) -> float:
    if fs is None or not isinstance(fs, (int, float)) or isinstance(fs, bool) or not math.isfinite(float(fs)) or float(fs) <= 0:
        raise DspError(f"采样率 fs 必须为正有限数值，当前为 {fs!r}")
    return float(fs)


# ---------------------------------------------------------------------------
# FFT
# ---------------------------------------------------------------------------

def next_power_of_two(n: int) -> int:
    if n <= 0:
        raise DspError("next_power_of_two 需要 n > 0")
    if n == 1:
        return 1
    return 1 << (n - 1).bit_length()


def _fft_radix2(values: Sequence[complex], inverse: bool = False) -> List[complex]:
    n = len(values)
    if n == 0 or (n & (n - 1)) != 0:
        raise DspError("radix-2 FFT 需要长度为 2 的幂且非零")
    a = [complex(v) for v in values]
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit
            bit >>= 1
        j ^= bit
        if i < j:
            a[i], a[j] = a[j], a[i]
    length = 2
    sign = 1.0 if inverse else -1.0
    while length <= n:
        angle = sign * TWO_PI / length
        wlen = complex(math.cos(angle), math.sin(angle))
        half = length // 2
        for start in range(0, n, length):
            w = 1.0 + 0.0j
            for k in range(half):
                u = a[start + k]
                v = a[start + k + half] * w
                a[start + k] = u + v
                a[start + k + half] = u - v
                w *= wlen
        length <<= 1
    if inverse:
        return [x / n for x in a]
    return a


def _fft_bluestein(values: Sequence[complex], inverse: bool = False) -> List[complex]:
    n = len(values)
    if n == 0:
        raise DspError("FFT 至少需要 1 个采样点")
    if n & (n - 1) == 0:
        return _fft_radix2(values, inverse=inverse)
    if inverse:
        conj = [complex(v).conjugate() for v in values]
        out = _fft_bluestein(conj, inverse=False)
        return [v.conjugate() / n for v in out]
    seg_len = next_power_of_two(2 * n - 1)
    chirp = [
        complex(
            math.cos(-math.pi * ((k * k) % (2 * n)) / n),
            math.sin(-math.pi * ((k * k) % (2 * n)) / n),
        )
        for k in range(n)
    ]
    a = [0j] * seg_len
    b = [0j] * seg_len
    for k in range(n):
        a[k] = complex(values[k]) * chirp[k]
    b[0] = chirp[0].conjugate()
    for j in range(1, n):
        bj = chirp[j].conjugate()
        b[j] = bj
        b[seg_len - j] = bj
    fa = _fft_radix2(a)
    fb = _fft_radix2(b)
    fc = [fa[i] * fb[i] for i in range(seg_len)]
    conv = _fft_radix2(fc, inverse=True)
    return [chirp[k] * conv[k] for k in range(n)]


def fft(values: Sequence[complex], inverse: bool = False) -> List[complex]:
    """任意长度离散傅里叶变换（2 的幂走 radix-2，其余走 Bluestein）。"""
    if len(values) == 0:
        raise DspError("FFT 至少需要 1 个采样点")
    return _fft_bluestein(values, inverse=inverse)


# ---------------------------------------------------------------------------
# 统计与去趋势
# ---------------------------------------------------------------------------

def mean(values: Sequence[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def rms(values: Sequence[float]) -> float:
    if not values:
        return 0.0
    return math.sqrt(sum(v * v for v in values) / len(values))


def peak(values: Sequence[float]) -> float:
    return max((abs(v) for v in values), default=0.0)


def peak_to_peak(values: Sequence[float]) -> float:
    if not values:
        return 0.0
    return max(values) - min(values)


def energy(values: Sequence[float]) -> float:
    return sum(v * v for v in values)


def remove_mean(values: Sequence[float]) -> List[float]:
    m = mean(values)
    return [v - m for v in values]


def remove_linear_trend(values: Sequence[float]) -> List[float]:
    n = len(values)
    if n < 2:
        raise DspError("线性去趋势至少需要 2 个采样点")
    m = mean(values)
    i_mean = (n - 1) / 2.0
    sxx = sum((i - i_mean) ** 2 for i in range(n))
    sxy = sum((i - i_mean) * (values[i] - m) for i in range(n))
    slope = sxy / sxx if sxx > 0 else 0.0
    intercept = m - slope * i_mean
    return [values[i] - (intercept + slope * i) for i in range(n)]


def detrend(values: Sequence[float], mode: str = "linear") -> List[float]:
    x = _validate_signal(values, min_len=2)
    if mode == "none":
        return list(x)
    if mode == "mean":
        return remove_mean(x)
    if mode == "linear":
        return remove_linear_trend(x)
    raise DspError(f"不支持的 detrend 模式：{mode!r}（可选 none/mean/linear）")


# ---------------------------------------------------------------------------
# 窗函数
# ---------------------------------------------------------------------------

WINDOW_NAMES = ("rectangular", "hann", "hamming", "blackman", "flat-top")

_FLATTOP_A = (0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368)


def window_values(name: str, n: int) -> List[float]:
    """对称窗（分母 N-1），长度 n>=1。"""
    if not isinstance(n, int) or isinstance(n, bool) or n <= 0:
        raise DspError(f"窗长度必须为正整数，当前为 {n!r}")
    key = (name or "").strip().lower()
    if key in ("rect", "none", "boxcar"):
        key = "rectangular"
    if key not in WINDOW_NAMES:
        raise DspError(f"不支持的窗函数：{name!r}（可选 {', '.join(WINDOW_NAMES)}）")
    if n == 1:
        return [1.0]
    if key == "rectangular":
        return [1.0] * n
    m = n - 1
    w: List[float] = []
    for k in range(n):
        ang = TWO_PI * k / m
        if key == "hann":
            val = 0.5 - 0.5 * math.cos(ang)
        elif key == "hamming":
            val = 0.54 - 0.46 * math.cos(ang)
        elif key == "blackman":
            val = 0.42 - 0.5 * math.cos(ang) + 0.08 * math.cos(2.0 * ang)
        else:  # flat-top (HFT70, 同 SciPy flattop)
            a0, a1, a2, a3, a4 = _FLATTOP_A
            val = (
                a0
                - a1 * math.cos(ang)
                + a2 * math.cos(2.0 * ang)
                - a3 * math.cos(3.0 * ang)
                + a4 * math.cos(4.0 * ang)
            )
        w.append(val)
    return w


def window_metrics(w: Sequence[float]) -> Dict[str, float]:
    n = len(w)
    s1 = sum(w)
    s2 = sum(v * v for v in w)
    if n == 0 or s1 == 0:
        raise DspError("窗长度不足或窗系数全为零")
    return {
        "sum_window": s1,
        "coherent_gain": s1 / n,
        "enbw_bins": (n * s2) / (s1 * s1),
    }


# ---------------------------------------------------------------------------
# 幅度谱、峰值、单频幅度
# ---------------------------------------------------------------------------

def parabolic_peak_frequency(freqs: Sequence[float], amps: Sequence[float], idx: int) -> float:
    if idx <= 0 or idx >= len(amps) - 1:
        return freqs[idx]
    y0, y1, y2 = amps[idx - 1], amps[idx], amps[idx + 1]
    denom = y0 - 2.0 * y1 + y2
    if denom == 0:
        return freqs[idx]
    delta = 0.5 * (y0 - y2) / denom
    delta = max(-0.5, min(0.5, delta))
    df = freqs[1] - freqs[0] if len(freqs) > 1 else 0.0
    return freqs[idx] + delta * df


def pick_peaks(
    freqs: Sequence[float],
    amps: Sequence[float],
    limit: int = 5,
    min_freq_hz: float = 0.0,
    max_freq_hz: Optional[float] = None,
    exclude_bins: int = 0,
) -> List[Dict[str, float]]:
    if len(freqs) != len(amps):
        raise DspError("freqs 与 amps 长度不一致")
    if limit <= 0:
        return []
    if not amps:
        return []
    floor_vals = amps[exclude_bins:] if len(amps) > exclude_bins else list(amps)
    sorted_vals = sorted(floor_vals)
    floor = sorted_vals[len(sorted_vals) // 2] if len(sorted_vals) % 2 == 1 else (
        0.5 * (sorted_vals[len(sorted_vals) // 2 - 1] + sorted_vals[len(sorted_vals) // 2])
    )
    if floor <= 0:
        floor = 1e-15
    cands: List[Dict[str, float]] = []
    last = len(amps) - 1
    start = max(1, exclude_bins)
    for i in range(start, last):
        f = freqs[i]
        if max_freq_hz is not None and f > max_freq_hz:
            break
        if f < min_freq_hz:
            continue
        if amps[i] > amps[i - 1] and amps[i] >= amps[i + 1]:
            cands.append({
                "frequency_hz": parabolic_peak_frequency(freqs, amps, i),
                "amplitude": amps[i],
                "bin_index": i,
                "snr": amps[i] / floor,
            })
    cands.sort(key=lambda p: (-p["amplitude"], p["frequency_hz"]))
    out = cands[:limit]
    for rank, p in enumerate(out, start=1):
        p["rank"] = rank
    return out


def amplitude_spectrum(
    values: Sequence[float],
    fs: float,
    window: str = "hann",
    detrend_mode: str = "mean",
) -> Dict[str, object]:
    x = _validate_signal(values, min_len=4)
    fs = _validate_fs(fs)
    n = len(x)
    if detrend_mode == "none":
        xd = list(x)
    else:
        xd = detrend(x, detrend_mode)
    w = window_values(window, n)
    metrics = window_metrics(w)
    sum_w = metrics["sum_window"]
    spec = fft([complex(xd[i] * w[i], 0.0) for i in range(n)], inverse=False)
    half = n // 2
    freqs = [k * fs / n for k in range(half + 1)]
    amps = []
    for k in range(half + 1):
        mag = abs(spec[k]) / sum_w
        if k == 0 or (n % 2 == 0 and k == half):
            amps.append(mag)
        else:
            amps.append(2.0 * mag)
    return {
        "freqs": freqs,
        "amplitudes": amps,
        "fft_length": n,
        "bin_spacing_hz": fs / n,
        "frequency_resolution_hz": fs / n,
        "nyquist_hz": fs / 2.0,
        "window": window,
        "window_metrics": metrics,
        "detrend": detrend_mode,
    }


def tone_amplitude(
    values: Sequence[float],
    fs: float,
    freq_hz: float,
    window: str = "hann",
    apply_detrend: bool = True,
) -> float:
    """用加窗 DFT 在精确频率点估计正弦分量幅值（幅值归一化：2|X|/Σw）。"""
    x = _validate_signal(values, min_len=4)
    fs = _validate_fs(fs)
    if freq_hz < 0 or freq_hz > fs / 2.0 * (1.0 + 1e-12):
        raise DspError(f"频率 {freq_hz} Hz 超出 [0, fs/2={fs / 2.0}] 范围")
    if apply_detrend:
        xd = remove_linear_trend(x) if len(x) >= 2 else list(x)
    else:
        xd = list(x)
    n = len(xd)
    w = window_values(window, n)
    sum_w = sum(w)
    omega = TWO_PI * freq_hz / fs
    step = complex(math.cos(omega), -math.sin(omega))
    z = 1.0 + 0.0j
    acc = 0.0 + 0.0j
    for i in range(n):
        acc += (xd[i] * w[i]) * z
        z *= step
    mag = abs(acc) / sum_w
    if freq_hz <= 1e-12 or abs(freq_hz - fs / 2.0) <= 1e-12:
        return mag
    return 2.0 * mag


# ---------------------------------------------------------------------------
# Hilbert 包络
# ---------------------------------------------------------------------------

def hilbert_envelope(
    values: Sequence[float],
    fs: float,
    band_hz: Optional[Tuple[float, float]] = None,
) -> List[float]:
    """FFT 法解析信号求包络（|x_a[n]|），可选频带 [low, high]（Hz）带通。"""
    x = _validate_signal(values, min_len=4)
    fs = _validate_fs(fs)
    if band_hz is not None:
        low, high = band_hz
        if low < 0 or high <= low or high > fs / 2.0:
            raise DspError(f"频带参数必须满足 0 <= low < high <= fs/2={fs / 2.0}，当前为 {band_hz!r}")
    n = len(x)
    spec = fft([complex(v, 0.0) for v in x], inverse=False)
    analytic = [0j] * n
    half = n // 2
    for k in range(n):
        if k == 0:
            f_signed = 0.0
            z = spec[k]
        elif k <= half:
            f_signed = k * fs / n
            is_nyquist = (n % 2 == 0 and k == half)
            z = spec[k] if is_nyquist else 2.0 * spec[k]
        else:
            f_signed = -(n - k) * fs / n
            z = 0j
        if band_hz is not None and not (band_hz[0] <= abs(f_signed) <= band_hz[1]):
            z = 0j
        analytic[k] = z
    analytic_t = fft(analytic, inverse=True)
    return [abs(analytic_t[i]) for i in range(n)]


# ---------------------------------------------------------------------------
# 滤波器
# ---------------------------------------------------------------------------

def moving_average(values: Sequence[float], window: int) -> List[float]:
    """居中移动平均，边界用最近样本钳位；偶数窗左右不对称（延迟 0.5 样本）。"""
    x = _validate_signal(values, min_len=1)
    if not isinstance(window, int) or isinstance(window, bool) or window < 1:
        raise DspError(f"移动平均窗口必须为 >=1 的整数，当前为 {window!r}")
    n = len(x)
    left = (window - 1) // 2
    right = window - 1 - left
    prefix = [0.0] * (n + 1)
    for i, v in enumerate(x):
        prefix[i + 1] = prefix[i] + v
    out: List[float] = []
    for i in range(n):
        lo = max(0, i - left)
        hi = min(n - 1, i + right)
        out.append((prefix[hi + 1] - prefix[lo]) / (hi - lo + 1))
    return out


def median_filter(values: Sequence[float], window: int) -> List[float]:
    """居中中值滤波，边界钳位；窗口必须为 >=3 的奇数。"""
    x = _validate_signal(values, min_len=1)
    if not isinstance(window, int) or isinstance(window, bool) or window < 3 or window % 2 == 0:
        raise DspError(f"中值滤波窗口必须为 >=3 的奇数，当前为 {window!r}")
    n = len(x)
    half = window // 2
    out: List[float] = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n - 1, i + half)
        win = sorted(x[lo:hi + 1])
        m = len(win)
        if m % 2 == 1:
            out.append(win[m // 2])
        else:
            out.append(0.5 * (win[m // 2 - 1] + win[m // 2]))
    return out


def lowpass_first_order(values: Sequence[float], fs: float, cutoff_hz: float) -> Tuple[List[float], Dict[str, float]]:
    """一阶低通（阶跃不变离散化）：y[n] = y[n-1] + alpha*(x[n]-y[n-1])，alpha = 1-exp(-2πfc/fs)。"""
    x = _validate_signal(values, min_len=2)
    fs = _validate_fs(fs)
    if not (0 < cutoff_hz < fs / 2.0):
        raise DspError(f"截止频率必须满足 0 < cutoff < fs/2={fs / 2.0}，当前为 {cutoff_hz!r} Hz")
    alpha = 1.0 - math.exp(-TWO_PI * cutoff_hz / fs)
    y = [0.0] * len(x)
    y[0] = x[0]
    for i in range(1, len(x)):
        y[i] = y[i - 1] + alpha * (x[i] - y[i - 1])
    return y, {"alpha": alpha, "cutoff_hz": float(cutoff_hz), "fs": fs}


def butterworth2_lowpass_coeffs(fs: float, cutoff_hz: float) -> Dict[str, float]:
    """二阶 Butterworth 低通 biquad（双线性变换 / RBJ 公式，Q=1/√2）。"""
    fs = _validate_fs(fs)
    if not (0 < cutoff_hz < fs / 2.0):
        raise DspError(f"截止频率必须满足 0 < cutoff < fs/2={fs / 2.0}，当前为 {cutoff_hz!r} Hz")
    w0 = TWO_PI * cutoff_hz / fs
    cos_w0 = math.cos(w0)
    q = 1.0 / math.sqrt(2.0)
    alpha = math.sin(w0) / (2.0 * q)
    b0 = (1.0 - cos_w0) / 2.0
    b1 = 1.0 - cos_w0
    b2 = (1.0 - cos_w0) / 2.0
    a0 = 1.0 + alpha
    a1 = -2.0 * cos_w0
    a2 = 1.0 - alpha
    return {
        "b0": b0 / a0,
        "b1": b1 / a0,
        "b2": b2 / a0,
        "a1": a1 / a0,
        "a2": a2 / a0,
    }


def apply_biquad(values: Sequence[float], coeffs: Dict[str, float]) -> List[float]:
    """Direct Form II Transposed，初始状态为 0（起始存在瞬态）。"""
    x = _validate_signal(values, min_len=2)
    b0 = coeffs["b0"]
    b1 = coeffs["b1"]
    b2 = coeffs["b2"]
    a1 = coeffs["a1"]
    a2 = coeffs["a2"]
    z1 = 0.0
    z2 = 0.0
    out: List[float] = []
    for v in x:
        y = b0 * v + z1
        z1 = b1 * v - a1 * y + z2
        z2 = b2 * v - a2 * y
        out.append(y)
    return out


def butterworth2_lowpass(values: Sequence[float], fs: float, cutoff_hz: float) -> Tuple[List[float], Dict[str, float]]:
    coeffs = butterworth2_lowpass_coeffs(fs, cutoff_hz)
    return apply_biquad(values, coeffs), coeffs


def frequency_response_biquad(coeffs: Dict[str, float], fs: float, freq_hz: float) -> float:
    """biquad 幅频响应 |H(e^{jω})|（供文档/自检用）。"""
    w = TWO_PI * freq_hz / fs
    num = complex(coeffs["b0"], 0.0) + complex(coeffs["b1"], 0.0) * complex(math.cos(-w), math.sin(-w)) + complex(coeffs["b2"], 0.0) * complex(math.cos(-2 * w), math.sin(-2 * w))
    den = 1.0 + complex(coeffs["a1"], 0.0) * complex(math.cos(-w), math.sin(-w)) + complex(coeffs["a2"], 0.0) * complex(math.cos(-2 * w), math.sin(-2 * w))
    return abs(num / den)


# ---------------------------------------------------------------------------
# 阶次跟踪
# ---------------------------------------------------------------------------

def revolution_phase(times: Sequence[float], rpm_values: Sequence[float]) -> List[float]:
    """由转速 rpm(t) 积分得到转数相位（单位：转），梯形积分。"""
    if len(times) != len(rpm_values):
        raise DspError("时间序列与转速序列长度不一致")
    if len(times) < 2:
        raise DspError("阶次分析至少需要 2 个采样点")
    for i, (t, r) in enumerate(zip(times, rpm_values)):
        if not math.isfinite(r) or r <= 0:
            raise DspError(f"第 {i} 个转速必须为正有限数值，当前为 {r!r} rpm")
    theta = [0.0]
    for i in range(1, len(times)):
        dt = times[i] - times[i - 1]
        if dt <= 0:
            raise DspError(f"时间列在第 {i + 1} 行未严格递增")
        f_prev = rpm_values[i - 1] / 60.0
        f_cur = rpm_values[i] / 60.0
        theta.append(theta[-1] + 0.5 * (f_prev + f_cur) * dt)
    return theta


def resample_uniform_phase(
    theta: Sequence[float],
    values: Sequence[float],
    samples_per_rev: int,
) -> Tuple[List[float], float, float]:
    """按等转数间隔（每转 samples_per_rev 点）线性重采样。

    返回 (重采样序列, 覆盖总转数, 每转样本数)。
    """
    if len(theta) != len(values):
        raise DspError("相位与信号长度不一致")
    if samples_per_rev < 4 or samples_per_rev > 4096:
        raise DspError(f"samples-per-rev 必须在 4..4096 之间，当前为 {samples_per_rev!r}")
    total_revs = theta[-1]
    if total_revs <= 0:
        raise DspError("总转数为 0，无法进行阶次分析")
    n_out = int(math.floor(total_revs * samples_per_rev + 1e-9)) + 1
    if n_out < 8:
        raise DspError(f"总转数过少（{total_revs:.4f} 转），重采样后仅 {n_out} 点，至少需要 8 点；请增加采样时长或转速")
    out: List[float] = []
    j_ptr = 0
    n_in = len(theta)
    for j in range(n_out):
        target = j / samples_per_rev
        while j_ptr < n_in - 2 and theta[j_ptr + 1] < target:
            j_ptr += 1
        t0 = theta[j_ptr]
        t1 = theta[j_ptr + 1]
        if t1 <= t0:
            out.append(values[j_ptr])
            continue
        frac = (target - t0) / (t1 - t0)
        frac = 0.0 if frac < 0.0 else (1.0 if frac > 1.0 else frac)
        out.append(values[j_ptr] + frac * (values[j_ptr + 1] - values[j_ptr]))
    covered_revs = (n_out - 1) / samples_per_rev
    return out, covered_revs, float(samples_per_rev)


def order_amplitude(
    resampled: Sequence[float],
    samples_per_rev: float,
    order: float,
    window: str = "hann",
    apply_detrend: bool = True,
) -> float:
    """在重采样序列上按给定轴次（cycles/rev）用加窗 DFT 估计幅值。"""
    n = len(resampled)
    if n < 4:
        raise DspError("阶次幅度估计至少需要 4 个重采样点")
    xd = remove_linear_trend(resampled) if (apply_detrend and n >= 2) else list(resampled)
    w = window_values(window, n)
    sum_w = sum(w)
    omega = TWO_PI * order / samples_per_rev
    step = complex(math.cos(omega), -math.sin(omega))
    z = 1.0 + 0.0j
    acc = 0.0 + 0.0j
    for i in range(n):
        acc += (xd[i] * w[i]) * z
        z *= step
    return 2.0 * abs(acc) / sum_w


def order_spectrum(
    resampled: Sequence[float],
    samples_per_rev: float,
    covered_revs: float,
    window: str = "hann",
) -> Dict[str, object]:
    """重采样序列的阶次谱：阶次轴 orders[k] = k / covered_revs（cycles/rev）。"""
    n = len(resampled)
    if n < 4:
        raise DspError("阶次谱至少需要 4 个重采样点")
    xd = remove_linear_trend(resampled)
    w = window_values(window, n)
    sum_w = sum(w)
    spec = fft([complex(xd[i] * w[i], 0.0) for i in range(n)], inverse=False)
    half = n // 2
    orders = [k * samples_per_rev / n for k in range(half + 1)]
    amps = []
    for k in range(half + 1):
        mag = abs(spec[k]) / sum_w
        if k == 0 or (n % 2 == 0 and k == half):
            amps.append(mag)
        else:
            amps.append(2.0 * mag)
    return {
        "orders": orders,
        "amplitudes": amps,
        "resolution_orders": 1.0 / covered_revs if covered_revs > 0 else None,
        "fft_length": n,
        "window": window,
    }


# ---------------------------------------------------------------------------
# 滑动 RMS 与电压质量事件
# ---------------------------------------------------------------------------

def sliding_rms(values: Sequence[float], window_samples: int) -> List[float]:
    x = _validate_signal(values, min_len=1)
    if not isinstance(window_samples, int) or isinstance(window_samples, bool) or window_samples < 1:
        raise DspError(f"RMS 窗口样本数必须为正整数，当前为 {window_samples!r}")
    n = len(x)
    prefix = [0.0] * (n + 1)
    for i, v in enumerate(x):
        prefix[i + 1] = prefix[i] + v * v
    half = window_samples // 2
    w = min(window_samples, n)
    out: List[float] = []
    for i in range(n):
        # 窗口始终取满 w 个样本；靠近两端时锚定在边界（不满窗会高估正弦 RMS）
        lo = i - half
        lo = max(0, min(lo, n - w))
        hi = lo + w
        out.append(math.sqrt((prefix[hi] - prefix[lo]) / w))
    return out


def detect_voltage_events(
    rms_values: Sequence[float],
    times: Sequence[float],
    reference_rms: float,
    sag_depth: float = 0.10,
    swell_rise: float = 0.10,
    interruption_level: float = 0.10,
    hysteresis: float = 0.02,
    min_duration_ms: float = 0.0,
) -> Dict[str, object]:
    """阈值 + 回差状态机检测暂降/暂升/中断。

    口径（相对参考 RMS 的标幺值）：
    - 暂降：rms < (1 - sag_depth) * ref 进入，回升到 (1 - sag_depth + hysteresis) * ref 退出；
    - 暂升：rms > (1 + swell_rise) * ref 进入，回落到 (1 + swell_rise - hysteresis) * ref 退出；
    - 中断：暂降事件内最小 RMS < interruption_level * ref 时归类为 interruption。
    """
    if len(rms_values) != len(times):
        raise DspError("RMS 序列与时间序列长度不一致")
    if not rms_values:
        raise DspError("RMS 序列为空")
    if not math.isfinite(reference_rms) or reference_rms <= 0:
        raise DspError(f"参考 RMS 必须为正有限数值，当前为 {reference_rms!r}")
    if not (0 < sag_depth < 1):
        raise DspError(f"sag-depth 必须在 (0, 1) 之间，当前为 {sag_depth!r}")
    if not (0 < swell_rise):
        raise DspError(f"swell-rise 必须 > 0，当前为 {swell_rise!r}")
    if not (0 < interruption_level < 1 - sag_depth):
        raise DspError(
            f"interruption-level 必须在 (0, 1 - sag_depth={1 - sag_depth:.3f}) 之间，当前为 {interruption_level!r}"
        )
    if not (0 <= hysteresis < min(sag_depth, swell_rise)):
        raise DspError(
            f"hysteresis 必须满足 0 <= hysteresis < min(sag-depth, swell-rise)={min(sag_depth, swell_rise):.3f}，当前为 {hysteresis!r}"
        )
    if min_duration_ms < 0:
        raise DspError("min-duration-ms 不能为负")

    sag_enter = (1.0 - sag_depth) * reference_rms
    sag_exit = (1.0 - sag_depth + hysteresis) * reference_rms
    swell_enter = (1.0 + swell_rise) * reference_rms
    swell_exit = (1.0 + swell_rise - hysteresis) * reference_rms
    interrupt_thr = interruption_level * reference_rms

    events: List[Dict[str, object]] = []
    state = "normal"
    start_idx: Optional[int] = None

    def close_event(kind: str, i0: int, i1: int) -> None:
        seg = rms_values[i0:i1 + 1]
        min_v = min(seg)
        max_v = max(seg)
        mean_v = sum(seg) / len(seg)
        t0 = times[i0]
        t1 = times[i1]
        dur_ms = (t1 - t0) * 1000.0
        if dur_ms < min_duration_ms:
            return
        if kind == "sag":
            ev_type = "interruption" if min_v < interrupt_thr else "sag"
            residual = min_v / reference_rms
            ev = {
                "type": ev_type,
                "start_time_s": t0,
                "end_time_s": t1,
                "duration_ms": dur_ms,
                "min_rms": min_v,
                "max_rms": max_v,
                "mean_rms": mean_v,
                "residual_pu": residual,
                "depth_percent": (1.0 - residual) * 100.0,
            }
        else:
            rise = max_v / reference_rms
            ev = {
                "type": "swell",
                "start_time_s": t0,
                "end_time_s": t1,
                "duration_ms": dur_ms,
                "min_rms": min_v,
                "max_rms": max_v,
                "mean_rms": mean_v,
                "residual_pu": rise,
                "rise_percent": (rise - 1.0) * 100.0,
            }
        events.append(ev)

    for i, r in enumerate(rms_values):
        # 最多两轮：退出旧事件后允许同一样本立即进入另一类事件
        for _ in range(2):
            if state == "normal":
                if r < sag_enter:
                    state = "sag"
                    start_idx = i
                elif r > swell_enter:
                    state = "swell"
                    start_idx = i
                break
            if state == "sag":
                if r >= sag_exit:
                    close_event("sag", start_idx, i - 1)  # type: ignore[arg-type]
                    state = "normal"
                    start_idx = None
                    continue
                break
            if r <= swell_exit:
                close_event("swell", start_idx, i - 1)  # type: ignore[arg-type]
                state = "normal"
                start_idx = None
                continue
            break
    if state in ("sag", "swell") and start_idx is not None:
        close_event(state, start_idx, len(rms_values) - 1)

    counts = {"sag": 0, "swell": 0, "interruption": 0}
    for ev in events:
        counts[ev["type"]] = counts.get(ev["type"], 0) + 1
    return {
        "events": events,
        "event_counts": counts,
        "thresholds": {
            "sag_enter_pu": 1.0 - sag_depth,
            "sag_exit_pu": 1.0 - sag_depth + hysteresis,
            "swell_enter_pu": 1.0 + swell_rise,
            "swell_exit_pu": 1.0 + swell_rise - hysteresis,
            "interruption_pu": interruption_level,
            "hysteresis_pu": hysteresis,
            "sag_enter_abs": sag_enter,
            "sag_exit_abs": sag_exit,
            "swell_enter_abs": swell_enter,
            "swell_exit_abs": swell_exit,
            "interruption_abs": interrupt_thr,
        },
    }
