#!/usr/bin/env python3
"""signal-analysis-kit 统一命令行入口（纯 Python 标准库）。

子命令：
  filter         常用滤波与效果指标（移动平均/中值/一阶低通/二阶 Butterworth）
  window         窗函数与幅度谱（Hann/Hamming/Blackman/Flat-top）
  fft-harmonics  FFT 幅度谱与谐波/THD 分析
  envelope       Hilbert 包络谱
  order          给定转速（固定/线性斜坡/转速表）的阶次分析
  quality        电压暂降/暂升/中断检测（阈值与回差可配）

所有子命令输出包含：输入参数回显 inputs、单位 units、结果 results、
假设 assumptions 与局限声明 limitations。失败返回非 0 并以中文报错。
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import dsp_kit as dk  # noqa: E402
from dsp_kit import DspError  # noqa: E402

TOOL_NAME = "signal-analysis-kit"
VERSION = "1.0.0"

TIME_ALIASES = {"time", "t", "timestamp", "sec", "seconds", "时间", "时刻"}
SIGNAL_ALIASES = {"signal", "value", "x", "amplitude", "信号", "幅值", "数值"}
CHANNEL_ALIASES = {"channel", "ch", "chan", "通道"}
RPM_ALIASES = {"rpm", "speed", "转速", "rotational_speed"}

UNIFORM_ERROR_TOL = 0.05
UNIFORM_WARN_TOL = 0.01


class SignalKitError(Exception):
    def __init__(self, message: str, code: int = 2) -> None:
        super().__init__(message)
        self.message = message
        self.code = code


class ChineseArgumentParser(argparse.ArgumentParser):
    def error(self, message: str) -> None:  # type: ignore[override]
        raise SignalKitError(f"参数错误：{message}", code=2)


# ---------------------------------------------------------------------------
# CSV 读取
# ---------------------------------------------------------------------------

def _decode_text(path: Path) -> Tuple[str, Optional[str]]:
    raw = path.read_bytes()
    try:
        return raw.decode("utf-8-sig"), None
    except UnicodeDecodeError:
        pass
    try:
        return raw.decode("gb18030"), "输入文件不是 UTF-8 编码，已按 GB18030/GBK 解码"
    except UnicodeDecodeError as exc:
        raise SignalKitError(f"无法解码输入文件（既非 UTF-8 也非 GB18030）：{path.name}") from exc


def _parse_number(cell: Optional[str], role: str, row_no: int, col_name: str) -> float:
    s = (cell or "").strip()
    if s == "":
        raise SignalKitError(f"第 {row_no} 行 {role}列（{col_name}）为空，无法解析为数值")
    try:
        v = float(s)
    except ValueError as exc:
        raise SignalKitError(f"第 {row_no} 行 {role}列（{col_name}）不是数值：{s!r}") from exc
    if not math.isfinite(v):
        raise SignalKitError(f"第 {row_no} 行 {role}列（{col_name}）不是有限数值：{s!r}")
    return v


def _find_column(
    headers: Sequence[str],
    explicit: Optional[str],
    aliases: set,
    role: str,
) -> Optional[int]:
    norm = [h.strip() for h in headers]
    if explicit is not None and str(explicit).strip() != "":
        target = str(explicit).strip()
        for i, h in enumerate(norm):
            if h == target or h.lower() == target.lower():
                return i
        raise SignalKitError(f"找不到指定的{role}列：{target!r}（可用列：{', '.join(norm) or '无'}）")
    for i, h in enumerate(norm):
        if h.lower() in aliases or h in aliases:
            return i
    return None


def _infer_sampling(
    times: Sequence[float],
    fs_arg: Optional[float],
    warnings: List[str],
    channel_name: str,
) -> Tuple[float, Optional[float]]:
    n = len(times)
    if n < 2:
        raise SignalKitError(f"通道 {channel_name}：时间列至少需要 2 个采样点")
    dts: List[float] = []
    for i in range(1, n):
        dt = times[i] - times[i - 1]
        if dt <= 0:
            raise SignalKitError(
                f"通道 {channel_name}：时间列必须严格递增（第 {i + 1} 个时间点 {times[i]:.9g} <= 前一点 {times[i - 1]:.9g}）"
            )
        dts.append(dt)
    srt = sorted(dts)
    m = len(srt)
    dt_med = srt[m // 2] if m % 2 == 1 else 0.5 * (srt[m // 2 - 1] + srt[m // 2])
    max_dev = max(abs(dt - dt_med) for dt in dts) / dt_med
    if max_dev > UNIFORM_ERROR_TOL:
        raise SignalKitError(
            f"通道 {channel_name}：时间列近似非均匀采样（最大间隔偏差 {max_dev * 100:.2f}% > 5%），请先重采样或检查时间列"
        )
    if max_dev > UNIFORM_WARN_TOL:
        warnings.append(
            f"通道 {channel_name}：时间列最大间隔偏差 {max_dev * 100:.2f}%（>1%），按近似均匀采样处理"
        )
    fs_inferred = 1.0 / dt_med
    if fs_arg is not None:
        if fs_arg <= 0 or not math.isfinite(fs_arg):
            raise SignalKitError(f"--fs 必须为正有限数值，当前为 {fs_arg!r}")
        rel = abs(fs_arg - fs_inferred) / fs_inferred
        if rel > UNIFORM_ERROR_TOL:
            raise SignalKitError(
                f"通道 {channel_name}：传入的 --fs={fs_arg:g} Hz 与时间列推断采样率 {fs_inferred:.6g} Hz 偏差 {rel * 100:.2f}%（>5%）"
            )
        return float(fs_arg), fs_inferred
    return fs_inferred, fs_inferred


def load_csv_dataset(args: argparse.Namespace) -> Dict[str, Any]:
    """读取宽表/长表 CSV，返回 {channels:[{name,samples,time,fs}], format, fs, time:[...] 或 None}。"""
    raw_path = getattr(args, "input", None)
    if not raw_path or not str(raw_path).strip():
        raise SignalKitError("缺少输入文件：请用 --input 指定 CSV 文件路径")
    path = Path(raw_path)
    if not path.exists():
        raise SignalKitError(f"输入文件不存在：{raw_path}")
    if not path.is_file():
        raise SignalKitError(f"输入路径不是文件：{raw_path}")

    warnings: List[str] = []
    text, decode_warn = _decode_text(path)
    if decode_warn:
        warnings.append(decode_warn)

    reader = csv.reader(text.splitlines())
    rows: List[List[str]] = []
    for row in reader:
        if row is None:
            continue
        if all((c or "").strip() == "" for c in row):
            continue
        rows.append(row)
    if not rows:
        raise SignalKitError("CSV 文件为空（没有表头）")
    if len(rows) < 2:
        raise SignalKitError("CSV 只有表头，没有数据行")

    headers = [h.strip() for h in rows[0]]
    data_rows = rows[1:]
    ncols = len(headers)
    for idx, row in enumerate(data_rows, start=2):
        extra = row[ncols:]
        if any((c or "").strip() != "" for c in extra):
            raise SignalKitError(f"第 {idx} 行的列数多于表头（表头 {ncols} 列）")

    time_col = _find_column(headers, getattr(args, "time_col", None), TIME_ALIASES, "时间")
    channel_col = _find_column(headers, getattr(args, "channel_col", None), CHANNEL_ALIASES, "通道")
    signal_col = _find_column(headers, getattr(args, "signal_col", None), SIGNAL_ALIASES, "信号")
    requested_channel = getattr(args, "channel", None)
    fs_arg = getattr(args, "fs", None)
    if fs_arg is not None and (not math.isfinite(fs_arg) or fs_arg <= 0):
        raise SignalKitError(f"--fs 必须为正有限数值，当前为 {fs_arg!r}")

    if len(set(headers)) != len(headers) and any(h for h in headers):
        dup = sorted({h for h in headers if h and headers.count(h) > 1})
        if dup:
            raise SignalKitError(f"CSV 表头存在重复列名：{', '.join(dup)}；请先重命名列")

    channels_out: List[Dict[str, Any]] = []
    fmt = "long" if channel_col is not None else "wide"
    shared_time: Optional[List[float]] = None
    shared_fs: Optional[float] = None

    if fmt == "long":
        if signal_col is None:
            candidates = [i for i in range(ncols) if i not in (time_col, channel_col)]
            if len(candidates) == 1:
                signal_col = candidates[0]
            else:
                raise SignalKitError("长表缺少信号列：请提供 signal 列或用 --signal-col 指定")
        groups: Dict[str, Dict[str, Any]] = {}
        order_names: List[str] = []
        for idx, row in enumerate(data_rows, start=2):
            cell = row[channel_col] if channel_col < len(row) else ""
            ch_name = (cell or "").strip()
            if ch_name == "":
                raise SignalKitError(f"第 {idx} 行通道名为空")
            if ch_name not in groups:
                groups[ch_name] = {"time": [], "samples": [], "rows": []}
                order_names.append(ch_name)
            g = groups[ch_name]
            sig_cell = row[signal_col] if signal_col < len(row) else ""
            g["samples"].append(_parse_number(sig_cell, "信号", idx, headers[signal_col]))
            if time_col is not None:
                t_cell = row[time_col] if time_col < len(row) else ""
                g["time"].append(_parse_number(t_cell, "时间", idx, headers[time_col]))
            g["rows"].append(idx)
        if requested_channel not in (None, ""):
            if requested_channel not in groups:
                raise SignalKitError(
                    f"找不到指定通道 {requested_channel!r}（可用通道：{', '.join(order_names)}）"
                )
            order_names = [requested_channel]
        for name in order_names:
            g = groups[name]
            samples = g["samples"]
            if time_col is not None:
                fs_ch, fs_inf = _infer_sampling(g["time"], fs_arg, warnings, name)
                times = list(g["time"])
            else:
                if fs_arg is None:
                    raise SignalKitError("CSV 缺少时间列时必须提供 --fs（采样率 Hz）")
                fs_ch = float(fs_arg)
                fs_inf = None
                times = [i / fs_ch for i in range(len(samples))]
            channels_out.append({
                "name": name,
                "samples": samples,
                "time": times,
                "fs": fs_ch,
                "fs_inferred_hz": fs_inf,
                "n_samples": len(samples),
            })
        if time_col is not None:
            shared_time = list(channels_out[0]["time"]) if len(channels_out) == 1 else None
            shared_fs = channels_out[0]["fs"] if len(channels_out) == 1 else None
    else:
        if signal_col is not None:
            if requested_channel not in (None, "") and requested_channel != headers[signal_col]:
                raise SignalKitError(
                    f"同时指定 --signal-col={headers[signal_col]!r} 与 --channel={requested_channel!r} 且不一致"
                )
            selected_cols = [signal_col]
        else:
            selected_cols = [i for i in range(ncols) if i != time_col and headers[i] != ""]
            if not selected_cols:
                raise SignalKitError("CSV 中没有可用的信号列")
            if requested_channel not in (None, ""):
                matched = [i for i in selected_cols if headers[i] == requested_channel]
                if not matched:
                    avail = ", ".join(headers[i] for i in selected_cols)
                    raise SignalKitError(f"找不到指定通道 {requested_channel!r}（可用通道：{avail}）")
                selected_cols = matched
        times_wide: Optional[List[float]] = None
        if time_col is not None:
            times_wide = [
                _parse_number(row[time_col] if time_col < len(row) else "", "时间", idx, headers[time_col])
                for idx, row in enumerate(data_rows, start=2)
            ]
        for col in selected_cols:
            name = headers[col] or f"col{col + 1}"
            samples = [
                _parse_number(row[col] if col < len(row) else "", "信号", idx, name)
                for idx, row in enumerate(data_rows, start=2)
            ]
            if times_wide is not None:
                fs_ch, fs_inf = _infer_sampling(times_wide, fs_arg, warnings, name)
                times = list(times_wide)
            else:
                if fs_arg is None:
                    raise SignalKitError("CSV 缺少时间列时必须提供 --fs（采样率 Hz）")
                fs_ch = float(fs_arg)
                fs_inf = None
                times = [i / fs_ch for i in range(len(samples))]
            channels_out.append({
                "name": name,
                "samples": samples,
                "time": times,
                "fs": fs_ch,
                "fs_inferred_hz": fs_inf,
                "n_samples": len(samples),
            })
        if times_wide is not None:
            shared_time = times_wide
            shared_fs = channels_out[0]["fs"]

    return {
        "format": fmt,
        "channels": channels_out,
        "time": shared_time,
        "fs": shared_fs,
        "time_col": headers[time_col] if time_col is not None else None,
        "signal_col": headers[signal_col] if signal_col is not None else None,
        "channel_col": headers[channel_col] if channel_col is not None else None,
        "n_rows": len(data_rows),
        "warnings": warnings,
    }


def _require_min_samples(ch: Dict[str, Any], min_len: int, cmd: str) -> None:
    if ch["n_samples"] < min_len:
        raise SignalKitError(
            f"子命令 {cmd} 对通道 {ch['name']} 至少需要 {min_len} 个采样点，当前只有 {ch['n_samples']} 个"
        )


# ---------------------------------------------------------------------------
# 通用输出结构
# ---------------------------------------------------------------------------

COMMON_LIMITATIONS = [
    "本工具为离线数值分析辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告或设备放行结论。",
    "结果正确性依赖输入数据的采样率、量程、抗混叠滤波与传感器精度；未提供的信息不做假设推断。",
]


def _make_result(
    cmd: str,
    inputs: Dict[str, Any],
    units: Dict[str, str],
    results: Dict[str, Any],
    warnings: Sequence[str],
    assumptions: Sequence[str],
    limitations: Sequence[str],
) -> Dict[str, Any]:
    return {
        "status": "ok",
        "tool": TOOL_NAME,
        "version": VERSION,
        "subcommand": cmd,
        "inputs": inputs,
        "units": units,
        "results": results,
        "warnings": list(warnings),
        "assumptions": list(assumptions),
        "limitations": list(limitations) + COMMON_LIMITATIONS,
    }


def _base_inputs(args: argparse.Namespace, ds: Dict[str, Any]) -> Dict[str, Any]:
    channels = ds["channels"]
    return {
        "input_file": str(getattr(args, "input", "")),
        "csv_format": ds["format"],
        "n_rows": ds["n_rows"],
        "channels": [c["name"] for c in channels],
        "fs_hz": channels[0]["fs"],
        "fs_inferred_hz": channels[0]["fs_inferred_hz"],
        "n_samples_per_channel": {c["name"]: c["n_samples"] for c in channels},
        "time_col": ds["time_col"],
        "signal_col": ds["signal_col"],
        "channel_col": ds["channel_col"],
        "amplitude_unit": getattr(args, "unit", None) or "input_unit",
    }


def _sig_stats(x: Sequence[float]) -> Dict[str, float]:
    e = dk.energy(x)
    n = len(x) if x else 1
    return {
        "rms": dk.rms(x),
        "peak": dk.peak(x),
        "peak_to_peak": dk.peak_to_peak(x),
        "mean": dk.mean(x),
        "energy": e,
        "mean_power": e / n,
    }


def _amp_unit(args: argparse.Namespace) -> str:
    return getattr(args, "unit", None) or "input_unit"


# ---------------------------------------------------------------------------
# 子命令：filter
# ---------------------------------------------------------------------------

def cmd_filter(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    method = args.method
    window = args.window
    cutoff = args.cutoff_hz
    params: Dict[str, Any] = {"method": method}
    if method == "moving-average":
        if window < 1:
            raise SignalKitError(f"移动平均 --window 必须 >= 1，当前为 {window}")
        params["window"] = window
    elif method == "median":
        if window < 3 or window % 2 == 0:
            raise SignalKitError(f"中值滤波 --window 必须为 >= 3 的奇数，当前为 {window}")
        params["window"] = window
    elif method in ("lowpass1", "butterworth2"):
        if cutoff is None:
            raise SignalKitError(f"--method {method} 需要 --cutoff-hz 截止频率")
        if not (math.isfinite(cutoff) and cutoff > 0):
            raise SignalKitError(f"--cutoff-hz 必须为正有限数值，当前为 {cutoff!r}")
        params["cutoff_hz"] = cutoff
    else:
        raise SignalKitError(f"不支持的滤波方法：{method!r}")

    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 2, "filter")
        fs = ch["fs"]
        x = ch["samples"]
        if method == "moving-average":
            y = dk.moving_average(x, window)
            params_ch = {"window": window}
        elif method == "median":
            y = dk.median_filter(x, window)
            params_ch = {"window": window}
        elif method == "lowpass1":
            y, extra = dk.lowpass_first_order(x, fs, cutoff)
            params_ch = {"cutoff_hz": cutoff, "alpha": extra["alpha"], "design": "step-invariant: alpha = 1 - exp(-2*pi*fc/fs)"}
        else:
            y, coeffs = dk.butterworth2_lowpass(x, fs, cutoff)
            params_ch = {"cutoff_hz": cutoff, "design": "bilinear RBJ biquad, Q = 1/sqrt(2)", "coefficients": coeffs}
        before = _sig_stats(x)
        after = _sig_stats(y)
        removed_rms = dk.rms([a - b for a, b in zip(x, y)])
        ratio = (before["energy"] - after["energy"]) / before["energy"] if before["energy"] > 0 else None
        rms_db = (
            20.0 * math.log10(after["rms"] / before["rms"])
            if before["rms"] > 0 and after["rms"] > 0
            else None
        )
        channel_results.append({
            "channel": ch["name"],
            "params": params_ch,
            "before": before,
            "after": after,
            "noise_estimate_rms": removed_rms,
            "energy_removed_ratio": ratio,
            "rms_change_db": rms_db,
            "attenuation_db": (-rms_db if rms_db is not None else None),
        })
        if method in ("lowpass1", "butterworth2") and cutoff >= fs / 4.0:
            warnings.append(
                f"通道 {ch['name']}：截止频率 {cutoff} Hz 相对采样率 {fs:g} Hz 偏高（>= fs/4），离散化近似误差与混叠影响增大"
            )

    inputs = _base_inputs(args, ds)
    inputs.update(params)
    unit = _amp_unit(args)
    units = {
        "amplitude": unit,
        "rms": unit,
        "peak": unit,
        "energy": f"{unit}^2 (平方和，非物理焦耳)",
        "noise_estimate_rms": unit,
        "cutoff_hz": "Hz",
        "rms_change_db": "dB",
    }
    assumptions = [
        "采样近似均匀；滤波对整段记录逐点处理。",
        "移动平均与中值滤波采用居中窗口并在边界用最近样本钳位；偶数窗口移动平均存在 0.5 样本相位不对称。",
        "一阶低通采用阶跃不变离散化 alpha = 1 - exp(-2*pi*fc/fs)，二阶 Butterworth 采用双线性变换（Q=1/sqrt(2)），初始状态为 0，起始存在瞬态。",
        "noise_estimate_rms 定义为被去除分量 (x - y) 的 RMS；energy 为采样值平方和（单位^2），非物理能量。",
    ]
    limitations = [
        "未做零相位滤波，群延迟/相位特性需自行评估；因果滤波的起始瞬态可能影响短记录指标。",
        "滤波器系数按给定 fs 计算；fs 错误会直接改变截止频率对应关系。",
    ]
    return _make_result("filter", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# 子命令：window
# ---------------------------------------------------------------------------

def cmd_window(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    window_type = args.window_type
    top_k = args.top_k
    if top_k < 1:
        raise SignalKitError(f"--top-k 必须 >= 1，当前为 {top_k}")
    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 8, "window")
        spec = dk.amplitude_spectrum(ch["samples"], ch["fs"], window=window_type, detrend_mode="mean")
        peaks = dk.pick_peaks(spec["freqs"], spec["amplitudes"], limit=top_k, exclude_bins=1)
        we = spec["window_metrics"]
        item: Dict[str, Any] = {
            "channel": ch["name"],
            "n_samples": len(ch["samples"]),
            "window": window_type,
            "window_metrics": {
                "sum_window": we["sum_window"],
                "coherent_gain": we["coherent_gain"],
                "enbw_bins": we["enbw_bins"],
                "enbw_hz": we["enbw_bins"] * spec["bin_spacing_hz"],
            },
            "frequency_resolution_hz": spec["frequency_resolution_hz"],
            "nyquist_hz": spec["nyquist_hz"],
            "top_peaks": peaks,
        }
        if args.include_spectrum:
            item["spectrum"] = {
                "frequencies_hz": spec["freqs"],
                "amplitudes": spec["amplitudes"],
            }
        channel_results.append(item)
    inputs = _base_inputs(args, ds)
    inputs.update({"window_type": window_type, "top_k": top_k, "detrend": "mean"})
    unit = _amp_unit(args)
    units = {"frequency": "Hz", "amplitude": unit, "frequency_resolution": "Hz", "enbw": "Hz"}
    assumptions = [
        "使用对称窗（分母 N-1），幅度谱按单边谱 2|X[k]|/sum(w) 归一化（直流与偶数长度奈奎斯特点不乘 2）。",
        "分析前去除信号均值（等效去直流）。",
        "峰值位置用相邻三点抛物线插值估计，幅值为所在频点幅值。",
    ]
    limitations = [
        "幅值精度受栅栏效应（频率未落在频点）与窗主瓣宽度影响；Flat-top 窗幅值最准但主瓣最宽，Hann 适合一般频谱，Blackman 旁瓣最低。",
        "频率分辨率受记录长度限制（fs/N）；短记录无法区分邻近频率。",
    ]
    return _make_result("window", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# 子命令：fft-harmonics
# ---------------------------------------------------------------------------

def cmd_fft_harmonics(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    max_h = args.max_harmonics
    if max_h < 1:
        raise SignalKitError(f"--max-harmonics 必须 >= 1，当前为 {max_h}")
    window_type = args.window_type
    f0_arg = args.f0
    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 8, "fft-harmonics")
        fs = ch["fs"]
        x = ch["samples"]
        nyq = fs / 2.0
        if f0_arg is not None:
            if not (math.isfinite(f0_arg) and 0 < f0_arg < nyq):
                raise SignalKitError(f"--f0 必须满足 0 < f0 < fs/2={nyq:g} Hz，当前为 {f0_arg!r}")
            f0 = float(f0_arg)
            f0_source = "given"
        else:
            spec = dk.amplitude_spectrum(x, fs, window=window_type, detrend_mode="linear")
            peaks = dk.pick_peaks(spec["freqs"], spec["amplitudes"], limit=1, exclude_bins=1)
            if not peaks or peaks[0]["amplitude"] <= 1e-15:
                raise SignalKitError(
                    f"通道 {ch['name']}：无法自动识别基频（信号幅度接近零或无明显谱峰），请检查输入或用 --f0 指定基频"
                )
            f0 = float(peaks[0]["frequency_hz"])
            if not (0 < f0 < nyq):
                raise SignalKitError(f"通道 {ch['name']}：自动识别的基频 {f0:g} Hz 超出有效范围，请用 --f0 指定")
            f0_source = "auto"
        # 严格排除接近/超过奈奎斯特频率的谐波，避免边界处单边幅值归一化歧义
        nyq_cap = nyq * (1.0 - 1e-12) - 1e-12
        h_limit = 0
        for k in range(1, max_h + 1):
            if k * f0 <= nyq_cap:
                h_limit = k
            else:
                break
        if h_limit < 1:
            raise SignalKitError(
                f"通道 {ch['name']}：基频 {f0:.6g} Hz 太接近奈奎斯特频率 {nyq:g} Hz，无法评估基波/谐波"
            )
        harmonics: List[Dict[str, Any]] = []
        for k in range(1, h_limit + 1):
            freq = k * f0
            amp = dk.tone_amplitude(x, fs, freq, window=window_type, apply_detrend=True)
            harmonics.append({
                "order": k,
                "frequency_hz": freq,
                "amplitude": amp,
                "relative_to_fundamental_pct": None,
            })
        a1 = harmonics[0]["amplitude"] if harmonics else 0.0
        thd: Optional[float] = None
        if a1 <= 1e-12:
            warnings.append(f"通道 {ch['name']}：基波幅值接近零（{a1:.3e}），THD 无法计算，返回 null")
        else:
            for h in harmonics[1:]:
                h["relative_to_fundamental_pct"] = h["amplitude"] / a1 * 100.0
            if h_limit >= 2:
                thd = math.sqrt(sum(h["amplitude"] ** 2 for h in harmonics[1:])) / a1 * 100.0
            else:
                warnings.append(
                    f"通道 {ch['name']}：基频 {f0:g} Hz 高于奈奎斯特频率的一半（{nyq / 2:g} Hz），无谐波落在 0..{nyq:g} Hz 内，THD 无法计算，返回 null"
                )
        if h_limit < max_h:
            warnings.append(
                f"通道 {ch['name']}：谐波次数受奈奎斯特频率限制，仅评估到第 {h_limit} 次（{h_limit * f0:.6g} Hz），更高次谐波超出 fs/2={nyq:g} Hz 未评估"
            )
        if a1 > 1e-12 and len(harmonics) > 1:
            max_h_amp = max(h["amplitude"] for h in harmonics[1:])
            if max_h_amp > a1:
                warnings.append(
                    f"通道 {ch['name']}：存在谐波幅值大于基波（{max_h_amp:.6g} > {a1:.6g}），自动基频可能不是真正基波，建议用 --f0 指定"
                )
        if f0_source == "auto":
            warnings.append(
                f"通道 {ch['name']}：基频由主峰自动识别（抛物线插值，f0≈{f0:.6g} Hz，分辨率 {fs / len(x):.6g} Hz），存在分辨率级误差"
            )
        channel_results.append({
            "channel": ch["name"],
            "n_samples": len(x),
            "window": window_type,
            "frequency_resolution_hz": fs / len(x),
            "f0_hz": f0,
            "f0_source": f0_source,
            "fundamental_amplitude": a1,
            "dc_component": abs(dk.mean(x)),
            "harmonic_limit_order": len(harmonics),
            "max_harmonic_by_nyquist": int(math.floor(nyq / f0 + 1e-9)),
            "harmonics": harmonics,
            "thd_percent": thd,
            "thd_definition": "THD = sqrt(sum_{h=2..H} A_h^2) / A_1 * 100%",
        })
    inputs = _base_inputs(args, ds)
    inputs.update({"f0_hz": f0_arg, "max_harmonics": max_h, "window_type": window_type})
    unit = _amp_unit(args)
    units = {"frequency": "Hz", "amplitude": unit, "thd": "%", "resolution": "Hz"}
    assumptions = [
        "各次谐波幅值用加窗 DFT 在精确频率 k*f0 处估计（单边幅值 2|X|/sum(w)，分析前去线性趋势）。",
        "基频 f0 由用户指定，或取去趋势幅度谱中除直流外最高谱峰（抛物线插值）。",
        "THD 为有限谐波次数 H 内的谐波失真（含幅值而非有效值，比值不变），不含噪声与非整次间谐波。",
    ]
    limitations = [
        "谐波落在 fs/2 之外会发生混叠，本工具按奈奎斯特上限截断而不做抗混叠还原；更高次谐波未纳入 THD。",
        "f0 估计误差会降低高次谐波幅值估计精度；非稳态信号、间谐波、直流漂移会影响结果。",
        "THD 结果依赖谐波次数上限（--max-harmonics），与标准（如 IEEE 519 取 2..50 次）比较时需对齐上限。",
    ]
    return _make_result("fft-harmonics", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# 子命令：envelope
# ---------------------------------------------------------------------------

def _parse_band(text: Optional[str]) -> Optional[Tuple[float, float]]:
    if text is None or str(text).strip() == "":
        return None
    parts = [p.strip() for p in str(text).split(",")]
    if len(parts) != 2:
        raise SignalKitError(f"--band-hz 需要格式 LOW,HIGH（如 500,2000），当前为 {text!r}")
    try:
        low = float(parts[0])
        high = float(parts[1])
    except ValueError as exc:
        raise SignalKitError(f"--band-hz 数值无法解析：{text!r}") from exc
    if not (math.isfinite(low) and math.isfinite(high)):
        raise SignalKitError(f"--band-hz 必须为有限数值：{text!r}")
    if low < 0 or high <= low:
        raise SignalKitError(f"--band-hz 必须满足 0 <= LOW < HIGH，当前为 {text!r}")
    return (low, high)


def cmd_envelope(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    detrend_mode = args.detrend
    band = _parse_band(args.band_hz)
    trim_frac = args.edge_trim_frac
    if not (0.0 <= trim_frac < 0.5):
        raise SignalKitError(f"--edge-trim-frac 必须在 [0, 0.5) 之间，当前为 {trim_frac!r}")
    if args.top_k < 1:
        raise SignalKitError(f"--top-k 必须 >= 1，当前为 {args.top_k}")
    window_type = args.window_type
    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 8, "envelope")
        fs = ch["fs"]
        x = ch["samples"]
        if band is not None and band[1] > fs / 2.0:
            raise SignalKitError(f"通道 {ch['name']}：--band-hz 上限 {band[1]} Hz 超过奈奎斯特频率 {fs / 2.0:g} Hz")
        xd = dk.detrend(x, detrend_mode) if detrend_mode != "none" else list(x)
        env = dk.hilbert_envelope(xd, fs, band_hz=band)
        n = len(env)
        trim = int(round(n * trim_frac))
        if n - 2 * trim < 8:
            raise SignalKitError(
                f"通道 {ch['name']}：--edge-trim-frac={trim_frac} 过大，去除边界后仅剩 {n - 2 * trim} 点（至少需要 8 点）"
            )
        env_use = env[trim:n - trim] if trim > 0 else env
        env_mean = dk.mean(env_use)
        env_stats = {
            "mean": env_mean,
            "rms": dk.rms(env_use),
            "std": math.sqrt(sum((v - env_mean) ** 2 for v in env_use) / len(env_use)),
            "max": max(env_use),
            "min": min(env_use),
        }
        env_spec = dk.amplitude_spectrum(env_use, fs, window=window_type, detrend_mode="mean")
        peaks = dk.pick_peaks(env_spec["freqs"], env_spec["amplitudes"], limit=args.top_k, exclude_bins=1)
        spec_obj: Dict[str, Any] = {
            "window": window_type,
            "detrend": "mean",
            "frequency_resolution_hz": env_spec["frequency_resolution_hz"],
            "nyquist_hz": env_spec["nyquist_hz"],
            "top_peaks": peaks,
        }
        if args.include_spectrum:
            spec_obj["spectrum"] = {
                "frequencies_hz": env_spec["freqs"],
                "amplitudes": env_spec["amplitudes"],
            }
        channel_results.append({
            "channel": ch["name"],
            "n_samples": n,
            "detrend_applied_before_hilbert": detrend_mode,
            "band_hz": list(band) if band is not None else None,
            "edge_trim_samples_each_side": trim,
            "envelope_stats": env_stats,
            "envelope_spectrum": spec_obj,
        })
    inputs = _base_inputs(args, ds)
    inputs.update({
        "detrend": detrend_mode,
        "band_hz": list(band) if band is not None else None,
        "edge_trim_frac": trim_frac,
        "window_type": window_type,
        "top_k": args.top_k,
    })
    unit = _amp_unit(args)
    units = {"envelope_amplitude": unit, "frequency": "Hz", "resolution": "Hz"}
    assumptions = [
        "Hilbert 包络由 FFT 构造解析信号取模得到（正频率乘 2、负频率置零）；可选频带在频域做带通。",
        f"Hilbert 变换前按 --detrend={detrend_mode} 去除均值/线性趋势，避免直流与漂移抬高包络基线。",
        "包络谱计算前再次去除包络均值并加窗；--edge-trim-frac 指定两端各裁掉的样本比例以减轻边界效应。",
    ]
    limitations = [
        "FFT 法 Hilbert 变换默认信号周期延拓，记录两端不连续会产生边界振荡（典型影响首尾约 1%~5% 样本），建议结合 --edge-trim-frac 或加窗/延长记录。",
        "全频带包络会被低频趋势与高频宽带噪声共同影响；已知共振频带时用 --band-hz 限定带通更可靠。",
        "包络谱峰频率分辨率受记录长度限制；幅值与调制深度关系依赖载波/调制模型，不能替代专门解调分析。",
    ]
    return _make_result("envelope", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# 子命令：order
# ---------------------------------------------------------------------------

def _load_rpm_csv(path_str: str) -> Tuple[List[float], List[float]]:
    path = Path(path_str)
    if not path.exists():
        raise SignalKitError(f"转速表文件不存在：{path_str}")
    if not path.is_file():
        raise SignalKitError(f"转速表路径不是文件：{path_str}")
    text, _ = _decode_text(path)
    rows = []
    for row in csv.reader(text.splitlines()):
        if all((c or "").strip() == "" for c in row):
            continue
        rows.append(row)
    if len(rows) < 3:
        raise SignalKitError("转速表 CSV 至少需要表头 + 2 行数据")
    headers = [h.strip() for h in rows[0]]
    time_idx = _find_column(headers, None, TIME_ALIASES, "时间")
    rpm_idx = _find_column(headers, None, RPM_ALIASES, "转速")
    if time_idx is None or rpm_idx is None:
        raise SignalKitError(
            f"转速表 CSV 需要 time 与 rpm 列（表头可用 time/时间 与 rpm/转速），当前表头：{', '.join(headers)}"
        )
    ts: List[float] = []
    rs: List[float] = []
    for row_no, row in enumerate(rows[1:], start=2):
        t = _parse_number(row[time_idx] if time_idx < len(row) else "", "时间", row_no, headers[time_idx])
        r = _parse_number(row[rpm_idx] if rpm_idx < len(row) else "", "转速", row_no, headers[rpm_idx])
        if r <= 0:
            raise SignalKitError(f"转速表第 {row_no} 行 rpm 必须 > 0，当前为 {r}")
        if ts and t <= ts[-1]:
            raise SignalKitError(f"转速表第 {row_no} 行时间未严格递增（{t} <= {ts[-1]}）")
        ts.append(t)
        rs.append(r)
    return ts, rs


def _interp_rpm(times: Sequence[float], table_t: Sequence[float], table_r: Sequence[float]) -> List[float]:
    out: List[float] = []
    j = 0
    m = len(table_t)
    for t in times:
        if t < table_t[0] - 1e-9 or t > table_t[-1] + 1e-9:
            raise SignalKitError(
                f"转速表时间范围 [{table_t[0]:g}, {table_t[-1]:g}] s 未覆盖信号时间范围 [{times[0]:g}, {times[-1]:g}] s"
            )
        while j < m - 2 and table_t[j + 1] < t:
            j += 1
        t0, t1 = table_t[j], table_t[j + 1]
        if t <= t0:
            out.append(table_r[j])
        elif t >= t1:
            out.append(table_r[j + 1])
        else:
            frac = (t - t0) / (t1 - t0)
            out.append(table_r[j] + frac * (table_r[j + 1] - table_r[j]))
    return out


def cmd_order(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    has_rpm = args.rpm is not None
    has_csv = bool(args.rpm_csv)
    has_ramp = (args.rpm_start is not None) or (args.rpm_end is not None)
    n_sources = int(has_rpm) + int(has_csv) + int(has_ramp)
    if n_sources != 1:
        raise SignalKitError("必须且只能指定一种转速来源：--rpm、--rpm-csv 或同时给 --rpm-start 与 --rpm-end")
    if has_ramp and (args.rpm_start is None or args.rpm_end is None):
        raise SignalKitError("线性斜坡转速需要同时提供 --rpm-start 与 --rpm-end")
    max_order = args.max_order
    if max_order < 1:
        raise SignalKitError(f"--max-order 必须 >= 1，当前为 {max_order}")
    spr = args.samples_per_rev
    if spr <= 2 * max_order:
        raise SignalKitError(
            f"--samples-per-rev={spr} 必须大于 2*max-order={2 * max_order}，否则高阶次会发生阶次混叠"
        )
    if spr < 4 * max_order:
        warnings.append(
            f"samples-per-rev={spr} 小于 4*max-order={4 * max_order}，接近奈奎斯特的高阶次幅值可能被线性插值衰减"
        )
    pole_pairs = args.pole_pairs
    if pole_pairs is not None and pole_pairs < 1:
        raise SignalKitError(f"--pole-pairs 必须 >= 1 的整数，当前为 {pole_pairs}")

    rpm_table: Optional[Tuple[List[float], List[float]]] = None
    speed_info: Dict[str, Any]
    if has_rpm:
        if not (math.isfinite(args.rpm) and args.rpm > 0):
            raise SignalKitError(f"--rpm 必须 > 0，当前为 {args.rpm!r}")
        speed_mode = "fixed"
        speed_info = {"mode": "fixed", "rpm": float(args.rpm)}
    elif has_ramp:
        if not (math.isfinite(args.rpm_start) and args.rpm_start > 0 and math.isfinite(args.rpm_end) and args.rpm_end > 0):
            raise SignalKitError("--rpm-start 与 --rpm-end 必须为正有限数值")
        speed_mode = "ramp"
        speed_info = {"mode": "ramp", "rpm_start": float(args.rpm_start), "rpm_end": float(args.rpm_end)}
    else:
        rpm_table = _load_rpm_csv(args.rpm_csv)
        speed_mode = "rpm_csv"
        speed_info = {"mode": "rpm_csv", "rpm_csv": str(args.rpm_csv)}

    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 8, "order")
        times = ch["time"]
        if speed_mode == "fixed":
            rpm_profile = [float(args.rpm)] * len(times)
        elif speed_mode == "ramp":
            t0, t1 = times[0], times[-1]
            span = t1 - t0
            if span <= 0:
                raise SignalKitError(f"通道 {ch['name']}：时间跨度必须 > 0")
            rpm_profile = [
                args.rpm_start + (args.rpm_end - args.rpm_start) * (t - t0) / span for t in times
            ]
        else:
            assert rpm_table is not None
            rpm_profile = _interp_rpm(times, rpm_table[0], rpm_table[1])
        theta = dk.revolution_phase(times, rpm_profile)
        total_revs = theta[-1]
        resampled, covered, spr_f = dk.resample_uniform_phase(theta, ch["samples"], spr)
        orders_tbl: List[Dict[str, Any]] = []
        for k in range(1, max_order + 1):
            amp = dk.order_amplitude(resampled, spr_f, float(k), window=args.window_type)
            item: Dict[str, Any] = {"shaft_order": k, "amplitude": amp}
            if pole_pairs is not None:
                item["electrical_order"] = k / float(pole_pairs)
            orders_tbl.append(item)
        ospec = dk.order_spectrum(resampled, spr_f, covered, window=args.window_type)
        peaks = dk.pick_peaks(ospec["orders"], ospec["amplitudes"], limit=args.top_k, exclude_bins=1, max_freq_hz=max_order + 0.5)
        for p in peaks:
            p["order"] = p.pop("frequency_hz")
            if pole_pairs is not None:
                p["electrical_order"] = p["order"] / float(pole_pairs)
        dominant = max(orders_tbl, key=lambda o: o["amplitude"])["shaft_order"] if orders_tbl else None
        if total_revs < 1.0:
            warnings.append(
                f"通道 {ch['name']}：总转数仅 {total_revs:.4f} 转（<1），阶次分辨率 1/总转数={1.0 / covered:.3f} 阶，整数阶次幅值仅供参考；建议延长记录或提高转速"
            )
        channel_results.append({
            "channel": ch["name"],
            "n_samples": len(ch["samples"]),
            "total_revolutions": total_revs,
            "covered_revolutions_after_resample": covered,
            "samples_per_rev": spr,
            "resampled_samples": len(resampled),
            "order_resolution_orders": 1.0 / covered,
            "max_order_analyzed": max_order,
            "orders": orders_tbl,
            "dominant_order": dominant,
            "top_order_peaks": peaks,
            "window": args.window_type,
        })
    inputs = _base_inputs(args, ds)
    inputs.update({
        "speed": speed_info,
        "max_order": max_order,
        "samples_per_rev": spr,
        "pole_pairs": pole_pairs,
        "window_type": args.window_type,
        "top_k": args.top_k,
    })
    unit = _amp_unit(args)
    units = {"order": "cycles/rev (轴次)", "electrical_order": "cycles/rev (相对电频率)", "amplitude": unit, "resolution": "order"}
    assumptions = [
        "转速曲线由固定值/线性斜坡/转速表线性插值给出，并按梯形积分得到转角相位 theta(t)=∫ rpm(t)/60 dt（单位：转）。",
        "按等转角间隔（每转 samples-per-rev 点）线性重采样后做阶次谱；整数阶次幅值由加窗 DFT 在精确阶次点估计。",
        "轴次定义为 f / f_r（f_r = rpm/60）；若给出极对数 p，电频率阶次 = 轴次 / p（相对电频率 f_e = p*f_r）。",
    ]
    limitations = [
        "转速估计/表精度与插值方式直接影响阶次幅值与相位；转速波动、瞬时滑差未建模时会引入阶次模糊。",
        "线性插值在 high order 附近有平滑衰减；总转数不足 1 转时分辨率不足 1 阶，不能可靠分辨相邻阶次。",
        "未做幅值/相位解调；非平稳负载、瞬态冲击或频率突变需结合时频分析。",
    ]
    return _make_result("order", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# 子命令：quality
# ---------------------------------------------------------------------------

def cmd_quality(args: argparse.Namespace, ds: Dict[str, Any], warnings: List[str]) -> Dict[str, Any]:
    rms_window_ms = args.rms_window_ms
    if not (math.isfinite(rms_window_ms) and rms_window_ms > 0):
        raise SignalKitError(f"--rms-window-ms 必须为正有限数值，当前为 {rms_window_ms!r}")
    nominal = args.nominal_rms
    if nominal is not None and not (math.isfinite(nominal) and nominal > 0):
        raise SignalKitError(f"--nominal-rms 必须为正有限数值，当前为 {nominal!r}")
    channel_results: List[Dict[str, Any]] = []
    for ch in ds["channels"]:
        _require_min_samples(ch, 8, "quality")
        fs = ch["fs"]
        x = ch["samples"]
        times = ch["time"]
        w_samples = max(1, int(round(rms_window_ms / 1000.0 * fs)))
        rms_series = dk.sliding_rms(x, w_samples)
        if nominal is not None:
            ref = float(nominal)
            ref_source = "nominal_rms"
        else:
            ref = dk.rms(x)
            ref_source = "record_rms"
            warnings.append(
                f"通道 {ch['name']}：未指定 --nominal-rms，使用全记录 RMS={ref:.6g} 作为参考值；若记录内含暂降/暂升，参考值会被拉低/抬高"
            )
        if ref <= 0:
            raise SignalKitError(f"通道 {ch['name']}：参考 RMS 为 0，无法做标幺判断")
        det = dk.detect_voltage_events(
            rms_series,
            times,
            ref,
            sag_depth=args.sag_depth,
            swell_rise=args.swell_rise,
            interruption_level=args.interruption_level,
            hysteresis=args.hysteresis,
            min_duration_ms=args.min_duration_ms,
        )
        channel_results.append({
            "channel": ch["name"],
            "n_samples": len(x),
            "rms_window_ms": rms_window_ms,
            "rms_window_samples": w_samples,
            "reference_rms": ref,
            "reference_source": ref_source,
            "rms_stats": {
                "min": min(rms_series),
                "max": max(rms_series),
                "mean": dk.mean(rms_series),
                "min_pu": min(rms_series) / ref,
                "max_pu": max(rms_series) / ref,
            },
            "thresholds": det["thresholds"],
            "events": det["events"],
            "event_counts": det["event_counts"],
        })
    inputs = _base_inputs(args, ds)
    inputs.update({
        "nominal_rms": nominal,
        "rms_window_ms": rms_window_ms,
        "sag_depth": args.sag_depth,
        "swell_rise": args.swell_rise,
        "interruption_level": args.interruption_level,
        "hysteresis": args.hysteresis,
        "min_duration_ms": args.min_duration_ms,
    })
    unit = _amp_unit(args)
    units = {
        "rms": unit,
        "time": "s",
        "duration": "ms",
        "residual": "pu（相对参考 RMS 的标幺值）",
        "depth/rise": "%",
    }
    assumptions = [
        "电压有效值用居中滑动窗计算，窗长由 --rms-window-ms 指定（默认 10 ms，约 50 Hz 半周期）；边界窗口按可用样本计算。",
        "参考电压优先取 --nominal-rms；未给出时取该通道全记录 RMS。",
        "暂降进入阈值 (1-sag-depth)*ref、退出阈值 (1-sag-depth+hysteresis)*ref；暂升进入 (1+swell-rise)*ref、退出 (1+swell-rise-hysteresis)*ref；暂降事件内最小 RMS < interruption-level*ref 时归类为中断。",
        "事件起止时间为 RMS 滑动窗越过/回到阈值对应的时间点，时长包含检测窗口平滑效应。",
    ]
    limitations = [
        "本检测不是 IEC 61000-4-30 Class A / IEEE 1159 认证仪器实现：未做标准规定的半周期聚合、不确定度评定、暂态过电压/闪变/谐波等电能质量全项评估。",
        "滑动窗越长，短时暂降的残压估计越平滑（峰值被低估），事件起止时间也越模糊；请按被测事件最短持续时间选择窗口。",
        "参考电压取记录整体 RMS 时，长时间暂降/暂升会改变参考值；做标准判定时应提供已知的标称 RMS。",
    ]
    return _make_result("quality", inputs, units, {"channels": channel_results}, warnings, assumptions, limitations)


# ---------------------------------------------------------------------------
# Markdown 渲染
# ---------------------------------------------------------------------------

def _f(v: Any, digits: int = 6) -> str:
    if v is None:
        return "—"
    if isinstance(v, bool):
        return "是" if v else "否"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if v == 0:
            return "0"
        if abs(v) >= 1e6 or abs(v) < 1e-4:
            return f"{v:.{digits}g}"
        return f"{round(v, digits):g}" if abs(v) >= 1e-4 else f"{v:.{digits}g}"
    return str(v)


def _md_table(headers: Sequence[str], rows: Sequence[Sequence[Any]]) -> List[str]:
    lines = ["| " + " | ".join(headers) + " |", "|" + "|".join(["---"] * len(headers)) + "|"]
    for r in rows:
        lines.append("| " + " | ".join(str(c) for c in r) + " |")
    return lines


def render_markdown(result: Dict[str, Any]) -> str:
    cmd = result["subcommand"]
    titles = {
        "filter": "滤波与效果指标",
        "window": "窗函数与幅度谱",
        "fft-harmonics": "FFT 谐波与 THD 分析",
        "envelope": "Hilbert 包络谱",
        "order": "阶次分析",
        "quality": "电压暂降/暂升/中断检测",
    }
    lines: List[str] = []
    lines.append(f"# signal-analysis-kit 分析报告 · {titles.get(cmd, cmd)}")
    lines.append("")
    lines.append(f"- 工具：{result['tool']} v{result['version']}")
    lines.append(f"- 子命令：`{cmd}`")
    lines.append(f"- 输入文件：`{result['inputs'].get('input_file', '')}`（CSV 格式：{result['inputs'].get('csv_format')}）")
    inputs = result["inputs"]
    lines.append(f"- 采样率：{_f(inputs.get('fs_hz'))} Hz；通道：{', '.join(inputs.get('channels', []))}")
    lines.append("")

    lines.append("## 输入参数")
    lines.append("")
    for k, v in inputs.items():
        if k in ("input_file",):
            continue
        lines.append(f"- `{k}`: {_f(v) if not isinstance(v, (dict, list)) else json.dumps(v, ensure_ascii=False)}")
    lines.append("")

    lines.append("## 结果")
    lines.append("")
    for ch in result["results"].get("channels", []):
        name = ch.get("channel", "")
        lines.append(f"### 通道：{name}")
        lines.append("")
        if cmd == "filter":
            rows = []
            for key in ("rms", "peak", "peak_to_peak", "mean", "energy", "mean_power"):
                rows.append([key, _f(ch["before"][key]), _f(ch["after"][key])])
            lines.extend(_md_table(["指标", "滤波前", "滤波后"], rows))
            lines.append("")
            lines.append(f"- 被去除分量 RMS（噪声估计）：{_f(ch['noise_estimate_rms'])}")
            lines.append(f"- 能量减少比例：{_f(ch['energy_removed_ratio'])}")
            lines.append(f"- RMS 变化：{_f(ch['rms_change_db'])} dB（衰减 {_f(ch['attenuation_db'])} dB）")
            lines.append(f"- 参数：{json.dumps(ch['params'], ensure_ascii=False)}")
        elif cmd == "window":
            lines.append(f"- 窗函数：{ch['window']}；频率分辨率：{_f(ch['frequency_resolution_hz'])} Hz；奈奎斯特：{_f(ch['nyquist_hz'])} Hz")
            lines.append(f"- 相干增益：{_f(ch['window_metrics']['coherent_gain'])}；ENBW：{_f(ch['window_metrics']['enbw_bins'])} bins / {_f(ch['window_metrics']['enbw_hz'])} Hz")
            lines.append("")
            rows = [
                [p["rank"], _f(p["frequency_hz"]), _f(p["amplitude"]), _f(p["snr"])]
                for p in ch["top_peaks"]
            ]
            lines.extend(_md_table(["排名", "频率 (Hz)", "幅值", "SNR"], rows))
        elif cmd == "fft-harmonics":
            lines.append(f"- 基频 f0：{_f(ch['f0_hz'])} Hz（来源：{ch['f0_source']}）；基波幅值：{_f(ch['fundamental_amplitude'])}")
            lines.append(f"- THD：{_f(ch['thd_percent'])} %（{ch['thd_definition']}，评估到第 {ch['harmonic_limit_order']} 次）")
            lines.append(f"- 直流分量（均值绝对值）：{_f(ch['dc_component'])}")
            lines.append("")
            rows = [
                [h["order"], _f(h["frequency_hz"]), _f(h["amplitude"]), _f(h["relative_to_fundamental_pct"])]
                for h in ch["harmonics"]
            ]
            lines.extend(_md_table(["次数", "频率 (Hz)", "幅值", "相对基波 (%)"], rows))
        elif cmd == "envelope":
            es = ch["envelope_stats"]
            lines.append(f"- 去趋势：{ch['detrend_applied_before_hilbert']}；频带：{ch['band_hz'] or '全频带'}；两端裁剪样本：{ch['edge_trim_samples_each_side']}")
            lines.append(f"- 包络统计：均值 {_f(es['mean'])}，RMS {_f(es['rms'])}，标准差 {_f(es['std'])}，最大 {_f(es['max'])}，最小 {_f(es['min'])}")
            lines.append(f"- 包络谱分辨率：{_f(ch['envelope_spectrum']['frequency_resolution_hz'])} Hz")
            lines.append("")
            rows = [
                [p["rank"], _f(p["frequency_hz"]), _f(p["amplitude"]), _f(p["snr"])]
                for p in ch["envelope_spectrum"]["top_peaks"]
            ]
            lines.extend(_md_table(["排名", "频率 (Hz)", "幅值", "SNR"], rows))
        elif cmd == "order":
            lines.append(
                f"- 总转数：{_f(ch['total_revolutions'])}；重采样 {ch['samples_per_rev']} 点/转；阶次分辨率：{_f(ch['order_resolution_orders'])} 阶；主阶次：{_f(ch['dominant_order'])}"
            )
            lines.append("")
            headers = ["轴次", "电频率阶次", "幅值"]
            rows = [
                [o["shaft_order"], _f(o.get("electrical_order")), _f(o["amplitude"])]
                for o in ch["orders"]
            ]
            lines.extend(_md_table(headers, rows))
            lines.append("")
            rows = [
                [p["rank"], _f(p["order"]), _f(p.get("electrical_order")), _f(p["amplitude"])]
                for p in ch["top_order_peaks"]
            ]
            lines.extend(_md_table(["排名", "轴次", "电频率阶次", "幅值"], rows))
        elif cmd == "quality":
            th = ch["thresholds"]
            lines.append(
                f"- 参考 RMS：{_f(ch['reference_rms'])}（{ch['reference_source']}）；滑动窗：{_f(ch['rms_window_ms'])} ms（{ch['rms_window_samples']} 点）"
            )
            lines.append(
                f"- 阈值（pu）：暂降进入 {_f(th['sag_enter_pu'])} / 退出 {_f(th['sag_exit_pu'])}；暂升进入 {_f(th['swell_enter_pu'])} / 退出 {_f(th['swell_exit_pu'])}；中断 {_f(th['interruption_pu'])}；回差 {_f(th['hysteresis_pu'])}"
            )
            lines.append(
                f"- RMS 统计：最小 {_f(ch['rms_stats']['min'])}（{_f(ch['rms_stats']['min_pu'])} pu），最大 {_f(ch['rms_stats']['max'])}（{_f(ch['rms_stats']['max_pu'])} pu）"
            )
            lines.append(
                f"- 事件计数：暂降 {ch['event_counts'].get('sag', 0)}，暂升 {ch['event_counts'].get('swell', 0)}，中断 {ch['event_counts'].get('interruption', 0)}"
            )
            lines.append("")
            if ch["events"]:
                rows = [
                    [
                        ev["type"],
                        _f(ev["start_time_s"]),
                        _f(ev["end_time_s"]),
                        _f(ev["duration_ms"]),
                        _f(ev["min_rms"]),
                        _f(ev["mean_rms"]),
                        _f(ev["residual_pu"]),
                        _f(ev.get("depth_percent", ev.get("rise_percent"))),
                    ]
                    for ev in ch["events"]
                ]
                lines.extend(_md_table(["类型", "开始 (s)", "结束 (s)", "时长 (ms)", "最小 RMS", "平均 RMS", "残余/峰值 (pu)", "深度/上升 (%)"], rows))
            else:
                lines.append("未检出电压事件。")
        lines.append("")

    if result.get("warnings"):
        lines.append("## 警告")
        lines.append("")
        for w in result["warnings"]:
            lines.append(f"- {w}")
        lines.append("")
    lines.append("## 假设")
    lines.append("")
    for a in result.get("assumptions", []):
        lines.append(f"- {a}")
    lines.append("")
    lines.append("## 局限声明")
    lines.append("")
    for l in result.get("limitations", []):
        lines.append(f"- {l}")
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# 参数解析与主入口
# ---------------------------------------------------------------------------

def build_parser() -> argparse.ArgumentParser:
    parser = ChineseArgumentParser(
        prog="signal_analyze.py",
        description="signal-analysis-kit：通用电气信号分析工具包（filter/window/fft-harmonics/envelope/order/quality）",
    )
    parser.add_argument("--version", action="version", version=f"{TOOL_NAME} {VERSION}")
    sub = parser.add_subparsers(dest="command", metavar="<子命令>", required=True, parser_class=ChineseArgumentParser)

    common = ChineseArgumentParser(add_help=False)
    common.add_argument("--input", help="输入 CSV 文件（宽表 time,signal[,ch...] 或长表 time,signal,channel）")
    common.add_argument("--fs", type=float, help="采样率 Hz（无时间列时必填；有时间列时做一致性校验）")
    common.add_argument("--time-col", help="时间列名（默认自动识别 time/t/时间 等）")
    common.add_argument("--signal-col", help="信号列名（默认自动识别 signal/value/信号 等）")
    common.add_argument("--channel-col", help="长表通道列名（默认自动识别 channel/ch/通道）")
    common.add_argument("--channel", help="只分析指定通道（宽表为列名，长表为通道值）")
    common.add_argument("--unit", default=None, help="信号幅值单位（仅用于输出标注，默认 input_unit）")
    common.add_argument("--json", action="store_true", help="向标准输出打印 JSON 结果")
    common.add_argument("--out-json", help="把 JSON 结果写入指定文件")
    common.add_argument("--out-md", help="把中文 Markdown 报告写入指定文件")
    common.add_argument("--quiet", action="store_true", help="不向标准输出打印报告（文件输出仍生效）")

    p_filter = sub.add_parser("filter", parents=[common], help="常用滤波与效果指标")
    p_filter.add_argument("--method", choices=["moving-average", "median", "lowpass1", "butterworth2"], default="moving-average", help="滤波方法（默认 moving-average）")
    p_filter.add_argument("--window", type=int, default=5, help="移动平均/中值窗口长度（中值须为 >=3 的奇数，默认 5）")
    p_filter.add_argument("--cutoff-hz", type=float, default=None, help="低通截止频率 Hz（lowpass1/butterworth2 必填）")
    p_filter.set_defaults(handler=cmd_filter)

    p_window = sub.add_parser("window", parents=[common], help="窗函数与幅度谱")
    p_window.add_argument("--window-type", choices=["hann", "hamming", "blackman", "flat-top"], default="hann", help="窗函数类型（默认 hann）")
    p_window.add_argument("--top-k", type=int, default=5, help="输出前 K 个谱峰（默认 5）")
    p_window.add_argument("--include-spectrum", action="store_true", help="在结果中包含完整频率/幅值数组")
    p_window.set_defaults(handler=cmd_window)

    p_fft = sub.add_parser("fft-harmonics", parents=[common], help="FFT 幅度谱与谐波/THD 分析")
    p_fft.add_argument("--f0", type=float, default=None, help="基频 Hz（不指定则自动找主峰）")
    p_fft.add_argument("--max-harmonics", type=int, default=10, help="最大谐波次数（默认 10）")
    p_fft.add_argument("--window-type", choices=["hann", "hamming", "blackman", "flat-top"], default="hann", help="窗函数类型（默认 hann）")
    p_fft.set_defaults(handler=cmd_fft_harmonics)

    p_env = sub.add_parser("envelope", parents=[common], help="Hilbert 包络谱")
    p_env.add_argument("--detrend", choices=["none", "mean", "linear"], default="linear", help="Hilbert 前去均值/去趋势方式（默认 linear）")
    p_env.add_argument("--band-hz", default=None, help="可选带通频带 LOW,HIGH（Hz）")
    p_env.add_argument("--edge-trim-frac", type=float, default=0.0, help="包络谱计算前两端各裁剪的样本比例（默认 0）")
    p_env.add_argument("--window-type", choices=["hann", "hamming", "blackman", "flat-top"], default="hann", help="包络谱窗函数（默认 hann）")
    p_env.add_argument("--top-k", type=int, default=5, help="包络谱前 K 个峰（默认 5）")
    p_env.add_argument("--include-spectrum", action="store_true", help="在结果中包含完整包络谱数组")
    p_env.set_defaults(handler=cmd_envelope)

    p_order = sub.add_parser("order", parents=[common], help="给定转速的阶次分析")
    p_order.add_argument("--rpm", type=float, default=None, help="固定转速 rpm")
    p_order.add_argument("--rpm-csv", default=None, help="转速随时间变化 CSV（time,rpm 两列）")
    p_order.add_argument("--rpm-start", type=float, default=None, help="线性斜坡起始转速 rpm（配合 --rpm-end）")
    p_order.add_argument("--rpm-end", type=float, default=None, help="线性斜坡结束转速 rpm（配合 --rpm-start）")
    p_order.add_argument("--pole-pairs", type=int, default=None, help="极对数 p（给出时附带电频率阶次 = 轴次 / p）")
    p_order.add_argument("--max-order", type=int, default=10, help="分析的最大轴次（默认 10）")
    p_order.add_argument("--samples-per-rev", type=int, default=64, help="角域重采样每转样本数（默认 64，须 > 2*max-order）")
    p_order.add_argument("--window-type", choices=["hann", "hamming", "blackman", "flat-top"], default="hann", help="阶次谱窗函数（默认 hann）")
    p_order.add_argument("--top-k", type=int, default=5, help="阶次谱前 K 个峰（默认 5）")
    p_order.set_defaults(handler=cmd_order)

    p_qual = sub.add_parser("quality", parents=[common], help="电压暂降/暂升/中断检测")
    p_qual.add_argument("--nominal-rms", type=float, default=None, help="标称 RMS（不指定则用记录整体 RMS）")
    p_qual.add_argument("--rms-window-ms", type=float, default=10.0, help="滑动 RMS 窗长 ms（默认 10 ms）")
    p_qual.add_argument("--sag-depth", type=float, default=0.10, help="暂降阈值（低于 (1-depth)*ref 判暂降，默认 0.10）")
    p_qual.add_argument("--swell-rise", type=float, default=0.10, help="暂升阈值（高于 (1+rise)*ref 判暂升，默认 0.10）")
    p_qual.add_argument("--interruption-level", type=float, default=0.10, help="中断阈值（暂降内最小 RMS < level*ref 判中断，默认 0.10）")
    p_qual.add_argument("--hysteresis", type=float, default=0.02, help="回差（占参考 RMS 比例，默认 0.02）")
    p_qual.add_argument("--min-duration-ms", type=float, default=0.0, help="最短事件时长 ms（短于此的事件被忽略，默认 0）")
    p_qual.set_defaults(handler=cmd_quality)

    return parser


def _write_text(path_str: str, content: str) -> None:
    p = Path(path_str)
    parent = p.parent
    if str(parent) not in ("", "."):
        os.makedirs(str(parent), exist_ok=True)
    p.write_text(content, encoding="utf-8")


def _emit_error(exc: SignalKitError, args: Optional[argparse.Namespace]) -> int:
    print(f"错误：{exc.message}", file=sys.stderr)
    if args is not None and getattr(args, "json", False):
        print(json.dumps({"status": "error", "error": exc.message, "subcommand": getattr(args, "command", None)}, ensure_ascii=False))
    return exc.code


def run_command(args: argparse.Namespace) -> Dict[str, Any]:
    ds = load_csv_dataset(args)
    warnings: List[str] = list(ds["warnings"])
    handler = getattr(args, "handler", None)
    if handler is None:
        raise SignalKitError(f"未知子命令：{args.command!r}")
    return handler(args, ds, warnings)


def main(argv: Optional[Sequence[str]] = None) -> int:
    for stream in (sys.stdout, sys.stderr):
        try:
            stream.reconfigure(encoding="utf-8")  # type: ignore[union-attr]
        except Exception:
            pass
    parser = build_parser()
    try:
        args = parser.parse_args(argv)
    except SignalKitError as exc:
        print(f"错误：{exc.message}", file=sys.stderr)
        return exc.code
    try:
        result = run_command(args)
    except SignalKitError as exc:
        return _emit_error(exc, args)
    except DspError as exc:
        return _emit_error(SignalKitError(str(exc)), args)
    except Exception as exc:  # 兜底：仍返回中文错误与非 0 退出码
        return _emit_error(SignalKitError(f"内部错误：{type(exc).__name__}: {exc}"), args)

    md_text = render_markdown(result)
    try:
        if args.out_json:
            _write_text(args.out_json, json.dumps(result, ensure_ascii=False, indent=2) + "\n")
        if args.out_md:
            _write_text(args.out_md, md_text)
    except OSError as exc:
        return _emit_error(SignalKitError(f"写出结果文件失败：{exc}"), args)

    if not args.quiet:
        if args.json:
            print(json.dumps(result, ensure_ascii=False, indent=2))
        else:
            print(md_text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
