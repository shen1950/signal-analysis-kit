"""signal-analysis-kit 标准库 unittest 测试。

覆盖：DSP 核心数值正确性、合成信号频率/幅值恢复、THD 已知值、包络调制频率、
滤波器 DC/正弦稳态响应、阶次（恒速/斜坡/转速表）、电压暂降/暂升/中断与回差、
CSV 宽表/长表/中文表头/无时间列、非法输入与非 0 退出码、输出标志位。

运行：
    py -3 -m unittest discover -s tests -v
"""
from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import dsp_kit as dk  # noqa: E402

SCRIPT = str(SCRIPTS / "signal_analyze.py")


def run_cli(*args: str):
    return subprocess.run(
        [sys.executable, "-B", SCRIPT, *args],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=120,
    )


def write_csv(path: Path, header, rows) -> Path:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)
    return path


def direct_dft(values):
    n = len(values)
    out = []
    for k in range(n):
        acc = 0j
        for j, v in enumerate(values):
            ang = -2.0 * math.pi * k * j / n
            acc += v * complex(math.cos(ang), math.sin(ang))
        out.append(acc)
    return out


class TestDspCore(unittest.TestCase):
    def test_fft_matches_direct_dft_non_power_of_two(self):
        x = [math.sin(0.7 * i + 0.3) + 0.4 * math.cos(1.9 * i) for i in range(12)]
        got = dk.fft([complex(v, 0.0) for v in x])
        ref = direct_dft(x)
        for a, b in zip(got, ref):
            self.assertLess(abs(a - b), 1e-9)

    def test_fft_inverse_roundtrip(self):
        n = 7
        x = [complex(math.cos(0.5 * i), math.sin(0.2 * i)) for i in range(n)]
        spec = dk.fft(x)
        back = dk.fft(spec, inverse=True)
        for a, b in zip(x, back):
            self.assertLess(abs(a - b), 1e-9)

    def test_windows_endpoints_center_and_coherent_gain(self):
        n = 101
        for name, gain in (("hann", 0.5), ("hamming", 0.54), ("blackman", 0.42), ("flat-top", 0.21557895)):
            w = dk.window_values(name, n)
            self.assertEqual(len(w), n)
            self.assertAlmostEqual(w[n // 2], 1.0, places=6)
            self.assertAlmostEqual(dk.window_metrics(w)["coherent_gain"], gain, delta=0.01)
        self.assertAlmostEqual(dk.window_values("hann", n)[0], 0.0, places=12)
        self.assertAlmostEqual(dk.window_values("hamming", n)[0], 0.08, places=12)
        self.assertAlmostEqual(dk.window_values("blackman", n)[0], 0.0, places=12)
        self.assertAlmostEqual(dk.window_values("rectangular", 9)[4], 1.0, places=12)
        with self.assertRaises(dk.DspError):
            dk.window_values("kaiser", 10)
        with self.assertRaises(dk.DspError):
            dk.window_values("hann", 0)

    def test_moving_average_dc_and_sine_attenuation(self):
        dc = dk.moving_average([3.7] * 50, 5)
        for v in dc:
            self.assertAlmostEqual(v, 3.7, places=12)
        fs, f, n, wlen = 1024.0, 50.0, 4096, 5
        x = [math.sin(2.0 * math.pi * f * i / fs) for i in range(n)]
        y = dk.moving_average(x, wlen)
        expected = abs(math.sin(math.pi * f * wlen / fs) / (wlen * math.sin(math.pi * f / fs)))
        ratio = dk.rms(y) / dk.rms(x)
        self.assertAlmostEqual(ratio, expected, delta=0.005)
        with self.assertRaises(dk.DspError):
            dk.moving_average(x, 0)

    def test_median_removes_impulse(self):
        fs = 1024.0
        x = [math.sin(2.0 * math.pi * 50.0 * i / fs) for i in range(1024)]
        x[500] += 100.0
        y = dk.median_filter(x, 5)
        self.assertLess(max(abs(v) for v in y), 1.05)
        with self.assertRaises(dk.DspError):
            dk.median_filter(x, 4)

    def test_first_order_lowpass_dc_and_steady_state(self):
        fs, fc, f = 10000.0, 10.0, 100.0
        dc, extra = dk.lowpass_first_order([5.0] * 200, fs, fc)
        self.assertAlmostEqual(extra["alpha"], 1.0 - math.exp(-2.0 * math.pi * fc / fs), places=15)
        for v in dc:
            self.assertAlmostEqual(v, 5.0, places=10)
        n = 10000
        x = [math.sin(2.0 * math.pi * f * i / fs) for i in range(n)]
        y, _ = dk.lowpass_first_order(x, fs, fc)
        ratio = dk.rms(y[1000:]) / dk.rms(x[1000:])
        expected = 1.0 / math.sqrt(1.0 + (f / fc) ** 2)
        self.assertAlmostEqual(ratio, expected, delta=expected * 0.02)
        with self.assertRaises(dk.DspError):
            dk.lowpass_first_order(x, fs, fs / 2.0)

    def test_butterworth2_response_and_dc(self):
        fs, fc = 10000.0, 100.0
        coeffs = dk.butterworth2_lowpass_coeffs(fs, fc)
        self.assertAlmostEqual(dk.frequency_response_biquad(coeffs, fs, 0.0), 1.0, places=9)
        self.assertAlmostEqual(dk.frequency_response_biquad(coeffs, fs, fc), 1.0 / math.sqrt(2.0), places=6)
        self.assertAlmostEqual(dk.frequency_response_biquad(coeffs, fs, 2.0 * fc), 1.0 / math.sqrt(17.0), places=3)
        n = 10000
        dc = [5.0] * 1000
        ydc, _ = dk.butterworth2_lowpass(dc, fs, fc)
        self.assertAlmostEqual(dk.mean(ydc[500:]), 5.0, places=6)
        x = [math.sin(2.0 * math.pi * fc * i / fs) for i in range(n)]
        y, _ = dk.butterworth2_lowpass(x, fs, fc)
        ratio = dk.rms(y[1000:]) / dk.rms(x[1000:])
        self.assertAlmostEqual(ratio, 1.0 / math.sqrt(2.0), delta=0.02)
        x2 = [math.sin(2.0 * math.pi * 2.0 * fc * i / fs) for i in range(n)]
        y2, _ = dk.butterworth2_lowpass(x2, fs, fc)
        ratio2 = dk.rms(y2[1000:]) / dk.rms(x2[1000:])
        self.assertAlmostEqual(ratio2, 1.0 / math.sqrt(17.0), delta=0.012)
        with self.assertRaises(dk.DspError):
            dk.butterworth2_lowpass_coeffs(fs, 0.0)

    def test_tone_amplitude_recovers_known_tone(self):
        fs = 1024.0
        n = 2048
        x = [2.5 * math.sin(2.0 * math.pi * 50.0 * i / fs + 0.4) for i in range(n)]
        for win in ("hann", "hamming", "blackman", "flat-top"):
            self.assertAlmostEqual(dk.tone_amplitude(x, fs, 50.0, window=win), 2.5, delta=0.01)

    def test_hilbert_envelope_of_am_signal(self):
        fs = 4096.0
        n = 4096
        x = [(1.0 + 0.5 * math.cos(2.0 * math.pi * 30.0 * i / fs)) * math.sin(2.0 * math.pi * 1024.0 * i / fs) for i in range(n)]
        env = dk.hilbert_envelope(x, fs)
        self.assertAlmostEqual(dk.mean(env[100:-100]), 1.0, delta=0.02)
        self.assertAlmostEqual(max(env[100:-100]), 1.5, delta=0.03)
        spec = dk.amplitude_spectrum(env, fs, window="hann")
        peaks = dk.pick_peaks(spec["freqs"], spec["amplitudes"], limit=1, exclude_bins=1)
        self.assertAlmostEqual(peaks[0]["frequency_hz"], 30.0, delta=1.0)
        self.assertAlmostEqual(peaks[0]["amplitude"], 0.5, delta=0.03)

    def test_revolution_phase_and_resampling(self):
        fs = 1000.0
        n = 1001
        times = [i / fs for i in range(n)]
        theta = dk.revolution_phase(times, [1200.0] * n)  # 20 rev/s
        self.assertAlmostEqual(theta[-1], 20.0, places=9)
        x = [math.cos(2.0 * math.pi * 3.0 * th) for th in theta]
        resampled, covered, spr = dk.resample_uniform_phase(theta, x, 64)
        self.assertAlmostEqual(spr, 64.0)
        self.assertAlmostEqual(covered, 20.0, delta=0.02)
        self.assertAlmostEqual(dk.order_amplitude(resampled, spr, 3.0), 1.0, delta=0.02)
        with self.assertRaises(dk.DspError):
            dk.revolution_phase(times, [0.0] * n)
        with self.assertRaises(dk.DspError):
            dk.resample_uniform_phase(theta, x, 2)

    def test_sliding_rms_full_half_cycle(self):
        fs = 5000.0
        n = 5000
        amp = 230.0 * math.sqrt(2.0)
        x = [amp * math.sin(2.0 * math.pi * 50.0 * i / fs) for i in range(n)]
        r = dk.sliding_rms(x, 50)
        self.assertEqual(len(r), n)
        for v in r:
            self.assertAlmostEqual(v, 230.0, delta=1e-6)
        const = dk.sliding_rms([7.0] * 10, 4)
        for v in const:
            self.assertAlmostEqual(v, 7.0, places=12)

    def test_detect_voltage_events_hysteresis_and_interruption(self):
        times = [i * 0.01 for i in range(8)]
        rms_vals = [1.0, 0.89, 0.905, 0.919, 0.921, 0.05, 0.5, 1.2]
        det = dk.detect_voltage_events(rms_vals, times, 1.0, sag_depth=0.10, swell_rise=0.10, interruption_level=0.10, hysteresis=0.02)
        types = [e["type"] for e in det["events"]]
        self.assertEqual(types, ["sag", "interruption", "swell"])
        sag = det["events"][0]
        self.assertEqual(sag["start_time_s"], times[1])
        self.assertEqual(sag["end_time_s"], times[3])
        self.assertAlmostEqual(sag["residual_pu"], 0.89, places=6)
        self.assertAlmostEqual(det["events"][2]["residual_pu"], 1.2, places=6)
        with self.assertRaises(dk.DspError):
            dk.detect_voltage_events(rms_vals, times, 1.0, hysteresis=0.5)
        with self.assertRaises(dk.DspError):
            dk.detect_voltage_events(rms_vals, times, 0.0)


class TestCliBase(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="signal_kit_test_"))
        d = cls.tmp
        fs_a, n_a = 1024.0, 2048

        def sine_rows(fs, n, spec_fn, extra_cols=None):
            rows = []
            for i in range(n):
                t = i / fs
                vals = spec_fn(t)
                if isinstance(vals, (int, float)):
                    vals = [vals]
                rows.append([f"{t:.12f}"] + [f"{v:.9f}" for v in vals])
            return rows

        def harm_v(t):
            return (
                10.0 * math.sin(2.0 * math.pi * 50.0 * t)
                + 1.0 * math.sin(2.0 * math.pi * 150.0 * t)
                + 0.5 * math.sin(2.0 * math.pi * 250.0 * t)
            )

        cls.harm = write_csv(d / "harm.csv", ["time", "signal"], sine_rows(fs_a, n_a, harm_v))
        cls.pure = write_csv(
            d / "pure.csv", ["time", "signal"],
            sine_rows(fs_a, n_a, lambda t: 2.0 * math.sin(2.0 * math.pi * 50.0 * t)),
        )
        cls.zeros = write_csv(d / "zeros.csv", ["time", "signal"], sine_rows(fs_a, 1024, lambda t: 0.0))

        cls.tone_wide = write_csv(
            d / "tone_wide.csv", ["time", "ch_a", "ch_b"],
            sine_rows(fs_a, n_a, lambda t: [2.0 * math.sin(2.0 * math.pi * 50.0 * t), 1.5 * math.sin(2.0 * math.pi * 120.0 * t)]),
        )

        rows = []
        for i in range(1024):
            t = i / fs_a
            v = math.sin(2.0 * math.pi * 50.0 * t) + (100.0 if i == 500 else 0.0)
            rows.append([f"{t:.12f}", f"{v:.9f}"])
        cls.impulse = write_csv(d / "impulse.csv", ["time", "signal"], rows)

        cls.chinese = write_csv(
            d / "chinese.csv", ["时间", "信号"],
            sine_rows(fs_a, 1024, lambda t: 3.0 * math.sin(2.0 * math.pi * 50.0 * t)),
        )
        cls.notime = write_csv(
            d / "notime.csv", ["signal"],
            [[f"{math.sin(2.0 * math.pi * 50.0 * i / fs_a):.9f}"] for i in range(1024)],
        )

        rows = []
        for i in range(1024):
            t = i / fs_a
            rows.append([f"{t:.12f}", f"{1.0 * math.sin(2.0 * math.pi * 50.0 * t):.9f}", "ch1"])
            rows.append([f"{t:.12f}", f"{2.0 * math.sin(2.0 * math.pi * 80.0 * t):.9f}", "ch2"])
        cls.long = write_csv(d / "long.csv", ["time", "signal", "channel"], rows)

        # AM：fs=4096, 1 s, 载波 1024 Hz, 调制 30 Hz（0.5 深度）
        fs_am, n_am = 4096.0, 4096
        cls.am = write_csv(
            d / "am.csv", ["time", "signal"],
            sine_rows(fs_am, n_am, lambda t: (1.0 + 0.5 * math.cos(2.0 * math.pi * 30.0 * t)) * math.sin(2.0 * math.pi * 1024.0 * t)),
        )
        cls.drift_am = write_csv(
            d / "drift_am.csv", ["time", "signal"],
            sine_rows(fs_am, n_am, lambda t: 2.0 + 0.5 * t + (1.0 + 0.5 * math.cos(2.0 * math.pi * 30.0 * t)) * math.sin(2.0 * math.pi * 1024.0 * t)),
        )

        # 恒速 1500 rpm（fr=25 Hz）：1x=1.0, 2x=0.3, 3x=0.1
        fs_o, n_o = 2048.0, 8192
        cls.const = write_csv(
            d / "const.csv", ["time", "signal"],
            sine_rows(
                fs_o, n_o,
                lambda t: 1.0 * math.cos(2.0 * math.pi * 25.0 * t)
                + 0.3 * math.cos(2.0 * math.pi * 50.0 * t)
                + 0.1 * math.cos(2.0 * math.pi * 75.0 * t),
            ),
        )

        # 斜坡 1200 -> 1800 rpm / 2 s：fr(t)=20+5t, theta(t)=20t+2.5t^2
        fs_r, t_r = 2048.0, 2.0
        n_r = int(fs_r * t_r)
        rows = []
        for i in range(n_r):
            t = i / fs_r
            th = 20.0 * t + 2.5 * t * t
            v = 0.8 * math.cos(2.0 * math.pi * th) + 0.4 * math.cos(6.0 * math.pi * th)
            rows.append([f"{t:.12f}", f"{v:.9f}"])
        cls.ramp = write_csv(d / "ramp.csv", ["time", "signal"], rows)
        rows = [[f"{0.05 * k:.12f}", f"{1200.0 + 300.0 * (0.05 * k):.6f}"] for k in range(41)]
        cls.rpm_csv = write_csv(d / "rpm.csv", ["time", "rpm"], rows)
        rows_short = [[f"{0.05 * k:.12f}", f"{1200.0 + 300.0 * (0.05 * k):.6f}"] for k in range(21)]
        cls.rpm_short = write_csv(d / "rpm_short.csv", ["time", "rpm"], rows_short)

        # 电压质量：230 Vrms 50 Hz，2 s，fs=5000；0.5-0.7s 暂降 0.6pu；1.2-1.35s 暂升 1.15pu；1.6-1.7s 中断 0.03pu
        fs_q, n_q = 5000.0, 10000
        amp_pk = 230.0 * math.sqrt(2.0)
        rows = []
        for i in range(n_q):
            t = i / fs_q
            k = 1.0
            if 0.5 <= t < 0.7:
                k = 0.6
            elif 1.2 <= t < 1.35:
                k = 1.15
            elif 1.6 <= t < 1.7:
                k = 0.03
            rows.append([f"{t:.12f}", f"{k * amp_pk * math.sin(2.0 * math.pi * 50.0 * t):.6f}"])
        cls.quality = write_csv(d / "quality.csv", ["time", "voltage"], rows)

        # 回差测试：分段幅值系数 [1.0, 0.895, 0.905, 0.895, 1.0]，每段 0.1 s，参考 RMS=1.0
        fs_h = 2000.0
        seg = 200
        levels = [1.0, 0.895, 0.905, 0.895, 1.0]
        rows = []
        for si, lv in enumerate(levels):
            for i in range(seg):
                k = si * seg + i
                t = k / fs_h
                rows.append([f"{t:.12f}", f"{lv * math.sqrt(2.0) * math.sin(2.0 * math.pi * 50.0 * t):.9f}"])
        cls.hyst = write_csv(d / "hyst.csv", ["time", "voltage"], rows)

        # 非法输入夹具
        (d / "empty.csv").write_text("", encoding="utf-8")
        (d / "header_only.csv").write_text("time,signal\n", encoding="utf-8")
        write_csv(d / "missing_signal.csv", ["time"], [[0.0], [0.001], [0.002]])
        write_csv(d / "non_numeric.csv", ["time", "signal"], [[0.0, "abc"], [0.001, 2.0], [0.002, 3.0]])
        write_csv(d / "nan_value.csv", ["time", "signal"], [[0.0, "nan"], [0.001, 2.0], [0.002, 3.0]])
        write_csv(d / "decreasing.csv", ["time", "signal"], [[0.0, 1.0], [0.002, 2.0], [0.001, 3.0]])
        rows = [[f"{(i / 1000.0 + (0.01 if i >= 101 else 0.0)):.6f}", "1.0"] for i in range(200)]
        write_csv(d / "nonuniform.csv", ["time", "signal"], rows)
        write_csv(d / "short.csv", ["time", "signal"], [[0.0, 1.0], [0.001, 2.0], [0.002, 3.0]])
        write_csv(d / "dup_cols.csv", ["time", "signal", "signal"], [[0.0, 1.0, 2.0], [0.001, 1.0, 2.0]])

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def cli_json(self, *args):
        proc = run_cli(*args, "--json")
        self.assertEqual(proc.returncode, 0, msg=f"命令失败：{args}\nstderr={proc.stderr}\nstdout={proc.stdout[:500]}")
        try:
            return json.loads(proc.stdout)
        except json.JSONDecodeError as exc:
            self.fail(f"JSON 解析失败：{exc}\nstdout={proc.stdout[:800]}")


class TestWindowCli(TestCliBase):
    def test_window_wide_multi_channel_and_selection(self):
        res = self.cli_json("window", "--input", str(self.tone_wide))
        chans = res["results"]["channels"]
        self.assertEqual([c["channel"] for c in chans], ["ch_a", "ch_b"])
        pa = chans[0]["top_peaks"][0]
        pb = chans[1]["top_peaks"][0]
        self.assertAlmostEqual(pa["frequency_hz"], 50.0, delta=0.5)
        self.assertAlmostEqual(pa["amplitude"], 2.0, delta=0.02)
        self.assertAlmostEqual(pb["frequency_hz"], 120.0, delta=0.5)
        self.assertAlmostEqual(pb["amplitude"], 1.5, delta=0.02)
        res2 = self.cli_json("window", "--input", str(self.tone_wide), "--channel", "ch_b")
        self.assertEqual([c["channel"] for c in res2["results"]["channels"]], ["ch_b"])
        self.assertAlmostEqual(res2["results"]["channels"][0]["top_peaks"][0]["frequency_hz"], 120.0, delta=0.5)

    def test_all_window_types_recover_amplitude(self):
        for win in ("hann", "hamming", "blackman", "flat-top"):
            with self.subTest(window=win):
                res = self.cli_json("window", "--input", str(self.tone_wide), "--channel", "ch_a", "--window-type", win)
                ch = res["results"]["channels"][0]
                peak = ch["top_peaks"][0]
                self.assertAlmostEqual(peak["frequency_hz"], 50.0, delta=0.5)
                self.assertAlmostEqual(peak["amplitude"], 2.0, delta=0.04)
                self.assertIn("enbw_bins", ch["window_metrics"])

    def test_window_include_spectrum_and_resolution(self):
        res = self.cli_json("window", "--input", str(self.tone_wide), "--channel", "ch_a", "--include-spectrum", "--top-k", "2")
        ch = res["results"]["channels"][0]
        spec = ch["spectrum"]
        self.assertEqual(len(spec["frequencies_hz"]), len(spec["amplitudes"]))
        self.assertEqual(len(spec["frequencies_hz"]), 2048 // 2 + 1)
        self.assertAlmostEqual(ch["frequency_resolution_hz"], 1024.0 / 2048.0, delta=1e-6)
        self.assertLessEqual(len(ch["top_peaks"]), 2)


class TestFilterCli(TestCliBase):
    def test_moving_average_metrics(self):
        res = self.cli_json("filter", "--input", str(self.tone_wide), "--channel", "ch_a", "--method", "moving-average", "--window", "5")
        ch = res["results"]["channels"][0]
        expected_ratio = abs(math.sin(math.pi * 50.0 * 5 / 1024.0) / (5.0 * math.sin(math.pi * 50.0 / 1024.0)))
        self.assertAlmostEqual(ch["before"]["rms"], 2.0 / math.sqrt(2.0), delta=0.01)
        self.assertAlmostEqual(ch["after"]["rms"] / ch["before"]["rms"], expected_ratio, delta=0.02)
        self.assertGreater(ch["noise_estimate_rms"], 0.05)
        self.assertAlmostEqual(ch["energy_removed_ratio"], 1.0 - expected_ratio ** 2, delta=0.04)
        self.assertGreater(ch["attenuation_db"], 0.0)

    def test_median_filter_removes_impulse(self):
        res = self.cli_json("filter", "--input", str(self.impulse), "--method", "median", "--window", "5")
        ch = res["results"]["channels"][0]
        self.assertGreater(ch["before"]["peak"], 90.0)
        self.assertLess(ch["after"]["peak"], 1.1)
        self.assertGreaterEqual(ch["after"]["rms"], 0.6)

    def test_lowpass1_and_butterworth2(self):
        res1 = self.cli_json("filter", "--input", str(self.harm), "--method", "lowpass1", "--cutoff-hz", "30")
        ch1 = res1["results"]["channels"][0]
        self.assertIn("alpha", ch1["params"])
        self.assertLess(ch1["after"]["rms"], ch1["before"]["rms"] * 0.8)
        self.assertGreater(ch1["noise_estimate_rms"], 0.0)
        res2 = self.cli_json("filter", "--input", str(self.harm), "--method", "butterworth2", "--cutoff-hz", "30")
        ch2 = res2["results"]["channels"][0]
        coeffs = ch2["params"]["coefficients"]
        for key in ("b0", "b1", "b2", "a1", "a2"):
            self.assertIn(key, coeffs)
        self.assertLess(ch2["after"]["rms"], ch2["before"]["rms"] * 0.8)
        self.assertGreater(ch2["attenuation_db"], 0.0)

    def test_filter_invalid_params(self):
        cases = [
            (["filter", "--input", str(self.harm), "--method", "median", "--window", "4"], "奇数"),
            (["filter", "--input", str(self.harm), "--method", "moving-average", "--window", "0"], "--window"),
            (["filter", "--input", str(self.harm), "--method", "lowpass1"], "--cutoff-hz"),
            (["filter", "--input", str(self.harm), "--method", "butterworth2", "--cutoff-hz", "600"], "截止频率"),
        ]
        for argv, expect in cases:
            with self.subTest(argv=argv):
                proc = run_cli(*argv, "--json")
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("错误", proc.stderr)
                self.assertIn(expect, proc.stderr)
                err_obj = json.loads(proc.stdout)
                self.assertEqual(err_obj["status"], "error")


class TestHarmonicsCli(TestCliBase):
    def test_auto_f0_harmonics_and_thd(self):
        res = self.cli_json("fft-harmonics", "--input", str(self.harm))
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["f0_source"], "auto")
        self.assertAlmostEqual(ch["f0_hz"], 50.0, delta=0.01)
        amps = {h["order"]: h["amplitude"] for h in ch["harmonics"]}
        self.assertAlmostEqual(amps[1], 10.0, delta=0.01)
        self.assertAlmostEqual(amps[2], 0.0, delta=0.01)
        self.assertAlmostEqual(amps[3], 1.0, delta=0.01)
        self.assertAlmostEqual(amps[5], 0.5, delta=0.01)
        expected_thd = math.sqrt(1.0 ** 2 + 0.5 ** 2) / 10.0 * 100.0
        self.assertAlmostEqual(ch["thd_percent"], expected_thd, delta=0.02)
        h3 = [h for h in ch["harmonics"] if h["order"] == 3][0]
        self.assertAlmostEqual(h3["frequency_hz"], 150.0, delta=0.01)
        self.assertAlmostEqual(h3["relative_to_fundamental_pct"], 10.0, delta=0.05)

    def test_given_f0_and_max_harmonics(self):
        res = self.cli_json("fft-harmonics", "--input", str(self.harm), "--f0", "50", "--max-harmonics", "5")
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["f0_source"], "given")
        self.assertEqual(len(ch["harmonics"]), 5)
        expected_thd = math.sqrt(1.0 ** 2 + 0.5 ** 2) / 10.0 * 100.0
        self.assertAlmostEqual(ch["thd_percent"], expected_thd, delta=0.02)
        # 截到 3 次：只算 2、3 次谐波
        res2 = self.cli_json("fft-harmonics", "--input", str(self.harm), "--f0", "50", "--max-harmonics", "3")
        ch2 = res2["results"]["channels"][0]
        self.assertEqual(ch2["harmonic_limit_order"], 3)
        self.assertAlmostEqual(ch2["thd_percent"], math.sqrt(1.0) / 10.0 * 100.0, delta=0.02)

    def test_pure_tone_thd_near_zero(self):
        res = self.cli_json("fft-harmonics", "--input", str(self.pure), "--f0", "50", "--max-harmonics", "5")
        ch = res["results"]["channels"][0]
        self.assertLess(ch["thd_percent"], 1e-4)
        self.assertAlmostEqual(ch["fundamental_amplitude"], 2.0, delta=0.005)

    def test_zero_signal_auto_f0_fails(self):
        proc = run_cli("fft-harmonics", "--input", str(self.zeros), "--json")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("基频", proc.stderr)
        self.assertEqual(json.loads(proc.stdout)["status"], "error")

    def test_invalid_f0(self):
        proc = run_cli("fft-harmonics", "--input", str(self.pure), "--f0", "600")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("--f0", proc.stderr)


class TestEnvelopeCli(TestCliBase):
    def test_am_envelope_frequency_and_depth(self):
        res = self.cli_json("envelope", "--input", str(self.am))
        ch = res["results"]["channels"][0]
        peak = ch["envelope_spectrum"]["top_peaks"][0]
        self.assertAlmostEqual(peak["frequency_hz"], 30.0, delta=0.6)
        self.assertAlmostEqual(peak["amplitude"], 0.5, delta=0.025)
        self.assertAlmostEqual(ch["envelope_stats"]["mean"], 1.0, delta=0.02)
        self.assertEqual(ch["band_hz"], None)

    def test_envelope_detrend_removes_dc_and_ramp(self):
        res = self.cli_json("envelope", "--input", str(self.drift_am), "--detrend", "linear", "--top-k", "3")
        ch = res["results"]["channels"][0]
        peak = ch["envelope_spectrum"]["top_peaks"][0]
        self.assertAlmostEqual(peak["frequency_hz"], 30.0, delta=0.6)
        self.assertAlmostEqual(peak["amplitude"], 0.5, delta=0.04)
        self.assertAlmostEqual(ch["envelope_stats"]["std"], 0.5 / math.sqrt(2.0), delta=0.04)

    def test_envelope_edge_trim_and_spectrum(self):
        res = self.cli_json("envelope", "--input", str(self.am), "--edge-trim-frac", "0.02", "--include-spectrum")
        ch = res["results"]["channels"][0]
        self.assertGreater(ch["edge_trim_samples_each_side"], 0)
        spec = ch["envelope_spectrum"]["spectrum"]
        self.assertEqual(len(spec["frequencies_hz"]), len(spec["amplitudes"]))
        self.assertLessEqual(len(spec["frequencies_hz"]), 4096 // 2 + 1)

    def test_envelope_band_and_invalid(self):
        res = self.cli_json("envelope", "--input", str(self.am), "--band-hz", "500,1500")
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["band_hz"], [500.0, 1500.0])
        self.assertAlmostEqual(ch["envelope_spectrum"]["top_peaks"][0]["frequency_hz"], 30.0, delta=0.6)
        for argv, expect in (
            (["envelope", "--input", str(self.am), "--band-hz", "1500,500"], "band-hz"),
            (["envelope", "--input", str(self.am), "--band-hz", "500,5000"], "奈奎斯特"),
            (["envelope", "--input", str(self.am), "--edge-trim-frac", "0.6"], "edge-trim-frac"),
        ):
            with self.subTest(argv=argv):
                proc = run_cli(*argv)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("错误", proc.stderr)
                self.assertIn(expect, proc.stderr)


class TestOrderCli(TestCliBase):
    def test_constant_speed_with_pole_pairs(self):
        res = self.cli_json("order", "--input", str(self.const), "--rpm", "1500", "--max-order", "5", "--pole-pairs", "2")
        ch = res["results"]["channels"][0]
        self.assertEqual(res["inputs"]["speed"]["mode"], "fixed")
        amps = {o["shaft_order"]: o["amplitude"] for o in ch["orders"]}
        self.assertAlmostEqual(amps[1], 1.0, delta=0.02)
        self.assertAlmostEqual(amps[2], 0.3, delta=0.01)
        self.assertAlmostEqual(amps[3], 0.1, delta=0.01)
        self.assertLess(amps[4], 0.01)
        self.assertEqual(ch["dominant_order"], 1)
        o2 = [o for o in ch["orders"] if o["shaft_order"] == 2][0]
        self.assertAlmostEqual(o2["electrical_order"], 1.0, places=9)
        o1 = [o for o in ch["orders"] if o["shaft_order"] == 1][0]
        self.assertAlmostEqual(o1["electrical_order"], 0.5, places=9)

    def test_ramp_speed_and_rpm_csv(self):
        res_ramp = self.cli_json("order", "--input", str(self.ramp), "--rpm-start", "1200", "--rpm-end", "1800", "--max-order", "4")
        ch_r = res_ramp["results"]["channels"][0]
        amps_r = {o["shaft_order"]: o["amplitude"] for o in ch_r["orders"]}
        self.assertAlmostEqual(ch_r["total_revolutions"], 50.0, delta=0.1)
        self.assertAlmostEqual(amps_r[1], 0.8, delta=0.03)
        self.assertAlmostEqual(amps_r[3], 0.4, delta=0.03)
        self.assertLess(amps_r[2], 0.02)
        self.assertEqual(res_ramp["inputs"]["speed"]["mode"], "ramp")

        res_csv = self.cli_json("order", "--input", str(self.ramp), "--rpm-csv", str(self.rpm_csv), "--max-order", "4")
        ch_c = res_csv["results"]["channels"][0]
        amps_c = {o["shaft_order"]: o["amplitude"] for o in ch_c["orders"]}
        self.assertEqual(res_csv["inputs"]["speed"]["mode"], "rpm_csv")
        self.assertAlmostEqual(amps_c[1], 0.8, delta=0.03)
        self.assertAlmostEqual(amps_c[3], 0.4, delta=0.03)

    def test_order_errors(self):
        cases = [
            (["order", "--input", str(self.const)], "转速来源"),
            (["order", "--input", str(self.const), "--rpm", "1500", "--rpm-start", "1200", "--rpm-end", "1800"], "转速来源"),
            (["order", "--input", str(self.const), "--rpm", "1500", "--rpm-start", "1200"], "rpm-start"),
            (["order", "--input", str(self.const), "--rpm", "-10"], "rpm"),
            (["order", "--input", str(self.ramp), "--rpm-csv", str(self.rpm_short)], "未覆盖"),
            (["order", "--input", str(self.const), "--rpm", "1500", "--max-order", "10", "--samples-per-rev", "16"], "混叠"),
            (["order", "--input", str(self.const), "--rpm", "1500", "--pole-pairs", "0"], "pole-pairs"),
        ]
        for argv, expect in cases:
            with self.subTest(argv=argv[2:]):
                proc = run_cli(*argv)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("错误", proc.stderr)
                self.assertIn(expect, proc.stderr)


class TestQualityCli(TestCliBase):
    def test_sag_swell_interruption_detection(self):
        res = self.cli_json("quality", "--input", str(self.quality), "--nominal-rms", "230")
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["event_counts"], {"sag": 1, "swell": 1, "interruption": 1})
        self.assertEqual(len(ch["events"]), 3)
        sag = [e for e in ch["events"] if e["type"] == "sag"][0]
        swell = [e for e in ch["events"] if e["type"] == "swell"][0]
        inter = [e for e in ch["events"] if e["type"] == "interruption"][0]
        self.assertAlmostEqual(sag["residual_pu"], 0.6, delta=0.02)
        self.assertAlmostEqual(sag["duration_ms"], 200.0, delta=25.0)
        self.assertAlmostEqual(sag["start_time_s"], 0.5, delta=0.02)
        self.assertAlmostEqual(swell["residual_pu"], 1.15, delta=0.02)
        self.assertAlmostEqual(swell["duration_ms"], 150.0, delta=25.0)
        self.assertAlmostEqual(inter["residual_pu"], 0.03, delta=0.01)
        self.assertAlmostEqual(inter["duration_ms"], 100.0, delta=25.0)
        self.assertAlmostEqual(ch["reference_rms"], 230.0, places=9)
        th = ch["thresholds"]
        self.assertAlmostEqual(th["sag_enter_pu"], 0.9, places=9)
        self.assertAlmostEqual(th["sag_exit_pu"], 0.92, places=9)
        self.assertAlmostEqual(th["swell_enter_pu"], 1.1, places=9)
        self.assertAlmostEqual(th["swell_exit_pu"], 1.08, places=9)
        self.assertAlmostEqual(th["interruption_pu"], 0.1, places=9)

    def test_configurable_thresholds_and_min_duration(self):
        res = self.cli_json(
            "quality", "--input", str(self.quality), "--nominal-rms", "230",
            "--sag-depth", "0.5", "--swell-rise", "0.2", "--interruption-level", "0.05",
        )
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["event_counts"], {"sag": 0, "swell": 0, "interruption": 1})
        res2 = self.cli_json("quality", "--input", str(self.quality), "--nominal-rms", "230", "--min-duration-ms", "500")
        ch2 = res2["results"]["channels"][0]
        self.assertEqual(len(ch2["events"]), 0)
        self.assertEqual(ch2["event_counts"], {"sag": 0, "swell": 0, "interruption": 0})

    def test_hysteresis_prevents_chatter(self):
        res_with = self.cli_json("quality", "--input", str(self.hyst), "--nominal-rms", "1.0", "--hysteresis", "0.02")
        ch_with = res_with["results"]["channels"][0]
        self.assertEqual(ch_with["event_counts"]["sag"], 1, msg=f"回差应合并为 1 个暂降事件：{ch_with['events']}")
        self.assertAlmostEqual(ch_with["events"][0]["residual_pu"], 0.895, delta=0.01)
        res_no = self.cli_json("quality", "--input", str(self.hyst), "--nominal-rms", "1.0", "--hysteresis", "0")
        ch_no = res_no["results"]["channels"][0]
        self.assertEqual(ch_no["event_counts"]["sag"], 2, msg=f"无回差应拆成 2 个事件：{ch_no['events']}")

    def test_quality_default_reference_and_validation(self):
        res = self.cli_json("quality", "--input", str(self.quality))
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["reference_source"], "record_rms")
        self.assertTrue(any("--nominal-rms" in w for w in res["warnings"]))
        cases = [
            (["quality", "--input", str(self.quality), "--nominal-rms", "230", "--sag-depth", "0.9"], "interruption-level"),
            (["quality", "--input", str(self.quality), "--nominal-rms", "230", "--hysteresis", "0.2"], "hysteresis"),
            (["quality", "--input", str(self.quality), "--nominal-rms", "230", "--rms-window-ms", "0"], "rms-window-ms"),
            (["quality", "--input", str(self.quality), "--nominal-rms", "-1"], "nominal-rms"),
        ]
        for argv, expect in cases:
            with self.subTest(argv=argv[3:]):
                proc = run_cli(*argv)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("错误", proc.stderr)
                self.assertIn(expect, proc.stderr)


class TestCsvAndCli(TestCliBase):
    def test_long_format_and_channel_selection(self):
        res = self.cli_json("window", "--input", str(self.long))
        chans = res["results"]["channels"]
        self.assertEqual(res["inputs"]["csv_format"], "long")
        self.assertEqual(sorted(c["channel"] for c in chans), ["ch1", "ch2"])
        by_name = {c["channel"]: c for c in chans}
        self.assertAlmostEqual(by_name["ch1"]["top_peaks"][0]["frequency_hz"], 50.0, delta=0.5)
        self.assertAlmostEqual(by_name["ch2"]["top_peaks"][0]["amplitude"], 2.0, delta=0.03)
        res2 = self.cli_json("window", "--input", str(self.long), "--channel", "ch2")
        self.assertEqual([c["channel"] for c in res2["results"]["channels"]], ["ch2"])
        self.assertAlmostEqual(res2["results"]["channels"][0]["top_peaks"][0]["frequency_hz"], 80.0, delta=0.5)

    def test_chinese_headers_and_no_time_with_fs(self):
        res = self.cli_json("fft-harmonics", "--input", str(self.chinese), "--f0", "50")
        ch = res["results"]["channels"][0]
        self.assertEqual(ch["channel"], "信号")
        self.assertAlmostEqual(ch["fundamental_amplitude"], 3.0, delta=0.01)
        res2 = self.cli_json("window", "--input", str(self.notime), "--fs", "1024", "--channel", "signal")
        ch2 = res2["results"]["channels"][0]
        self.assertAlmostEqual(ch2["top_peaks"][0]["frequency_hz"], 50.0, delta=0.5)
        self.assertAlmostEqual(ch2["top_peaks"][0]["amplitude"], 1.0, delta=0.02)
        proc = run_cli("window", "--input", str(self.notime))
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("--fs", proc.stderr)

    def test_fs_mismatch_and_fs_unit(self):
        proc = run_cli("window", "--input", str(self.chinese), "--fs", "2000")
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn("偏差", proc.stderr)
        res = self.cli_json("fft-harmonics", "--input", str(self.pure), "--f0", "50", "--unit", "A")
        self.assertEqual(res["units"]["amplitude"], "A")
        self.assertEqual(res["inputs"]["amplitude_unit"], "A")

    def test_invalid_inputs_exit_nonzero_with_chinese_error(self):
        cases = [
            (["window", "--input", str(self.tmp / "does_not_exist.csv")], "不存在"),
            (["window", "--input", str(self.tmp / "empty.csv")], "为空"),
            (["window", "--input", str(self.tmp / "header_only.csv")], "没有数据行"),
            (["window", "--input", str(self.tmp / "missing_signal.csv")], "可用的信号列"),
            (["window", "--input", str(self.tmp / "non_numeric.csv"), "--time-col", "time"], "不是数值"),
            (["window", "--input", str(self.tmp / "nan_value.csv")], "有限数值"),
            (["window", "--input", str(self.tmp / "decreasing.csv")], "严格递增"),
            (["window", "--input", str(self.tmp / "nonuniform.csv")], "非均匀"),
            (["window", "--input", str(self.tmp / "short.csv")], "至少需要"),
            (["window", "--input", str(self.tmp / "dup_cols.csv")], "重复"),
            (["window", "--input", str(self.long), "--channel", "nope"], "找不到指定通道"),
            (["window", "--input", str(self.tone_wide), "--time-col", "nope"], "找不到指定的时间列"),
            (["window"], "缺少输入文件"),
        ]
        for argv, expect in cases:
            with self.subTest(argv=argv[:1] + argv[1:3]):
                proc = run_cli(*argv)
                self.assertNotEqual(proc.returncode, 0, msg=f"应失败但成功：{argv}\nstdout={proc.stdout[:300]}")
                self.assertIn("错误", proc.stderr)
                if expect:
                    self.assertIn(expect, proc.stderr)
        # 非法子命令 / 非法参数走 argparse 错误路径
        for argv in (["not-a-command"], ["window", "--input", str(self.tone_wide), "--fs", "abc"], ["window", "--input", str(self.tone_wide), "--top-k", "-1"]):
            with self.subTest(argv=argv):
                proc = run_cli(*argv)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("错误", proc.stderr)

    def test_output_flags_json_md_quiet(self):
        out_json = self.tmp / "out" / "res.json"
        out_md = self.tmp / "out" / "res.md"
        proc = run_cli(
            "window", "--input", str(self.tone_wide), "--channel", "ch_a",
            "--out-json", str(out_json), "--out-md", str(out_md), "--quiet",
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertEqual(proc.stdout.strip(), "")
        data = json.loads(out_json.read_text(encoding="utf-8"))
        self.assertEqual(data["status"], "ok")
        md = out_md.read_text(encoding="utf-8")
        self.assertIn("假设", md)
        self.assertIn("局限声明", md)
        self.assertIn("窗函数与幅度谱", md)
        self.assertEqual(data["units"]["frequency"], "Hz")

    def test_standard_output_envelope_all_subcommands(self):
        cmds = {
            "filter": ["filter", "--input", str(self.tone_wide), "--channel", "ch_a", "--method", "moving-average", "--window", "5"],
            "window": ["window", "--input", str(self.tone_wide), "--channel", "ch_a"],
            "fft-harmonics": ["fft-harmonics", "--input", str(self.pure), "--f0", "50"],
            "envelope": ["envelope", "--input", str(self.am)],
            "order": ["order", "--input", str(self.const), "--rpm", "1500", "--max-order", "3"],
            "quality": ["quality", "--input", str(self.quality), "--nominal-rms", "230"],
        }
        for name, argv in cmds.items():
            with self.subTest(subcommand=name):
                res = self.cli_json(*argv)
                for key in ("status", "tool", "version", "subcommand", "inputs", "units", "results", "assumptions", "limitations", "warnings"):
                    self.assertIn(key, res)
                self.assertEqual(res["subcommand"], name)
                self.assertEqual(res["status"], "ok")
                self.assertIn("channels", res["results"])
                self.assertTrue(len(res["assumptions"]) >= 1)
                self.assertTrue(len(res["limitations"]) >= 1)
                self.assertIn("input_file", res["inputs"])

    def test_help_exits_zero(self):
        proc = run_cli("--help")
        self.assertEqual(proc.returncode, 0)
        for sub in ("filter", "window", "fft-harmonics", "envelope", "order", "quality"):
            with self.subTest(sub=sub):
                p = run_cli(sub, "--help")
                self.assertEqual(p.returncode, 0, msg=p.stderr)
                self.assertIn("--input", p.stdout)

    def test_default_markdown_stdout(self):
        proc = run_cli("quality", "--input", str(self.quality), "--nominal-rms", "230")
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertIn("电压暂降/暂升/中断检测", proc.stdout)
        self.assertIn("事件计数", proc.stdout)
        self.assertIn("暂降", proc.stdout)


if __name__ == "__main__":
    unittest.main()
