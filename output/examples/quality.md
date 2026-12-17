# signal-analysis-kit 分析报告 · 电压暂降/暂升/中断检测

- 工具：signal-analysis-kit v1.0.0
- 子命令：`quality`
- 输入文件：`_scratch/2026-12-18/quality.csv`（CSV 格式：wide）
- 采样率：5000 Hz；通道：voltage

## 输入参数

- `csv_format`: wide
- `n_rows`: 10000
- `channels`: ["voltage"]
- `fs_hz`: 5000
- `fs_inferred_hz`: 5000
- `n_samples_per_channel`: {"voltage": 10000}
- `time_col`: time
- `signal_col`: —
- `channel_col`: —
- `amplitude_unit`: input_unit
- `nominal_rms`: 230
- `rms_window_ms`: 10
- `sag_depth`: 0.1
- `swell_rise`: 0.1
- `interruption_level`: 0.1
- `hysteresis`: 0.02
- `min_duration_ms`: 0

## 结果

### 通道：voltage

- 参考 RMS：230（nominal_rms）；滑动窗：10 ms（50 点）
- 阈值（pu）：暂降进入 0.9 / 退出 0.92；暂升进入 1.1 / 退出 1.08；中断 0.1；回差 0.02
- RMS 统计：最小 6.9（0.03 pu），最大 264.5（1.15 pu）
- 事件计数：暂降 1，暂升 1，中断 1

| 类型 | 开始 (s) | 结束 (s) | 时长 (ms) | 最小 RMS | 平均 RMS | 残余/峰值 (pu) | 深度/上升 (%) |
|---|---|---|---|---|---|---|---|
| sag | 0.4992 | 0.7014 | 202.2 | 138 | 139.541 | 0.6 | 40 |
| swell | 1.201 | 1.35 | 149 | 248.538 | 264.247 | 1.15 | 15 |
| interruption | 1.5984 | 1.702 | 103.6 | 6.9 | 20.013 | 0.03 | 97 |

## 假设

- 电压有效值用居中滑动窗计算，窗长由 --rms-window-ms 指定（默认 10 ms，约 50 Hz 半周期）；边界窗口按可用样本计算。
- 参考电压优先取 --nominal-rms；未给出时取该通道全记录 RMS。
- 暂降进入阈值 (1-sag-depth)*ref、退出阈值 (1-sag-depth+hysteresis)*ref；暂升进入 (1+swell-rise)*ref、退出 (1+swell-rise-hysteresis)*ref；暂降事件内最小 RMS < interruption-level*ref 时归类为中断。
- 事件起止时间为 RMS 滑动窗越过/回到阈值对应的时间点，时长包含检测窗口平滑效应。

## 局限声明

- 本检测不是 IEC 61000-4-30 Class A / IEEE 1159 认证仪器实现：未做标准规定的半周期聚合、不确定度评定、暂态过电压/闪变/谐波等电能质量全项评估。
- 滑动窗越长，短时暂降的残压估计越平滑（峰值被低估），事件起止时间也越模糊；请按被测事件最短持续时间选择窗口。
- 参考电压取记录整体 RMS 时，长时间暂降/暂升会改变参考值；做标准判定时应提供已知的标称 RMS。
- 本工具为离线数值分析辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告或设备放行结论。
- 结果正确性依赖输入数据的采样率、量程、抗混叠滤波与传感器精度；未提供的信息不做假设推断。
