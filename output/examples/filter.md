# signal-analysis-kit 分析报告 · 滤波与效果指标

- 工具：signal-analysis-kit v1.0.0
- 子命令：`filter`
- 输入文件：`_scratch/2026-12-18/harm.csv`（CSV 格式：wide）
- 采样率：1000 Hz；通道：signal

## 输入参数

- `csv_format`: wide
- `n_rows`: 2000
- `channels`: ["signal"]
- `fs_hz`: 1000
- `fs_inferred_hz`: 1000
- `n_samples_per_channel`: {"signal": 2000}
- `time_col`: time
- `signal_col`: signal
- `channel_col`: —
- `amplitude_unit`: input_unit
- `method`: butterworth2
- `cutoff_hz`: 30

## 结果

### 通道：signal

| 指标 | 滤波前 | 滤波后 |
|---|---|---|
| rms | 7.11512 | 2.37903 |
| peak | 9.5 | 5.05851 |
| peak_to_peak | 19 | 8.50188 |
| mean | 0 | 0.020299 |
| energy | 101250 | 11319.6 |
| mean_power | 50.625 | 5.65979 |

- 被去除分量 RMS（噪声估计）：8.74711
- 能量减少比例：0.888202
- RMS 变化：-9.51565 dB（衰减 9.51565 dB）
- 参数：{"cutoff_hz": 30.0, "design": "bilinear RBJ biquad, Q = 1/sqrt(2)", "coefficients": {"b0": 0.007820208033497224, "b1": 0.01564041606699445, "b2": 0.007820208033497224, "a1": -1.734725768809275, "a2": 0.7660066009432638}}

## 假设

- 采样近似均匀；滤波对整段记录逐点处理。
- 移动平均与中值滤波采用居中窗口并在边界用最近样本钳位；偶数窗口移动平均存在 0.5 样本相位不对称。
- 一阶低通采用阶跃不变离散化 alpha = 1 - exp(-2*pi*fc/fs)，二阶 Butterworth 采用双线性变换（Q=1/sqrt(2)），初始状态为 0，起始存在瞬态。
- noise_estimate_rms 定义为被去除分量 (x - y) 的 RMS；energy 为采样值平方和（单位^2），非物理能量。

## 局限声明

- 未做零相位滤波，群延迟/相位特性需自行评估；因果滤波的起始瞬态可能影响短记录指标。
- 滤波器系数按给定 fs 计算；fs 错误会直接改变截止频率对应关系。
- 本工具为离线数值分析辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告或设备放行结论。
- 结果正确性依赖输入数据的采样率、量程、抗混叠滤波与传感器精度；未提供的信息不做假设推断。
