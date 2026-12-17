# signal-analysis-kit 分析报告 · 窗函数与幅度谱

- 工具：signal-analysis-kit v1.0.0
- 子命令：`window`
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
- `window_type`: flat-top
- `top_k`: 5
- `detrend`: mean

## 结果

### 通道：signal

- 窗函数：flat-top；频率分辨率：0.5 Hz；奈奎斯特：500 Hz
- 相干增益：0.215471；ENBW：3.77214 bins / 1.88607 Hz

| 排名 | 频率 (Hz) | 幅值 | SNR |
|---|---|---|---|
| 1 | 50 | 10 | 3.51293e+08 |
| 2 | 150 | 1 | 3.51293e+07 |
| 3 | 250 | 0.5 | 1.75647e+07 |
| 4 | 53.6532 | 1.22493e-05 | 430.309 |
| 5 | 46.3469 | 1.22448e-05 | 430.152 |

## 假设

- 使用对称窗（分母 N-1），幅度谱按单边谱 2|X[k]|/sum(w) 归一化（直流与偶数长度奈奎斯特点不乘 2）。
- 分析前去除信号均值（等效去直流）。
- 峰值位置用相邻三点抛物线插值估计，幅值为所在频点幅值。

## 局限声明

- 幅值精度受栅栏效应（频率未落在频点）与窗主瓣宽度影响；Flat-top 窗幅值最准但主瓣最宽，Hann 适合一般频谱，Blackman 旁瓣最低。
- 频率分辨率受记录长度限制（fs/N）；短记录无法区分邻近频率。
- 本工具为离线数值分析辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告或设备放行结论。
- 结果正确性依赖输入数据的采样率、量程、抗混叠滤波与传感器精度；未提供的信息不做假设推断。
