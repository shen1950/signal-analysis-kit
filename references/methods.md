# signal-analysis-kit 方法说明与公式

> 本文档说明 `scripts/dsp_kit.py` 与 `scripts/signal_analyze.py` 采用的方法、公式、参数口径与出处。所有实现仅使用 Python 标准库。

## 1. 离散傅里叶变换（FFT）

对长度 `N` 的序列 `x[n]`：

```
X[k] = Σ_{n=0}^{N-1} x[n] · exp(-j·2π·k·n / N),  k = 0..N-1
```

- 实现：`N` 为 2 的幂时用迭代 radix-2 Cooley–Tukey；任意长度用 Bluestein（chirp-z）算法。
- 逆变换：`x[n] = (1/N) Σ_k X[k] · exp(+j·2π·k·n / N)`。
- 出处：Cooley & Tukey (1965), "An Algorithm for the Machine Calculation of Complex Fourier Series", *Mathematics of Computation* 19(90): 297–301；Bluestein (1970), "A linear filtering approach to the computation of discrete Fourier transform", *IEEE Trans. Audio and Electroacoustics* 18(4): 451–455；Oppenheim & Schafer, *Discrete-Time Signal Processing*.

## 2. 窗函数与幅度谱

对称窗取分母 `N-1`，`k = 0..N-1`，令 `θ_k = 2πk/(N-1)`：

| 窗 | 定义 `w[k]` | 主瓣/旁瓣定性 |
|---|---|---|
| rectangular | 1 | 主瓣最窄（2 bin），旁瓣最高（-13 dB） |
| Hann | `0.5 - 0.5·cos(θ_k)` | 主瓣 4 bin，旁瓣约 -31 dB |
| Hamming | `0.54 - 0.46·cos(θ_k)` | 主瓣 4 bin，旁瓣约 -43 dB（第一旁瓣） |
| Blackman | `0.42 - 0.5·cos(θ_k) + 0.08·cos(2θ_k)` | 主瓣 6 bin，旁瓣约 -58 dB |
| Flat-top (HFT70) | `a0 - a1·cos(θ_k) + a2·cos(2θ_k) - a3·cos(3θ_k) + a4·cos(4θ_k)`，`a0=0.21557895, a1=0.41663158, a2=0.277263158, a3=0.083578947, a4=0.006947368` | 主瓣最宽，幅值最准（纹波约 ±0.01%） |

窗指标：

- 相干增益 `CG = (1/N) Σ w[k]`；
- 等效噪声带宽 `ENBW = N · Σ w[k]^2 / (Σ w[k])^2`（单位：bin），换算 Hz 乘 `Δf = fs/N`。

单边幅度谱（去均值后）：

```
A[k] = 2·|X_w[k]| / Σ_n w[n]        (k = 1..N/2-1)
A[0] = |X_w[0]| / Σ_n w[n],  A[N/2] = |X_w[N/2]| / Σ_n w[n]（N 为偶数）
```

峰值频率：在谱峰 `k` 处用相邻三点抛物线插值 `δ = 0.5·(A[k-1]-A[k+1]) / (A[k-1]-2A[k]+A[k+1])`，`f = (k+δ)·fs/N`。

精确频率单频幅值估计（用于谐波与阶次）：

```
A(f) = 2·|Σ_{n=0}^{N-1} x[n]·w[n]·exp(-j·2π·f·n/fs)| / Σ w[n]
```

出处：Harris (1978), "On the Use of Windows for Harmonic Analysis with the Discrete Fourier Transform", *Proceedings of the IEEE* 66(1): 51–83；SciPy `signal.windows` 文档（`flattop` 的 HFT70 系数与上述一致）；Heinzel et al. (2002), "Spectrum and spectral density estimation by the Discrete Fourier transform (DFT), including a comprehensive list of window functions and some new flat-top windows", MPI for Gravitational Physics.

## 3. 谐波与 THD

基频 `f0` 由用户 `--f0` 指定，或取去线性趋势幅度谱中除直流外的最高谱峰（抛物线插值）。各次谐波幅值 `A_h` 在精确频率 `h·f0` 处按 §2 的加窗 DFT 估计，谐波次数上限 `H` 同时受 `--max-harmonics` 与奈奎斯特上限约束（`h·f0 < fs/2`）。

```
THD = sqrt( Σ_{h=2}^{H} A_h^2 ) / A_1 × 100%
```

口径说明：

- 采用幅值（峰值）之比，与采用有效值之比数值相同；不含直流、间谐波与宽带噪声；
- 与 IEEE Std 519（谐波电流/电压限值，通常统计到 50 次）或 IEC 61000-4-7 比较时需对齐谐波次数上限，并注意抗混叠与测量带宽要求；
- 基波幅值接近零时 `thd_percent` 返回 `null` 并给出警告；谐波幅值超过基波时提示自动基频可能不是真正基波。

出处：IEEE Std 519-2014, *IEEE Recommended Practice and Requirements for Harmonic Control in Electric Power Systems*；IEC 61000-4-7, *Testing and measurement techniques – General guide on harmonics and interharmonics measurements*；IEC 61000-2-2（THD 定义）。

## 4. Hilbert 包络

解析信号：

```
z[n] = x[n] + j·H{x}[n] = IFFT( X[k]·u[k] )
u[0] = 1, u[1..N/2-1] = 2, u[N/2] = 1（N 偶）, u[N/2+1..N-1] = 0
包络 e[n] = |z[n]|
```

- 变换前按 `--detrend` 去除均值/线性趋势（默认线性去趋势），避免基线漂移抬高包络；
- 可选 `--band-hz LOW,HIGH` 在频域将 `|f| ∉ [LOW,HIGH]` 的谱线置零后再构造解析信号（频域带通）；
- 包络谱：对 `e[n]`（按 `--edge-trim-frac` 可选裁剪两端）去均值、加窗、FFT 幅度谱并取 Top-K 峰；
- 边界效应：FFT 法隐含周期延拓假设，信号首尾不连续会在包络两端产生振荡（通常影响首尾约 1%~5% 样本），可用 `--edge-trim-frac` 裁剪或延长/加窗记录缓解；
- 包络谱峰对应调制频率；幅值与调制深度关系依信号模型（如 AM `(1+m·cos 2πf_m t)·sin 2πf_c t` 的包络幅度为 `m`）。

出处：Marple (1999), "Computing the Discrete-Time 'Analytic' Signal via FFT", *IEEE Trans. Signal Processing* 47(9): 2600–2603；Oppenheim & Schafer, *Discrete-Time Signal Processing*（解析信号与 Hilbert 变换定义）；Randall & Antoni (2011), "Rolling element bearing diagnostics—A tutorial", *Mechanical Systems and Signal Processing* 25(2): 485–520（包络分析应用背景）。

## 5. 滤波器

### 5.1 移动平均（居中 FIR）

`y[i] = (1/W) · Σ_{j=-l}^{r} x[clamp(i+j)]`，`l = ⌊(W-1)/2⌋`，`r = W-1-l`，边界用最近样本钳位。频率响应幅度：

```
|H(f)| = | sin(π·f·W/fs) / (W · sin(π·f/fs)) |
```

奇数窗对称无相位不对称；偶数窗延迟 0.5 样本。首次零点在 `fs/W`。

### 5.2 中值滤波

`y[i] = median( x[clamp(i+(-h..h))] )`，`W = 2h+1` 为奇数（要求 ≥3）。对脉冲/尖峰离群点鲁棒，非线性、不改变阶跃边沿位置。

### 5.3 一阶低通（阶跃不变离散化）

连续 `τ·dy/dt + y = x`，`τ = 1/(2π·fc)`，采用阶跃不变离散化：

```
alpha = 1 - exp(-2π·fc/fs)
y[n] = y[n-1] + alpha·(x[n] - y[n-1]),  y[0] = x[0]
```

幅频响应在 `fs >> fc` 时近似 `1/sqrt(1 + (f/fc)^2)`，`-3 dB` 点在 `fc`（存在离散化误差，fc 越高误差越大）。

### 5.4 二阶 Butterworth 低通（biquad）

采用双线性变换/RBJ 低通 biquad 公式，`Q = 1/√2`：

```
w0 = 2π·fc/fs,  alpha = sin(w0)/(2Q)
b0 = (1 - cos w0)/2,  b1 = 1 - cos w0,  b2 = (1 - cos w0)/2
a0 = 1 + alpha,  a1 = -2·cos w0,  a2 = 1 - alpha
系数归一化除以 a0；Direct Form II Transposed，初始状态 0
```

DC 增益为 1，`|H(fc)| = 1/√2`（-3.01 dB），`|H(2fc)| = 1/√17 ≈ 0.2425`（-12.3 dB），滚降 -40 dB/dec。起始存在瞬态。

效果指标：`rms_change_db = 20·log10(rms_after/rms_before)`，`attenuation_db = -rms_change_db`；`noise_estimate_rms = rms(x - y)`（被去除分量 RMS）；`energy_removed_ratio = (E_before - E_after)/E_before`，其中 `E = Σ x[n]^2`（单位²，非物理焦耳）。

出处：Oppenheim & Schafer, *Discrete-Time Signal Processing*（双线性变换与 Butterworth 设计）；Bristow-Johnson, "Cookbook formulae for audio EQ biquad filter coefficients"（RBJ Audio EQ Cookbook，低通 biquad 公式）；Smith, *The Scientist and Engineer's Guide to Digital Signal Processing*（移动平均与中值滤波）。

## 6. 阶次分析（计算阶次跟踪）

转速 `rpm(t)`（单位 rpm），转频 `f_r(t) = rpm(t)/60`（Hz）。转角相位（单位：转）：

```
θ(t_i) = θ(t_{i-1}) + 0.5·(f_r(t_{i-1}) + f_r(t_i))·(t_i - t_{i-1})     （梯形积分）
```

按等转角间隔 `Δθ = 1/samples_per_rev` 对原信号线性重采样得 `x_r[j] = x(θ = j/spr)`，共覆盖 `R` 转；对 `x_r` 去线性趋势、加 Hann 窗后做阶次谱，阶次轴 `order(k) = k / R`。整数轴次 `n` 的幅值由加窗 DFT 在数字频率 `ω = 2π·n/spr` 处估计（等价于精确阶次频率点）。

- 阶次分辨率 `Δorder = 1/R`（转）；总转数 `<1` 时分辨率粗于 1 阶，仅可作参考；
- `samples_per_rev > 2·max_order` 是奈奎斯特条件，建议 `≥4·max_order` 以减少线性插值衰减；
- 轴次 `= f / f_r`；电频率阶次 `= f / f_e = 轴次 / p`，其中 `f_e = p·f_r`、`p` 为极对数（`--pole-pairs`）；
- 转速来源：固定 `--rpm`；线性斜坡 `rpm(t) = rpm_start + (rpm_end - rpm_start)·(t - t0)/(tN - t0)`；`--rpm-csv` 的 `(time,rpm)` 线性插值（时间范围须覆盖信号）。

出处：Fyfe & Munck (1997), "Analysis of computed order tracking", *Mechanical Systems and Signal Processing* 11(2): 187–205；Randall & Smith (1996), "Use of the computed order tracking technique for machine condition monitoring", *Mechanical Systems and Signal Processing*；Blough (1998), "Development of a new order tracking technique", *PhD thesis, Michigan Technological University*.

## 7. 电压暂降 / 暂升 / 中断检测

### 7.1 滑动 RMS

`RMS[i] = sqrt( (1/W)·Σ_{n∈窗口} x[n]^2 )`，窗口长 `W = round(rms_window_ms/1000 · fs)`，居中并始终取满 `W` 个样本，靠近两端时窗口锚定在边界（避免不满窗高估正弦 RMS）。默认窗长 10 ms（50 Hz 半周期，`W = fs/20`）。计算用前缀和，复杂度 O(N)。

### 7.2 阈值与回差状态机（相对参考 RMS 的标幺值）

参考 `ref`：优先 `--nominal-rms`，否则取该通道全记录 RMS（并警告）。

| 事件 | 进入条件 | 退出条件 |
|---|---|---|
| 暂降 sag | `RMS < (1 - sag_depth)·ref` | `RMS ≥ (1 - sag_depth + hysteresis)·ref` |
| 暂升 swell | `RMS > (1 + swell_rise)·ref` | `RMS ≤ (1 + swell_rise - hysteresis)·ref` |
| 中断 interruption | 暂降事件内最小 `RMS < interruption_level·ref`（归类为中断而非暂降） | 同暂降事件退出 |

默认值：`sag_depth = 0.10`（进入 0.90 pu，退出 0.92 pu），`swell_rise = 0.10`（进入 1.10 pu，退出 1.08 pu），`interruption_level = 0.10`（0.10 pu），`hysteresis = 0.02`。约束：`0 < sag_depth < 1`，`swell_rise > 0`，`0 < interruption_level < 1 - sag_depth`，`0 ≤ hysteresis < min(sag_depth, swell_rise)`，`--min-duration-ms ≥ 0`。

事件记录：`type`、`start_time_s`、`end_time_s`、`duration_ms`、事件内 `min_rms/max_rms/mean_rms`、`residual_pu`（暂降/中断为 `min_rms/ref`，暂升为 `max_rms/ref`）、`depth_percent = (1 - residual_pu)·100`（暂降/中断）或 `rise_percent = (residual_pu - 1)·100`（暂升）；`--min-duration-ms` 短于阈值的事件被丢弃。

口径出处与差异说明：

- IEC 61000-4-30（*Testing and measurement techniques – Power quality measurement methods*）定义了半周期/10 周期 RMS 聚合与 Class A 不确定度要求；本工具用可配置的单个滑动 RMS 窗口近似半周期检测，**未实现**标准规定的全部聚合、标志与不确定度评定。
- IEEE Std 1159-2019（*IEEE Recommended Practice for Monitoring Electric Power Quality*）将电压暂降（sag/dip）定义为 0.1–0.9 pu、暂升（swell）为 1.1–1.8 pu、中断（interruption）为 <0.1 pu 的短时 RMS 变化；本工具默认 `0.90/1.10/0.10 pu` 与该常用分档一致，阈值与回差均可覆盖。
- EN 50160（*Voltage characteristics of electricity supplied by public electricity networks*）面向 10 分钟 RMS 稳态供电特性与暂降统计，不等同于本工具的瞬时事件检测。
- 局限：滑动窗长度会平滑短时暂降的残压并带来起止时间模糊；窗口锚定边界会让事件时间误差最多约半个窗口；长记录内含事件时默认参考 RMS 会偏离标称值，标准判定应提供 `--nominal-rms`。

## 8. 数值与实现说明

- 全部运算使用 IEEE-754 双精度浮点；FFT 对任意长度使用 Bluestein，复杂度 O(N log N)；
- 本库 DSP 思路（radix-2/Bluestein FFT、Hilbert 包络、Hann 窗）参考了同一作者以 MIT 许可发布的 `motor-test-diagnostics` 项目中的 `dsp_core.py`（作者自研，非第三方代码）；当前文件为面向通用信号分析的独立实现，不导入 numpy 或任何第三方包；
- 解析用 CSV 支持 UTF-8（含 BOM）与 GB18030/GBK 回退解码；所有文本输出为 UTF-8。
