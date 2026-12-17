---
name: signal-analysis-kit
description: "通用电气信号分析工具包（纯 Python 标准库）：对 CSV 宽表/长表多通道信号做滤波效果评估、窗函数与幅度谱、FFT 谐波与 THD、Hilbert 包络谱、阶次分析（固定/斜坡/转速表）和电压暂降/暂升/中断检测，输出带参数回显、单位、假设与局限声明的中文报告或 JSON。当用户说“分析这段电压/电流/传感器 CSV”“算一下 THD/谐波”“做包络谱/解调”“阶次跟踪/升速分析”“检测电压暂降/暂升/中断”“对比滤波前后效果”“FFT 幅值谱”时使用；不用于电机专属故障特征频率诊断与诊断报告（用 motor-test-diagnostics），不做电路/控制器设计、实时采集驱动、认证级电能质量仪或替代标准试验，也不处理纯理论问答或非数值数据。"
---

# 通用电气信号分析工具包（signal-analysis-kit）

## 目标

对任意一维/多通道电气与传感器 CSV 时间序列做**可重复、可溯源**的通用信号处理辅助，统一由 `scripts/signal_analyze.py` 的六个子命令完成：

| 子命令 | 用途 |
|---|---|
| `filter` | 移动平均 / 中值 / 一阶低通 / 二阶 Butterworth 滤波，输出前后 RMS、峰值、能量与噪声估计 |
| `window` | Hann / Hamming / Blackman / Flat-top 窗 + 单边幅度谱 + Top-K 峰值 |
| `fft-harmonics` | 指定或自动基频的谐波幅值与 THD（%），可设谐波次数上限 |
| `envelope` | Hilbert 包络与包络谱（可去均值/去线性趋势、可选频带、可选两端裁剪） |
| `order` | 固定转速 / 线性斜坡 / 转速表 CSV 的阶次分析（轴次与电频率阶次） |
| `quality` | 电压暂降 / 暂升 / 中断检测（阈值、回差、最短时长可配） |

**硬性原则：数值只能来自脚本输出，不得在回答中编造或改写脚本没有给出的数字；参数不足或输入非法时先看脚本的中文报错与 `warnings`，不要绕过脚本自行补假设。**

## 何时使用 / 非触发边界

使用场景（典型说法）：
- "帮我分析这段电压/电流/振动/传感器 CSV 的频谱/幅值谱/THD/谐波"；
- "对比一下移动平均/中值/低通滤波前后的 RMS 和噪声"；
- "做 Hilbert 包络谱 / 看调制频率"；
- "转速 1500 rpm 或升速工况下做阶次分析 / 轴次与电频率阶次"；
- "检测电压暂降、暂升、中断事件，阈值和回差可调"；
- 给出含 `time,signal`、`time,ch_a,ch_b` 或 `time,signal,channel` 的 CSV 并询问上述任一项。

不用于 / 非触发边界：
- **电机专属故障诊断**（断条边频、BPFO/BPFI/BSF/FTF、气隙偏心、齿槽/啮合频率、电机诊断报告）：用 `motor-test-diagnostics`，本 Skill 只做通用信号处理，不内置电机故障特征频率或故障打分；
- 电路/控制器/驱动器硬件设计、电力电子拓扑选型；
- 实时采集驱动、硬件仪器控制、传感器标定；
- 认证级电能质量仪（IEC 61000-4-30 Class A 全项）、标准试验签发或设备安全放行；
- 纯算法教学问答、非数值数据（音频/图像/文本）或缺失采样信息的空泛提问。

## 输入格式（CSV）

- 宽表：`time,signal` 或 `time,ch_a,ch_b,...`，除时间列外每列一个通道；
- 长表：`time,signal,channel`（表头也可用中文 `时间,信号,通道`）；
- 无时间列：仅 `signal` 或 `ch_a,ch_b` 列时**必须**用 `--fs` 指定采样率；有时间列时若同时给 `--fs`，二者偏差 >5% 报错；
- 自动识别列名：时间 `time/t/timestamp/sec/时间/时刻`，信号 `signal/value/x/amplitude/信号/幅值/数值`，通道 `channel/ch/chan/通道`，可用 `--time-col/--signal-col/--channel-col` 显式指定；
- 时间列必须严格递增、近似均匀（最大间隔偏差 ≤5%，>1% 仅警告）；数据必须是有限数值；非空、非表头即止；
- 多通道默认逐通道分析，`--channel <名称>` 只分析指定通道。

## 统一命令行

```bash
py -3 <skill-dir>/scripts/signal_analyze.py <子命令> --input data.csv [参数] [--json] [--out-json r.json] [--out-md r.md] [--quiet]
```

公共参数：`--input`、`--fs`、`--time-col`、`--signal-col`、`--channel-col`、`--channel`、`--unit`、`--json`、`--out-json`、`--out-md`、`--quiet`。
不指定 `--json` 时标准输出为中文 Markdown 报告；`--json` 输出结构化 JSON；`--quiet` 不打印标准输出（文件照写）。失败时向 stderr 打印 `错误：...` 并返回非 0（参数/输入错误退出码 2）；带 `--json` 时会同时输出 `{"status":"error","error":"..."}`。

### 1) filter

```bash
py -3 <skill-dir>/scripts/signal_analyze.py filter --input data.csv --method moving-average --window 5
py -3 <skill-dir>/scripts/signal_analyze.py filter --input data.csv --method median --window 5
py -3 <skill-dir>/scripts/signal_analyze.py filter --input data.csv --method lowpass1 --cutoff-hz 30
py -3 <skill-dir>/scripts/signal_analyze.py filter --input data.csv --method butterworth2 --cutoff-hz 30 --fs 1000
```

- `--method`：`moving-average`（居中，边界最近样本钳位，窗长 ≥1）、`median`（居中，窗长须为 ≥3 奇数）、`lowpass1`（阶跃不变一阶低通 `alpha = 1 - exp(-2*pi*fc/fs)`）、`butterworth2`（双线性变换 RBJ biquad，Q=1/√2，输出系数）；
- `--cutoff-hz`：低通必填，要求 `0 < fc < fs/2`；
- 输出 before/after 的 `rms/peak/peak_to_peak/mean/energy/mean_power`、`noise_estimate_rms`（被去除分量 x-y 的 RMS）、`energy_removed_ratio`、`rms_change_db` / `attenuation_db`。

### 2) window

```bash
py -3 <skill-dir>/scripts/signal_analyze.py window --input data.csv --window-type hann --top-k 5 [--include-spectrum]
```

- `--window-type`：`hann` / `hamming` / `blackman` / `flat-top`（对称窗，分母 N-1）；
- 幅度谱：去均值、加窗、单边谱 `2|X[k]|/sum(w)`（直流/偶数长度奈奎斯特点不乘 2）；输出相干增益、ENBW（bins/Hz）、频率分辨率、Top-K 峰（抛物线插值频率）与 SNR。

### 3) fft-harmonics

```bash
py -3 <skill-dir>/scripts/signal_analyze.py fft-harmonics --input data.csv --f0 50 --max-harmonics 10
py -3 <skill-dir>/scripts/signal_analyze.py fft-harmonics --input data.csv   # 自动找主峰作基频
```

- 各次谐波幅值用加窗 DFT 在精确频率 `k*f0` 处估计；`THD = sqrt(sum_{h=2..H} A_h^2) / A_1 * 100%`；
- 谐波次数上限 `H = min(--max-harmonics, 受奈奎斯特上限约束)`，超出部分写入 `warnings`；基波幅值近零或基频高于奈奎斯特一半时 `thd_percent = null` 并告警；
- 自动基频取去线性趋势后除直流外最高谱峰；若谐波幅值大于基波会警告"建议用 --f0 指定"。

### 4) envelope

```bash
py -3 <skill-dir>/scripts/signal_analyze.py envelope --input data.csv --detrend linear --top-k 5 [--band-hz 500,2000] [--edge-trim-frac 0.02]
```

- 先按 `--detrend none|mean|linear`（默认 `linear`）处理，再用 FFT 解析信号法求包络（可选频带在频域带通），包络谱再次去均值、加窗、取 Top-K 峰；
- `--edge-trim-frac` 在包络谱前两端各裁掉该比例样本，用于减轻 FFT 法 Hilbert 边界效应（记录两端约 1%~5% 样本受影响）。

### 5) order

```bash
py -3 <skill-dir>/scripts/signal_analyze.py order --input data.csv --rpm 1500 --max-order 10 --pole-pairs 2
py -3 <skill-dir>/scripts/signal_analyze.py order --input data.csv --rpm-start 1200 --rpm-end 1800 --max-order 10
py -3 <skill-dir>/scripts/signal_analyze.py order --input data.csv --rpm-csv rpm.csv --max-order 10
```

- 转速来源三选一：`--rpm`（固定）、`--rpm-start/--rpm-end`（整段线性斜坡）、`--rpm-csv`（`time,rpm` 两列，线性插值，须覆盖信号时间范围）；
- 由转速曲线积分得转角相位 `theta(t)=∫ rpm(t)/60 dt`，按 `--samples-per-rev`（默认 64，须 > 2×max-order，建议 ≥4×max-order）等转角重采样后做阶次谱，并对整数轴次做加窗 DFT 幅值估计；
- 轴次 = f / f_r（f_r = rpm/60）；给出 `--pole-pairs p` 时附带 `electrical_order = 轴次 / p`；
- 总转数 <1 时告警：阶次分辨率 `1/总转数` 粗于 1 阶，整数阶次幅值仅供参考。

### 6) quality

```bash
py -3 <skill-dir>/scripts/signal_analyze.py quality --input voltage.csv --nominal-rms 230 --rms-window-ms 10
py -3 <skill-dir>/scripts/signal_analyze.py quality --input voltage.csv --nominal-rms 230 --sag-depth 0.15 --swell-rise 0.08 --hysteresis 0.03 --min-duration-ms 20
```

- 居中滑动 RMS（满窗锚定边界），窗长 `--rms-window-ms`（默认 10 ms，约 50 Hz 半周期）；
- 参考 RMS：优先 `--nominal-rms`，否则用记录整体 RMS 并告警；
- 默认口径（相对参考 RMS 的标幺值）：暂降进入 `1 - 0.10 = 0.90`、退出 `0.90 + 0.02 = 0.92`；暂升进入 `1 + 0.10 = 1.10`、退出 `1.10 - 0.02 = 1.08`；暂降事件内最小 RMS `< 0.10 * ref` 归类为 `interruption`；
- 可调参数：`--sag-depth`、`--swell-rise`、`--interruption-level`、`--hysteresis`、`--min-duration-ms`；输出事件区间（起止时间、时长 ms）、最小/平均/最大 RMS、残余电压 pu、深度/上升百分比与事件计数。

## 输出约定（所有子命令）

每个 JSON 结果固定包含：

- `status`（`ok`/`error`）、`tool`、`version`、`subcommand`；
- `inputs`：输入参数回显（文件、CSV 格式、采样率、通道、子命令参数）；
- `units`：各量单位（幅值单位取 `--unit` 或 `input_unit`，频率 Hz，时间 s，阶次 cycles/rev，THD %，残余 pu）；
- `results.channels`：逐通道结果，每项带 `channel` 名称；
- `warnings`：自动基频插值误差、谐波被奈奎斯特截断、时间列轻微不均匀、默认参考电压等提示；
- `assumptions` 与 `limitations`：假设与局限声明（不替代专业仪器/标准试验）。

## 假设与限制（回答时必须转述关键项）

- 全部算法为纯 Python 标准库实现（自研 radix-2 + Bluestein FFT、Hilbert 包络、窗函数与 biquad 滤波），无 numpy 依赖；FFT 结果与直接 DFT 在多组长度上一致；
- 采样近似均匀；未提供时间列时 `--fs` 是唯一时间基准，fs 错误会使全部频率/阶次/时长换算失真；
- 幅值谱按窗和归一化；Flat-top 幅值最准但主瓣最宽，Hann 通用，Blackman 旁瓣最低；幅值与频率精度受记录长度（分辨率 fs/N）限制；
- THD 只含有限次谐波（默认 2..10 次），不含间谐波与噪声，超过 fs/2 的谐波会混叠且未被纳入；与 IEEE 519 等标准比较需对齐次数上限与测量带宽；
- Hilbert 包络受 FFT 周期延拓边界效应影响；包络谱幅值与调制深度的对应依赖载波/调制模型；
- 阶次分析依赖转速曲线准确度与线性插值；总转数不足 1 转时无法可靠分辨 1 阶以内间隔；
- 滤波未做零相位处理，因果滤波存在起始瞬态与相位偏移；
- 电压质量检测不是 IEC 61000-4-30 Class A / IEEE 1159 认证仪器实现，阈值口径为本工具默认约定，可按用户/标准要求覆盖；
- **本工具仅作离线科研与工程辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告或设备放行结论；涉密/受约束数据请先脱敏，不要上传到未授权外部服务。**

## 自检

```bash
py -3 -m unittest discover -s tests -v
```

43 个标准库 unittest 用例：FFT 与直接 DFT 对照、窗函数端点/相干增益、已知频率/幅值恢复、THD 已知值、包络调制频率、滤波器 DC/正弦稳态、恒速/斜坡/转速表阶次、暂降/暂升/中断与回差、宽表/长表/中文表头/无时间列、非法输入与非 0 退出码、JSON/Markdown/quiet 输出。

## 文件结构

| 路径 | 说明 |
|---|---|
| `scripts/signal_analyze.py` | 统一 CLI（六个子命令、CSV 读取、Markdown/JSON 输出） |
| `scripts/dsp_kit.py` | 纯标准库 DSP 核心库（FFT/窗/Hilbert/滤波/阶次/电压事件） |
| `references/methods.md` | 方法说明、公式、口径与出处 |
| `tests/test_signal_analyze.py` | 43 个 unittest 用例（合成信号，自建临时夹具） |
| `README.md` / `LICENSE` | 中文说明 / MIT 许可 |
