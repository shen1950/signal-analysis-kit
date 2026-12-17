# signal-analysis-kit

通用电气信号分析工具包（适用于 **玻尔·科学空间 / SciX / Bohrium** 与本机 Agent 工作流）：用**纯 Python 标准库、零第三方依赖**对 CSV 宽表/长表多通道信号做滤波效果评估、窗函数与幅度谱、FFT 谐波与 THD、Hilbert 包络谱、阶次分析（固定/斜坡/转速表）和电压暂降/暂升/中断检测，输出带输入参数回显、单位、假设与局限声明的中文报告或结构化 JSON。

> 与 `motor-test-diagnostics` 的分工：后者是**电机专属故障诊断**（断条边频、BPFO/BPFI、气隙偏心、齿槽转矩、候选故障评分与诊断报告）；本工具包是**不限于电机的通用信号处理**，不内置电机故障特征频率或故障结论。仅用于科研与工程辅助分析，不替代专业仪器、标准试验或设备放行结论。

## 功能一览

| 子命令 | 说明 |
|---|---|
| `filter` | 移动平均 / 中值 / 一阶低通 / 二阶 Butterworth biquad 滤波；输出前后 RMS、峰值、峰峰值、均值、能量、被去除分量 RMS（噪声估计）、能量减少比例、RMS 变化 dB |
| `window` | Hann / Hamming / Blackman / Flat-top 对称窗；单边幅度谱、相干增益、ENBW、频率分辨率、Top-K 峰值（抛物线插值） |
| `fft-harmonics` | 指定 `--f0` 或自动主峰基频；在精确谐波频点估计幅值；`THD = sqrt(Σ_{h=2..H} A_h²)/A_1 × 100%`；奈奎斯特截断与低基波告警 |
| `envelope` | 去均值/线性去趋势后 FFT 解析信号法 Hilbert 包络；可选频带带通、两端裁剪；包络谱 Top-K 峰 |
| `order` | 固定转速 `--rpm` / 线性斜坡 `--rpm-start --rpm-end` / 转速表 `--rpm-csv`；等转角重采样 + 阶次谱；轴次与电频率阶次（`--pole-pairs`） |
| `quality` | 居中滑动 RMS + 阈值/回差状态机检测电压暂降 / 暂升 / 中断；事件区间、时长、残压 pu、深度/上升百分比、事件计数 |

公共能力：

- **统一 CLI**：`scripts/signal_analyze.py <子命令>`，所有子命令共享 `--input / --fs / --json / --out-json / --out-md / --quiet`；
- **CSV 宽表/长表/中文表头/无时间列**：宽表 `time,signal[,ch...]`，长表 `time,signal,channel`（或 `时间,信号,通道`），无时间列时用 `--fs`；`--channel` 可选单通道；
- **严格输入校验**：缺失文件、空表、缺列、非数值、NaN/Inf、时间非递增/非均匀（>5% 报错，>1% 警告）、`--fs` 与时间列不一致、参数越界，全部中文报错并返回非 0（退出码 2）；带 `--json` 时同时输出 `{"status":"error",...}`；
- **可溯源输出**：每个结果固定含 `inputs`（参数回显）、`units`、`results.channels`、`warnings`、`assumptions`、`limitations`。

## 目录结构

```text
signal-analysis-kit/
├── SKILL.md                          # Skill 说明（frontmatter 仅 name + 单行 description）
├── README.md                         # 本文件
├── LICENSE                           # MIT
├── .gitignore
├── STATUS.md                         # 项目状态 / 验证记录 / 下一步
├── scripts/
│   ├── signal_analyze.py             # 统一 CLI（六子命令、CSV 读取、Markdown/JSON 渲染）
│   └── dsp_kit.py                    # 纯标准库 DSP 核心库
├── references/
│   └── methods.md                    # 方法、公式、口径与出处
├── tests/
│   └── test_signal_analyze.py        # 43 个标准库 unittest 用例
└── output/                           # 示例输出与发布回执
```

## 快速开始

要求：Python 3.9+（仅标准库）。Windows 可用 `py -3` 代替 `python3`。

```bash
# 1) 滤波与效果指标
py -3 scripts/signal_analyze.py filter --input data.csv --method butterworth2 --cutoff-hz 30 --out-md filter.md

# 2) 窗函数与幅度谱（JSON）
py -3 scripts/signal_analyze.py window --input data.csv --window-type hann --top-k 5 --json

# 3) 谐波与 THD（自动基频）
py -3 scripts/signal_analyze.py fft-harmonics --input data.csv --max-harmonics 10 --out-json thd.json --out-md thd.md

# 4) Hilbert 包络谱
py -3 scripts/signal_analyze.py envelope --input data.csv --detrend linear --band-hz 500,2000 --edge-trim-frac 0.02

# 5) 阶次分析（恒速；升速用 --rpm-start/--rpm-end 或 --rpm-csv）
py -3 scripts/signal_analyze.py order --input data.csv --rpm 1500 --max-order 10 --pole-pairs 2

# 6) 电压暂降/暂升/中断检测
py -3 scripts/signal_analyze.py quality --input voltage.csv --nominal-rms 230 --sag-depth 0.10 --hysteresis 0.02
```

## CSV 输入格式

| 形态 | 表头示例 | 说明 |
|---|---|---|
| 宽表单通道 | `time,signal` | 一对时间/信号列 |
| 宽表多通道 | `time,ch_a,ch_b` | 除时间列外每列一个通道 |
| 长表多通道 | `time,signal,channel` | 按 `channel` 值分组，每组一条时间序列 |
| 中文表头 | `时间,信号` / `时间,信号,通道` | 自动识别 |
| 无时间列 | `signal` 或 `ch_a,ch_b` | 必须提供 `--fs` |

- 自动识别：时间 `time/t/timestamp/sec/时间/时刻`，信号 `signal/value/x/amplitude/信号/幅值/数值`，通道 `channel/ch/chan/通道`，转速表 `time/时间` + `rpm/转速`；也可用 `--time-col / --signal-col / --channel-col` 显式指定；
- 值必须是有限数值；时间列严格递增且近似均匀（相邻间隔相对中位间隔最大偏差 ≤5%，>1% 仅警告）；
- 同时给出时间列与 `--fs` 时二者偏差 >5% 报错；文件编码支持 UTF-8（含 BOM），非 UTF-8 时回退 GB18030/GBK 并告警；
- 时间单位假设为秒；`--unit` 只用于输出幅值单位标注（默认 `input_unit`）。

## 输出结构

JSON 顶层固定字段：

```json
{
  "status": "ok",
  "tool": "signal-analysis-kit",
  "version": "1.0.0",
  "subcommand": "fft-harmonics",
  "inputs": { "input_file": "data.csv", "fs_hz": 1024.0, "channels": ["signal"], "...": "..." },
  "units": { "frequency": "Hz", "amplitude": "input_unit", "thd": "%" },
  "results": { "channels": [ { "channel": "signal", "...": "..." } ] },
  "warnings": [],
  "assumptions": ["..."],
  "limitations": ["...", "本工具为离线数值分析辅助，不替代校准仪器..."]
}
```

- 默认标准输出为中文 Markdown 报告（含输入参数、逐通道表格、警告、假设、局限声明）；
- `--json` 打印 JSON；`--out-json` / `--out-md` 写文件（自动建父目录）；`--quiet` 不打印标准输出；
- 失败时 stderr 打印 `错误：...`，退出码非 0（参数/输入错误为 2）。

## 算法与出处（摘要，详见 `references/methods.md`）

- **FFT**：自研 radix-2 + Bluestein 任意长度实现（Cooley–Tukey 1965；Bluestein 1970；Oppenheim & Schafer）；
- **窗函数**：对称窗分母 `N-1`；Hann/Hamming/Blackman/Flat-top（HFT70，系数同 SciPy `flattop`）；幅度谱 `2|X|/Σw`（Harris 1978；Heinzel 2002）；
- **THD**：`sqrt(Σ_{h=2..H} A_h²)/A_1`，有限谐波次数、不含间谐波/噪声（IEEE 519-2014；IEC 61000-4-7）；
- **Hilbert 包络**：`u[k]` 频域解析信号取模，可选频带；边界约 1%~5% 样本受影响（Marple 1999）；
- **滤波**：居中移动平均（边界钳位）、奇窗口中值、一阶低通阶跃不变 `alpha = 1 - exp(-2π fc/fs)`、二阶 Butterworth 双线性/RBJ biquad（Q=1/√2）；
- **阶次**：转速梯形积分转角、等转角线性重采样、加窗 DFT 精确阶次幅值；轴次 `f/f_r`，电频率阶次 `轴次/p`（Fyfe & Munck 1997）；
- **电压质量**：居中满窗滑动 RMS；暂降进入 `(1-sag_depth)·ref` / 退出 `(1-sag_depth+hysteresis)·ref`，暂升进入 `(1+swell_rise)·ref` / 退出 `(1+swell_rise-hysteresis)·ref`，暂降内最小 RMS `< interruption_level·ref` 判中断；默认 0.90/0.92、1.10/1.08、0.10 pu（IEEE 1159-2019 分档口径；非 IEC 61000-4-30 Class A 认证实现）。

## 假设与限制

1. 采样近似均匀；未提供时间列时 `--fs` 是唯一时间基准，fs 错误会放大到全部频率/阶次/时长换算。
2. 幅值谱按窗和归一化，精度受记录长度（分辨率 `fs/N`）与窗主瓣宽度影响；Flat-top 幅值最准但主瓣最宽。
3. THD 仅统计到上限次数（默认 10，受奈奎斯特约束）；高次谐波落在 `fs/2` 之外会混叠且未纳入；与标准限值比较需对齐次数上限与带宽。
4. FFT 法 Hilbert 包络存在周期延拓边界效应；包络幅值与调制深度的对应依赖载波/调制模型；已知共振频带时用 `--band-hz`。
5. 阶次分析依赖转速曲线精度；线性插值在高阶次有平滑衰减；总转数 <1 转时阶次分辨率粗于 1 阶，会给出警告。
6. 滤波未做零相位处理，因果滤波存在起始瞬态与相位偏移；`energy` 为采样值平方和（单位²），不是物理焦耳。
7. 电压质量检测是阈值+回差状态机的通用辅助，不是认证级电能质量仪；滑动窗会平滑短时事件残压，默认参考 RMS 在记录含事件时会偏离标称值。
8. **所有结果仅为离线分析辅助，不替代校准仪器、专业功率质量分析仪、标准试验报告、设备手册或专家结论；涉密/受约束数据请先脱敏，不要上传到未授权外部服务。**

## 测试

```bash
py -3 -m unittest discover -s tests -v
```

共 43 个用例（标准库 unittest，自建临时 CSV 夹具，不依赖外部数据），覆盖：

- 核心库：FFT 与直接 DFT 对照（非 2 的幂）、逆变换往返、窗函数端点/中心/相干增益、移动平均 DC 与正弦衰减公式、中值滤波去脉冲、一阶低通/Butterworth 的 DC 与正弦稳态增益、单频幅值恢复、Hilbert 包络（AM）、阶次相位积分与重采样、滑动 RMS 半周期精确性、阈值/回差/中断状态机；
- CLI：宽表多通道与 `--channel`、四种窗幅值恢复、`--include-spectrum`、四类滤波与效果指标、非法滤波参数、谐波幅值与已知 THD（11.1803%）、指定/自动基频、纯正弦 THD≈0、零信号报错、包络调制频率/去趋势/裁剪/频带与非法频带、恒速/斜坡/转速表阶次与极对数、阶次参数校验、暂降/暂升/中断检出与时间/残压、可调阈值与最短时长、回差防抖（2 事件合并为 1）、默认参考 RMS 警告与阈值校验、长表/中文表头/无时间列、13 类非法输入与退出码、输出标志位（json/md/quiet）、六子命令输出结构、`--help`。

## 安装到玻尔（Bohrium / SciX）本地客户端

把本目录（至少 `SKILL.md`、`scripts/`、`references/`）复制到玻尔客户端 skills 扫描根目录下，目录名保持 `signal-analysis-kit`，例如：

```text
~/.bohrium/skills/signal-analysis-kit/
```

安装后用 `py -3 ~/.bohrium/skills/signal-analysis-kit/scripts/signal_analyze.py --help` 自检；也可直接用仓库内脚本路径运行。

## 许可与致谢

- 许可：MIT（见 `LICENSE`）。
- 出处说明：FFT/Hilbert/窗函数的设计思路参考了同一作者以 MIT 许可发布的 `motor-test-diagnostics` 项目中的 `dsp_core.py`（作者自研，非第三方代码）；本仓库为独立、通用的重新实现，仅依赖 Python 标准库。
