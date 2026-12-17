# signal-analysis-kit 项目状态

## 目标

开发并发布「电气信号通用分析」Skill（规范名 `signal-analysis-kit`）：不限于电机诊断的通用电气信号处理工具包，纯 Python 标准库、零第三方依赖；覆盖 `filter / window / fft-harmonics / envelope / order / quality` 六个子命令，统一 CLI，带输入回显、单位、假设与局限声明；完成测试、体检、本地安装、GitHub 公开仓库与玻尔云端发布。

## 当前状态（2026-12-18）

| 项 | 状态 | 证据 |
|---|---|---|
| 核心库与 CLI | 完成 | `scripts/dsp_kit.py`（纯标准库 FFT/窗/Hilbert/滤波/阶次/电压事件）、`scripts/signal_analyze.py`（六子命令、宽/长表 CSV、中文报错、JSON/Markdown 输出） |
| 单元测试 | 43 个用例全绿（约 13 s） | `py -3 -B -m unittest discover -s tests -v` → `Ran 43 tests ... OK`；测试自建临时合成 CSV 夹具 |
| Skill 体检（项目目录） | error 0 / warn 2 / info 2（PASS） | `output`、`_scratch` 属工作目录（CLOUD003，上云暂存包已剔除）；PY003 为 `dsp_kit.py` 库模块无 argparse；TEST001 为有意保留的测试提示；报告在 `_scratch/2026-12-18/lint/lint-report.json` |
| Skill 体检（干净上云暂存包） | error 0 / warn 0 / info 1（PASS） | `_scratch/cloud-stage/signal-analysis-kit`（仅 SKILL.md + scripts + references）；报告在 `_scratch/2026-12-18/lint/staging-lint-report.{json,md}` |
| 安装到玻尔本地客户端 | 完成并 sha256 校验一致 | `~/.bohrium/skills/signal-analysis-kit/{SKILL.md,scripts/,references/}`；回执 `output/install-receipt.json` |
| GitHub 公开仓库 | 已创建并推送 main | `https://github.com/shen1950/signal-analysis-kit`（HTTP 201，public，main 已推送；回执 `output/github-result.json`） |
| 玻尔云端发布 | 已发布版本 v1.0.0；visibility 先 private 后 public 均成功 | Skill ID `2584`；versionId `skillver_Wo5q_BT5xZ8PsV4ZatoTT-zg`；回执 `output/cloud/*` 与 `output/cloud/publish-summary.md` |
| 示例输出 | 6 个子命令示例 JSON/Markdown | `output/examples/` |

### 六子命令速查

```bash
py -3 scripts/signal_analyze.py filter        --input data.csv --method butterworth2 --cutoff-hz 30
py -3 scripts/signal_analyze.py window        --input data.csv --window-type hann --top-k 5
py -3 scripts/signal_analyze.py fft-harmonics --input data.csv --f0 50 --max-harmonics 10
py -3 scripts/signal_analyze.py envelope      --input data.csv --detrend linear --band-hz 500,2000
py -3 scripts/signal_analyze.py order         --input data.csv --rpm 1500 --max-order 10 --pole-pairs 2
py -3 scripts/signal_analyze.py quality       --input voltage.csv --nominal-rms 230
```

## 下一步 / 待用户事项

1. **scixVisible 科学空间展示开关**：`visibility=public` 已成功，但 `detail` 中 `scixVisible=false`；如需在科学空间展示页露出，需用户在玻尔网页端或个人设置中开启（与运行可见性分属两道闸）。
2. **公开可见性复核**：`bohr skills visibility ... --visibility public` 回执 `ok=true`；如平台对 public 有后续人工审核或展示延迟，以网页端实际显示为准。
3. 后续迭代（可选）：如需支持多通道对比图、更大记录加速（仍保持纯标准库）、阶次谱插值/细化、更多窗函数或标准口径预设，可在新版本中追加并重新走 preflight → commit → publish。
4. 工作区内协作：本目录已写 dispatch 共享记忆（#1262）；其他项目未改动。

## 已知坑 / 设计说明

- **FFT 谐波边界**：`k*f0` 极接近奈奎斯特频率时单边幅值归一化有歧义，`fft-harmonics` 严格排除接近/超过 `fs/2` 的谐波并告警；自动基频的抛物线插值存在分辨率级误差，会在 `warnings` 中说明。
- **滑动 RMS 边界**：窗口不满时（靠近记录两端）会高估正弦 RMS；实现改为始终取满窗并锚定边界，避免记录末尾出现虚假暂升事件；代价是事件起止时间误差最多约半个窗长。
- **电压事件状态机**：退出旧事件的同一样本允许立即进入另一类事件（如暂降直接跳变到暂升）；暂降事件内最小 RMS 低于中断阈值时归类为 `interruption`，不再重复计为暂降。
- **包络边界效应**：FFT 法 Hilbert 在记录两端约 1%~5% 样本有边界振荡，`envelope` 提供 `--edge-trim-frac` 裁剪并在局限中声明。
- **CSV 解码**：优先 UTF-8（含 BOM），失败回退 GB18030/GBK 并告警；时间列必须严格递增，间隔相对中位间隔偏差 >5% 报错、>1% 警告；同时给 `--fs` 与时间列时偏差 >5% 报错。
- **Git 身份**：本机 gitconfig 仅有 `user.email`、无 `user.name`；提交时用 `git -c user.name=shen1950 commit` 临时指定，未改全局配置；凭据通过 git credential helper 读取，未写入任何文件或日志。
- **`.bohrium` 目录**：实测为 C 盘真实目录而非 Junction（`os.lstat` `st_file_attributes & 0x400 == 0`），按规则只新增了 `skills/signal-analysis-kit/`，未改动其他内容。
- **测试夹具时间精度**：夹具 CSV 时间列用 12 位小数，避免 `1/2048` 等二进制小数的十进制截断导致推断采样率偏移。

## 关键文件

| 路径 | 说明 |
|---|---|
| `SKILL.md` | Skill 入口（frontmatter 仅 name + 单行 description，含触发边界与 `motor-test-diagnostics` 分工） |
| `README.md` | 中文使用说明、输入格式、输出结构、算法出处、假设与限制 |
| `references/methods.md` | 公式、口径、参数约束与文献/标准出处 |
| `scripts/signal_analyze.py` | 统一 CLI（六子命令） |
| `scripts/dsp_kit.py` | 纯标准库 DSP 核心库 |
| `tests/test_signal_analyze.py` | 43 个 unittest 用例 |
| `output/examples/` | 六个子命令示例报告（JSON + Markdown） |
| `output/cloud/` | 玻尔发布全部回执与摘要 |
| `output/install-receipt.json` | 本地安装 sha256 校验回执 |
| `output/github-result.json` | GitHub 仓库创建回执 |
