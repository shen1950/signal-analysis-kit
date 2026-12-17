# 玻尔云端发布回执摘要（signal-analysis-kit）

- 发布通道：ZIP 多文件 Skill 链路（`bohr skills preflight → commit → draft get → publish-check → draft publish → visibility`）
- 云端名称：`signal-analysis-kit`（无同名/近似冲突；发布前 `skills list` 770 项中无 signal 相关名称，`skills search --query signal-analysis-kit` 总数 0）
- 查重后 `skills search` 总数：1（仅本条）
- Skill ID：`2584`
- 版本 ID：`skillver_Wo5q_BT5xZ8PsV4ZatoTT-zg`（标签 `1.0.0`，sourceDraftRevision 1，publishedAt `2026-12-17T18:47:36.082Z`）
- 上传包文件（3 个）：`references/methods.md`、`scripts/dsp_kit.py`、`scripts/signal_analyze.py`；另附 `SKILL.md` 作为 skillContent
- publish-check：`publishable=true`，`fileCount=3`，`totalSizeBytes=117902`，`checksum=ca73aea83d7eb20ccc2bcdfab9d8dbbf08137e14e7315a2fe0d6da8187b2bc79`（sha256-v1）
- 可见性：先 `visibility private`（成功，`{name: signal-analysis-kit, visibility: private}`），再按用户要求尝试 `visibility public`（成功，`{name: signal-analysis-kit, visibility: public}`）
- 发布后复核：`skills detail` 有 `currentPublishedVersionId=skillver_Wo5q_BT5xZ8PsV4ZatoTT-zg`、`scixVisible=false`；`skills versions list` 含该版本；`skills search --query signal-analysis-kit` 命中 1 条
- 说明：`scixVisible` 是科学空间展示开关，与运行可见性 `visibility` 分属两道闸；本次 `visibility=public` 已成功，`scixVisible` 仍为 `false`，如需上科学空间展示需在网页端/相应入口另行开启（待用户操作）

原始 JSON 回执（同目录 `output/cloud/`）：

| 文件 | 内容 |
|---|---|
| `auth-status.json` | 登录态检查（logged_in=true, auth_method=access_key） |
| `preflight.json` | ZIP 预检回执（stagingId `212e6ed2-8459-4f19-a706-a1c2c97a308b`，conflict=null） |
| `commit.json` | 暂存提交回执（id 2584，draftRevision 1） |
| `draft-get.json` | 草稿内容与文件清单 |
| `publish-check.json` | 发布前检查（publishable=true） |
| `publish.json` | 版本发布回执（versionId `skillver_Wo5q_BT5xZ8PsV4ZatoTT-zg`） |
| `visibility-private.json` / `visibility-public.json` | 可见性设置回执 |
| `detail-after.json` / `versions.json` / `list-after.json` / `search-after.json` | 发布后复核 |
