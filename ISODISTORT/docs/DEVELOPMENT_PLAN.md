# 当前开发与验证计划

本文件仅维护当前与后续待办；已完成项与实测证据见 [验证报告](BUGFIX_VALIDATION_REPORT.md)，下载动作见 [下载清单](DOWNLOAD_CHECKLIST.md)，任务状态见 [检验清单](manifests/validation_checklist_20261019.json)。

## 当前范围与优先级

当前及后续开发统一聚焦 **ISODISTORT**（仓库部署、打包与分层门禁仅用于保障其入口与依赖合同），按以下顺序推进：

1. 在 Edge 补齐 Domains、Primary order parameters、Modes details、IR matrices、Subgroup tree 五页自动另存验收；其余正式下载按 [下载清单](DOWNLOAD_CHECKLIST.md) 核定范围。
2. 核定 Method 3/4 独立输入、有限界限、daughter 指纹、基矢/原点及匹配合同（禁止从官网结果反推输入或恢复已撤销的闭包种子/checkpoint）。
3. 按隔离流程生成新运行签名，独立计算并冻结本地结果后只读对照官网。
4. 在真实浏览器完成 ISODISTORT 上传、连续动作、下载、取消与关闭验收；GD 接收仅保留为对外接口验收缺口，不安排 GD 改造。

## 待修的程序漏洞

- 在新独立输入上验证 ISO 固定宽度冲突方向的唯一选择器，解歧前保持拒绝。
- 追踪多臂同星分量的可辨识性与精修上下界；针对长晶轴分别验算原子配对、原点、晶胞周期与末位打印误差（详见 [验证报告](BUGFIX_VALIDATION_REPORT.md)）。
- 在主数值比较器中补齐仅应变、无位移的完整判定合同，保留缺表、错表反例。

> 未支持的物理类型、输入域及缺证明能力继续按 `reference_library/coverage.json` 拒绝或标记 `inconclusive`，不得视为已修复。

## 待执行的优化计划

- 扩大已确认候选的逐组导出与跨格式数值复核，验证下游工具（VESTA、IsoVIZ、TOPAS）实际读取。
- 核定正 `nmod` 官网响应与本地公度/谐波实现合同；保留 `nmod=2/3`、真实非公度与多 IR 的能力缺口。
- 为新 LD/Y `nmod=1` 四维超空间结果建立独立比较与导出合同（勿沿用三维 `(SG, basis, origin)` 解析）。
- 完成三晶体、四 Method 的独立科学验证，如实保留 `unsupported/diagnostic/inconclusive`。
- 仅在真实性能基线定位瓶颈后优化会话/运行目录复制成本，且保持事务隔离与数据库完整性。
- 随新增用例扩充模块边界测试与数学反例，禁止恢复已移除旧入口或答案缓存。
