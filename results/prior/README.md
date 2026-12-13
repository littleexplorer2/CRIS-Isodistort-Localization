# 上一轮保留的核心结果

此目录保留上一轮经独立核验的科学结果与静态覆盖摘要。摘要记录旧分析的历史范围，当前函数归档使用本轮独立生成的代码。[历史静态覆盖摘要](elf-coverage.json)

保留的可运行审计来自发布检出 38e1ced。对应的有限结果包括 230 个空间群入口和 2,609 条选定记录、8 组非 Γ 固定子空间案例以及 3 组畴分类和 5 组子群等价案例。两项基方向诊断仍有差异。逐项模式与公式、使用范围及容差见原报告。[有限晶体学核查](docs/RESEARCH_RESULTS.md)

在本目录可用 Python 执行发布版的 19 项合成测试。[原始包指纹](source-manifest.json)

~~~powershell
python -B -m unittest discover -s tests -p 'test_*.py'
~~~

BYU 提供 Linux 发行包和手册。手册的科研引用要求仍适用。[Linux 发行说明](https://iso.byu.edu/isolinux.php) · [ISOTROPY 用户手册](https://iso.byu.edu/isotropy_doc.php)
