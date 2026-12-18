# 序参量、设置与子群相等的原生调用核查

目标为 vendor/isobyu/iso，Linux x86-64 ELF。文件与 CRIS 的通用 ISO 程序指纹分别复核，均为
242b2c6ef93b00007d580eef27a4540018d94467e52e9a0cb81c4c835b37ddc8。用 REA 绑定文件并对下列四个符号单独反汇编，核读直接调用点。
[机器记录](field-calls-20261218.json) 给出地址、被调符号、Evidence ID 及本机证据包指纹。
本地 process/followup/field-check-20261217.json 保存六条原始观测，大小 370313 字节。
原始二进制和旧反编译包保持只读。日期按香港时间记录，证据文件名沿用开始日。

|入口|观察到的调用指令|可检验的问题|
|---|---|---|
|orderparam_to_subgroup_，0x49e2bd|0x49e392 newlat_order_，0x49e49c orderparam_check_，0x49e505 get_irreps_，0x49e661 matinv_|平移核和固定向量要分别验证。|
|subgroup_to_orderparam_，0x4a4f40|0x4a5167 xrowop2_，0x4a525e get_irreps_|反向求解保留独立约束，再回查母群中遗漏的稳定元素。|
|same_subgroup_，0x4a278f|0x4a27df、0x4a27ea ndet_，0x4a2819 matinv_，0x4a28a3、0x4a28ef map_subgroup2_，0x4a2933 vsub_|指数相同不足以证明相同。比较平移格与全部仿射陪集。|
|subgroup_change_setting_，0x4a400d|0x4a4136、0x4a4222、0x4a42d4 trans4_，0x4a4373 matinv4_|同时运输旋转、平移、胞基和原点。|

第一、二列是指令证据。第三列是本项目提出并独立验证的数学要求，不能由符号名称推出原版公式、变量含义或容差。
静态检查没有证明所有分支均可达，也没有证明原版具备新的 FIELD 命令。已有的
[Hall 调用证据](../重建/验证/标准群型/REA_EVIDENCE.md) 和
[本次同输入复验](../重建/验证/晶体组合/REPORT.md) 分开保存。
