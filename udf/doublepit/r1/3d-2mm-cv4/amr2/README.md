# 三维 2 mm 双凹坑 · CV4 AMR2

用仓库根目录的 python -B udf/export.py doublepit-r1-3d-2mm-cv4-amr2 TARGET 导出 Windows Fluent 2025 R1 三维双精度 UDF 及依赖。不要单独编译 model.c。采用 72 个全局 UDM，保持 Tanasawa、独立 Landau–Levich 膜和液相区自适应网格。

常规分支采用 150 ns 上限，24 个求解进程为服务器预设。正算由 GUI 人工确认。controller 中是相对同级 amr1/controller 的覆盖文件，未变化的 Python 辅助模块和命令脚本沿用原版。仓库不含商用库、初场、原始网格、专用便携环境、运行日志或整包校验清单。测速需要单独的同起点档案和配套试验库，不能用其他模型替换。

## 复现代码差异

1. 用 udf/export.py 导出 doublepit-r1-3d-2mm-cv4-amr1 后，运行 python -B experiments/derive.py AMR1_EXPORT/source NEW_SOURCE。默认生成的九个文件与 AMR2 正式导出一致。加 --mode compute 得到保留原通信的计算优化组。--before-guard 用于追溯加统一错误检查前的计时源码。
2. --ns 用于独立时间步研究。同步修改控制器的恢复上限、AMR 前置距离中的时间上限、测速检查及重建配置。--trial-end 只用于截到相同绝对时间的实验，不用于连续求解。试验库、主库、控制器、读档指纹需成套使用。
3. 直接用 python -B experiments/comm.py 可在离线布局检查阻塞通信次序和内容。不代表特定 MPI 实现的性能。控制器对照入口和物理处理详见 controller/AMR2.md、物理与数值处理.md 和使用说明.md。

初期小窗口不能验收气泡并合、脱离、压力峰值或整段时间精度。24 进程服务器尚需实测。
