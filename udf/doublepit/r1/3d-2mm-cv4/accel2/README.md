# CV4 Accel2 · 三维双凹坑

以 udf/export.py 导出 doublepit-r1-3d-2mm-cv4-accel2。使用 Windows 单机 Fluent 2025 R1 3ddp，72 个全局 UDM。构建脚本和未修改的头文件依照 versions.json 复用。模型为双坑间距 2 mm、静态网格、界面格 Tanasawa 和独立 Landau–Levich 膜。

相对 Accel1，按进程分配界面几何任务，按顺序使用合并后的面积，检查排序和首次命中。配对搜索保留原容差与唯一性。控制器在创建共享段后调用 dp_arm_capture，由步末提交函数完成采集。控制器必须与本版库同时升级。物理与挂接说明、换算例、服务器实测流程见 controller 下的 Markdown。

本目录仅收录工程源码。依赖便携运行时、相符的初始场、基准双档及封装指纹，仓库不含商业软件、求解库和算例数据。百步独立测试校验固定参考双档的摘要，不能自行替换或用作生产续算。