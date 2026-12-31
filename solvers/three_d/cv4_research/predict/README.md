# CV4 时间并行粗预测离线对照

仅处理既有工况记录，程序不会启动 Fluent，也不写回求解状态。环境为 Python 3.11 以上和 NumPy。控制 BLAS/OMP 单线程，在 Windows 上降低当前进程优先级。从本目录运行，使用新的输出目录以保留之前的试验。

```powershell
python -B -X utf8 cv4_predict.py --server "服务器监测表路径" --local "本机stage8/direct目录" --out "新试验目录"
python -B -X utf8 validate_predict.py --server "服务器监测表路径" --local "本机stage8/direct目录" --out "新试验目录"
```

服务器监测表需含 126–223 步，本机目录需含 monitor.csv、grids 和 wall 的 135–200 步数据，所选时段原生时间步长均为 150 ns。训练和留出分段写在脚本 main，不能用于其他时间线的直接复算。报告的训练、推理用时只适用于离线算子。输出中的逐步时序、指纹及原始数据不对外发布。
