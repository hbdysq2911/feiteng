# 平面双坑压力算子 CUDA 对照

两个脚本使用已接受的平面二维三角网格 case/data 做离线数值核验。只形成自编求解器的变密度压力图并计算矩阵与向量的乘积。没有提取 Fluent 内部压力校正矩阵，不会打开 Fluent 或推进物理时间。每组数据单独指定匹配的 case、data 和新输出文件。

## 准备

- 依赖 Python、NumPy、SciPy、h5py、psutil、NVIDIA 驱动及同项目 `solvers/planar/gpu5`。脚本从自身上一级寻找 gpu5，也可通过 `--planar-root` 指定含有 gpu5 的目录。
- 对应双精度 PathFast1 网格。区域 125 为铜，179、152、206 为流体，出口 40。仅支持此拓扑的非悬挂节点原网和标准 CFF 编号，不支持任意分块或在线 AMR 后的网格。
- 原始工程、矩阵、运行记录及私有初始场均由用户本地提供，不包含在源码中。

```text
python -B pressure_matrix.py step00000104.cas.h5 step00000104.dat.h5 matrix.npz
python -B cuda_probe.py matrix.npz csr.json --format csr --rounds 7 --reps 10
python -B cuda_probe.py matrix.npz ell.json --format ell --rounds 7 --reps 10
```

## 离散与计时

从 case 的每条边计算长度和单元重心到该边的法向距离。密度用 data 中两相密度和汽率线性加权。按 `compatible.Mesh.weights` 的形式，对每条内部边使用 $w=L/(d_i\rho_i+d_j\rho_j)$，将 $+w$ 加入两个对角元，另将 $-w$ 加入两个相邻非对角元。出口边在所属对角元加 $L/(d_i\rho_i)$。输入向量为同档表压值。单独通过逐面通量求和核对组装。

CPU 采用单线程 SciPy CSR 乘法，GPU 使用同项目 gpu5 的 FP64 CSR 和等宽 ELL 乘法，乘法和加法分别舍入。单次同步计时不重复计入上下文、设备分配和拓扑索引，初始化费用单列。每组预热后轮换次序，记录各轮耗时、中位数与第 10、90 百分位，逐值核对 CPU 和 GPU 输出。计时单位为毫秒，倍率为 CPU 中位数除以 GPU 中位数。

| 标识 | 测量内容 |
|---|---|
| cpu、cpu_many | CPU 单次、多次循环每次耗时 |
| gpu_full | 每次上传系数和向量，计算后回读，ELL 包含系数重新排列 |
| gpu_vector | 系数已在显存，每次上传输入向量并回读结果 |
| gpu_sync | 资料均驻留，单次启动和同步 |
| gpu_many | 资料均驻留，多次内核启动后同步，再除以重复次数 |
| gpu_reuse | 上传一次系数和向量，多次内核启动后回读一次结果，再除以重复次数 |

重复启动使用同一输入以测开销，不构成相互依赖的压力迭代。结果不能用作求解器的整步速度预测。设备负载、数据排列、上下文和主机拷贝都会影响测量。移植到目标服务器时应重新计时，比较完整的迭代、收敛和数据交换。
