# 二维平面双凹坑内迭代与局部加密试验

研究分支，适用 Fluent 2025 R1、Windows 单机 2ddp、72 个全局 UDM。两套基准几何、网格和预热档分别独立，不能交叉使用。保留原有的 Tanasawa 直接界面格温度、固定饱和温度、独立 Landau–Levich 微液层、壁面配对、拒步与已接受时钟。这里没有发布商用组件、原始网格、预热档、监测结果或二进制库。

### 变更与限制

- 用 `udf/export.py` 按版本索引导出 `doublepit-r1-planar-2mm-jac12` 或 `doublepit-r1-planar-3mm-jac12` 的整套源码。两者沿用相应 fast1 的头文件、配置和编译逻辑。切换分支请使用单独副本并重编 host 与 node，检查实际 DLL 指纹。沿用兼容的闭合与历史编号，不能凭编号判定具体的 DLL。
- 对混合流体单元，宏观质量率为 K(T−Ts) a，其中 a 为 PLIC 界面长度乘以非膜占时比，再除以平面单元面积，取 UDM65。局部耦合残差近似对角线增加 −hfg K a，单位 W/(m³·K)。仅用于能量方程迭代更新，不向右端返回第二份宏观潜热。不更改液汽质量率、相变面积或微液层。跳过冻结预测器、固体、无界面单元和非所有者。
- 这是对总耦合残差的近似，不是单个 DEFINE_SOURCE 返回值的精确导数。相间传递焓仍由 Fluent 处理。局部冻结 K、界面几何与覆盖时间，忽略跨单元耦合。有限步下的结果必须与相同输入、同物理时间的基准及更严收敛对照，不能推定逐位相同。修改松弛因子和改变对角线的影响应分开解读。
- `amr/` 有独立的原生网格切换试验和依赖说明。GPU 和聚合测试见 `solvers/planar/gpu_probe/` 与 `solvers/planar/aggregates/`。这些子试验未替换生产求解器。

### 重复短窗试验

需要原有私有 PathFast1 计算包和配套 Python 3.11 环境，含 PyFluent、h5py、numpy、psutil、Pillow。工作根下准备 src/stage11/P2、P3 为原包，src/stage12/J2、J3 为相应重编副本，更新 `fingerprints.json`。把本目录的 Python 文件放在 src/stage12 下，创建独立空目录 runs/stage12、validation/stage12。J 组必须同时匹配源码、DLL、算例组别与输入指纹。保留四态预热和原挂接，工作根与运行档各自隔离。

以下为有人值守的本地自动化四步测试。会直接启动隐式窗口求解，不用于启动生产长算。在 src/stage12 运行，每组从同一预热植核档独立恢复。重复试验用新的目录或不同后缀，例如 `base-r2`。另一间距把 2 换为 3。日志含实际参数回读，失败步不用于计速。

~~~text
python -B pool.py 2 base energy both refplus
python -B pool.py 2 jac jstrict
python -B metrics.py 2 jac base
python -B metrics.py 2 base refplus
python -B metrics.py 2 jac refplus
~~~

同一调用中的各测试必须共享 UDF 分支。测试仅限已确认的平面算例。比较第 101 至 104 步的迭代、归档和配对档读回，检查当前与原始质量率、压力、速度、汽率、温度和壁面数据。预热和启动时间单列在运行日志中或沿用原包证据。未经历成膜、干涸、并合、上浮和脱离的短窗不能替代全周期验收。
