# 凹坑沸腾仿真 · feiteng

本仓库记录沸腾相变 UDF 与自编有限体积求解器的关键版本。优先从 [UDF 索引](udf/README.md) 选择几何、相变模型和膜历史格式。

| 用途 | 源码入口 |
|---|---|
| 单坑轴对称 Tanasawa，界面单元温度、独立微液层和外部自适应步长 | [B6](udf/axisymmetric/b6-tanasawa/model.c) |
| 轴对称物理对照 | [B24 Lee](udf/axisymmetric/b24-lee/model.c) 和 [B24 Tanasawa](udf/axisymmetric/b24-tanasawa/model.c) |
| B24 单坑手动设置与快速 PISO | [操作手册](udf/axisymmetric/b24-standalone/B24_manual.md) · [下载 Lee 与 Tanasawa 独立源码包](https://github.com/hbdysq2911/feiteng/raw/refs/heads/main/udf/axisymmetric/b24-standalone/B24_Standalone_UDF.zip) |
| Lee 表面模型和早期 Tanasawa | [Lee Surface B](udf/axisymmetric/lee-surface-b/model.c) 和 [Tanasawa GUI](udf/axisymmetric/tanasawa-gui/model.c) |
| 轴对称、二维平面、三维模板的四种相变模型 | [10 月 27 日 C1 v2](udf/c1-v2/) |
| 早期六组工况及配套区域设置 | [批量对照](udf/batch/) |
| 双凹坑平面计算和时间并行研究 | [平面程序](solvers/planar/) |
| 笛卡尔三维双凹坑示例 | [三维程序](solvers/three_d/) |

## 取出完整 UDF

下列命令从仓库根目录执行，使用 Python 3.10 或以上版本。第一条核验全部来源，后两条可分别导出独立版本。导出目标需为新目录。

```shell
python -B udf/export.py
python -B udf/export.py b6-tanasawa export-b6
python -B udf/export.py b24-lee export-lee
```

单个 model.c 可能依赖版本专属头文件和编译宏。请按 [版本清单](udf/versions.json) 成套导出。不同版本的壁面历史、区域 ID、模型配置和续算前提可能不同。运行前应按目标 case 核对，再完成短算、写档及重启一致性测试。

## 自编求解器

本地开发环境使用 Python 3.14。每个目录有独立的 requirements.txt。三维示例可自行生成测试网格，在 solvers/three_d 目录执行 `python -B verify3.py`。平面程序需另备与发布版配套的 planar.npz、seeds.npz，放在 solvers/planar 内后执行 `python -B qa6.py`。时间并行粗预测仅供短窗研究，跨界面变化须独立复核压力场。详见 [计算说明](solvers/README.md)。

## 版本边界

仅跟踪项目源码、模型说明和必要配置。Fluent 安装、原始网格、case/data 配对、第三方运行时、实验数据、内部验证记录和计算结果单独管理。源码哈希可核对版本，不能代替目标工况的物理验证。专用读档分支不用于任意初始条件。
