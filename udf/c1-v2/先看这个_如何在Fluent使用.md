# 这是实际的Fluent UDF源文件包

新增配套文档：[主要物理过程](主要物理过程_快速说明.md)、[公式、算法与参数说明](公式与算法说明.md)。这两份按本包实际 C1 源码编写，不把尚未实现的沿壁输运/补液当成现有功能。

你要使用的是下面各目录内的 **`.c`文件**，不是Python参考程序，也不是原生交换coupon。每份C已包含配置、物理公式、并行通信、缓存和挂接函数；**每个库只编译选中的一份C**，不把12份一起加入。

## 1. 选哪一份

| 几何 | Lee＋微液层 | IHF＋微液层 | Tanasawa＋微液层 | Schrage＋微液层 |
|---|---|---|---|---|
| 单坑轴对称 | `axisymmetric/lee_ml.c` | `axisymmetric/ihf_ml.c` | `axisymmetric/tanasawa_ml.c` | `axisymmetric/schrage_ml.c` |
| 平面2D多坑 | `planar/lee_ml.c` | `planar/ihf_ml.c` | `planar/tanasawa_ml.c` | `planar/schrage_ml.c` |
| 真正3D | `three_dimensional/lee_ml.c` | `three_dimensional/ihf_ml.c` | `three_dimensional/tanasawa_ml.c` | `three_dimensional/schrage_ml.c` |

三维源文件可以编译，但你还没有提供真实3D区域编号，因此必须先填写文件头的wall/shadow/pit数组、将 `PM_CONFIG_CONFIRMED` 改为1，才能start；不能复制二维编号假装匹配。

## 2. “只在气液界面发生”已经落实在哪里

四个宏观相变模型共用同一判定：

```c
static int pm_macro_interface_active(double av, double grad)
{
    return pm_finite(av) && pm_finite(grad)
        && av > PM_ALPHA_MIN && av < PM_ALPHA_MAX
        && grad > PM_INTERFACE_GRAD_MIN;
}
```

默认 `0.01 < alpha_v < 0.99` 且 `|grad(alpha_v)| > 1 m^-1` 才允许宏观相变。其它单元宏观源为0。它是有限网格里的**界面单元带**，不是精确零厚度界面，仍需网格敏感性检验。

- Lee原式已经是kg/(m³·s)体积源，用上面的判定限制位置即可；直接再乘单位为1/m的梯度会改变单位。界面定位不等于必须乘梯度。
- Tanasawa、Schrage先给出kg/(m²·s)的界面通量，需要乘界面面积密度，才成为kg/(m³·s)体积源，因此它们代码里有 `|grad(alpha)|`。
- IHF已有体积源形式，不再额外乘一次梯度。
- 微液层是未解析的壁面薄膜—蒸汽界面，源项映射到有膜库存的壁邻单元；它不是纯液主体随处蒸发，也不要求该单元恰好落在alpha=0.5线上。

## 3. 这版改了什么、没有改什么

以此前实际使用的 `BOILING_ML_FINAL_2026-10-21` C代码为基础，**保留四模型物理公式和现有微液层算法**。新增明确的公共界面判定函数与gross蒸发/冷凝统计。不是重新把Python原型包装成“可用UDF”。

现有膜算法包括扫过留膜、Landau–Levich型初膜厚、导热/界面热阻蒸发、耗尽、复湿归还和库存协调。它**尚未变成完整的沿壁输运、弯月面补液、毛细回流PDE求解器**。原有`transportUntag`限制与警告保留，不宣称不足1%的问题已修好，也不人为把比例调高。

本包是实际C源码交付＋界面约束核对＋统计修正，不是新独立膜储库的已验收生产实现。

## 4. Fluent挂接：以轴对称Lee为例

1. 使用2D、Axisymmetric、Double Precision。液相索引0、汽相索引1；不要套用上一原生coupon的相序。
2. 分配 **64个全局UDM**。在当前并行核数下，把 `axisymmetric/lee_ml.c` 单独加入新库，例如 `INT_LEE_AXI`，Build成功后Load。
3. 确认质量传递只保留一条液0→汽1的UDF机制，不再叠加内置Lee。所有位置必须选同一个新库。

| Fluent位置 | 轴对称Lee函数 |
|---|---|
| Function Hooks → Adjust | `pmf_lee_axi_update` |
| Function Hooks → Execute At End | `pmf_lee_axi_commit` |
| 相间液0→汽1质量传递 | `pmf_lee_axi_transfer` |
| 相关流体混合相区及铜区 Energy Source | `pmf_lee_axi_heat` |
| 配置的流体侧换热壁面Heat Flux | `pmf_lee_axi_zero_heat_fluid` |
| 对应铜侧shadow Heat Flux | `pmf_lee_axi_zero_heat_solid` |
| 新算例初始化/patch完成后Execute On Demand | `pmf_lee_axi_start` |
| 读取兼容完整case/data后Execute On Demand | `pmf_lee_axi_resume` |
| 暂停时查看报告 | `pmf_lee_axi_report` |

壁面零热流profile只用于替代原生壁面换热通路，真实交换由配对体积热源实现；**不要挂到外部加热面、Axis或出口上**。不要同时保留另一套壁面/相变换热源。

其它模型按相同前缀替换：`pmf_tanasawa_axi_`、`pmf_ihf_axi_`、`pmf_schrage_axi_`。平面后缀为 `2d`，3D为 `3d`；完整函数名可在选中C文件末尾查到。

新算例：初始化、patch、设好dt后执行start，再试算10—20步检查源项/温度/膜库存。续算：先重新读取接受步的完整case/data，设好dt，再resume；不要对已有结果执行start来“修复历史”。

## 5. 当前二维编号和参数位置

文件最上面即可修改，不需找到嵌入内核深处：

| 项目 | 单坑轴对称 | 平面双坑 |
|---|---|---|
| 流体侧壁面 | 40、37 | 62、1、2 |
| 对应shadow | 4、5 | 5、6、7 |
| 凹坑流体区域 | 84 | 179、152 |
| 相索引 | liquid=0、vapor=1 | liquid=0、vapor=1 |
| UDM | 64 | 64 |

换成不同网格case时必须核对真实编号；同一个case只换相变公式时，不因模型名称改变就盲目改ID。

参数：Lee蒸发为 `PM_LEE_FE=100`、冷凝为 `PM_LEE_FC=100`，单位s⁻¹；Tanasawa/Schrage主要动力学参数为 `PM_ACCOMMODATION=0.0345`，也影响膜热阻；IHF为 `PM_IHF_CL/CV`。这些保留原基线，不是经你的实验标定的唯一物性。

## 6. 报告怎么读

- `[PM] macro` 仍是带符号净宏观源，不把冷凝当正蒸发。
- 新增 `[PM GROSS] macro_evap / macro_cond / film_evap / film_fraction_gross`，其中冷凝单独列为正的绝对量；比例为膜蒸发/(宏观正蒸发＋膜蒸发)。`0.00412`即0.412%。
- `cache_step/cache_end_t/source_state` 区分接受步源和启动预测/试算源；start/resume后尚未推进时不能把预测率当已接受的结果。
- `[PM SEGMENT]` 是本次成功start/resume以来的接受步累计。**只在RAM保存，读data后resume会重新开始累计，不冒充跨存档的完整气泡周期。**没有正蒸发时输出undefined，不假填0。

## 7. 旧历史与验证限制

12份主线保留原最终版的历史签名与物理配置指纹；同一模型、几何、ID和参数且完整面历史匹配才允许resume。旧R2/R3的Lee签名3001不能切到主线续算；该类旧数据继续使用保留的 `compatibility/lee_axisymmetric_restart.c`，其函数仍为 `lee_rfix_*`。

代码已做离线源契约和模拟头对象编译检查，记录见validation；**本地没有Fluent，因此不声称已在你的2025R1服务器完成Build、并行运行或物理验收**。模拟编译通过与真实短算通过是两回事。
