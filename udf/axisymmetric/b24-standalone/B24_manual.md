# B24 快速 PISO 与微液层 UDF 独立设置

适用 Windows 64 位、Fluent 2025 R1、双精度 2ddp、二维轴对称单凹坑。对应 B24 常规包的气核外缘自适应 Lee B 与局部热流 Tanasawa。平面、三维、多凹坑、B6 以及 ReplayBoth 另有配置。以下区域编号只对这套原网格有效。

## 1　先选你要做的事

| 目标 | 复制内容 | 如何操作 |
|---|---|---|
| 已有能正常运行的 case，只想用快速 PISO | **零文件** | 看第 2 节，保留现有 UDF、物理模型、步长、挂接和膜历史 |
| 在原算例中手动点 Calculate，并保留原气核、初始化、壁面同步和 Lee 网格调度 | 完整解压对应的原 B24 大包 | `START_FLUENT.cmd`，等准备结束，手动改第 2 节三项值。已有存档则用 `RESUME_FLUENT.cmd`，参考第 7 节 |
| 在自己的匹配网格上手动编译微液层模型 | 本压缩包内 `Lee/` 或 `Tanasawa/` 下 7 个文件，二选一 | 看第 3–10 节。需要自己提供匹配的 case、材料、预热场及初始气核 |
| 需要分块控制、成对存档或脱离停止 | 使用对应的原 B24 完整包 | `b24_local.cmd` 或 `b24_server.cmd` 已传入 `--fast-piso`，不要重复 start/初始化 |

**最少操作**　若只调快速 PISO，已有 PISO 的算例只改 3 个松弛因子。无须加载本目录的源码、分配额外 UDM 或重新初始化。若已有其他 UDF，不要卸掉该算例原本依赖的库。

## 2　Fluent 中手动设置快速 PISO

1. 打开 **求解 → 方法（Solution → Methods）**，在压力–速度耦合的 Scheme 中选 **PISO**。本包使用普通瞬态内迭代，NITA 关闭。
2. 对齐本包时，Neighbor Correction 设 **2**，Skewness Correction 设 **1**，Skewness–Neighbor Coupling 勾选。这些是 B24 两组对照共有的基础设置。
3. 在 **求解 → 控制（Solution → Controls）→ 松弛因子（Under-Relaxation Factors）** 修改下表三项。原值是 B24 脚本写入的基线值，其他 case 可能不同。建议先记下自己算例的原值。

| Fluent 字段 | PyFluent 键 | B24 原松弛 | 快速 PISO |
|---|---|---:|---:|
| 压力 Pressure | `pressure` | 0.25 | **0.60** |
| 动量 Momentum | `mom` | 0.50 | **0.70** |
| 能量 Energy | `temperature` | 0.35 | **0.50** |

4. 保持其余松弛因子、物理时间步及收敛标准不变。B24 试验中连续性判据为 `1e-4`，X/Y 速度 `1e-3`，能量 `1e-6`，每步上限 50 次。不要同时放松残差标准或放大步长。只调这三项不需要执行 `retime`。
5. 先做 10–20 步同档对照，检查是否每步收敛、最小绝对压力、汽体积增量、膜累计蒸发量及界面形态。若反复达到迭代上限、压力骤跌或界面异常，从相同的有效存档恢复原松弛。该组合在 B24 做过短窗对照，不能保证任意几何都更快。

**原包入口**　如另有完整包，两个模型的相对目录为 `Bubble24_20261218/Lee/` 和 `Bubble24_20261218/Tanasawa/`。i7-12700F 对照使用 4 个进程绑定不同 P 核，服务器默认 8 进程。完整包的 `b24_local.cmd` / `b24_server.cmd` 不带参数时默认仅试跑 16 步，固定步长，不自动重试。自动变步长和重试还要分别指定 `--adaptive`、`--retries` 等选项，见原包 `B24.md`。GUI 入口读取包内 `config.json`，不要把启动器和独立手工设置重复执行。

原完整包中，两版 `b24.py` 的 `setup()` 第 93–97 行写入快速值。`solver/run_portable.py` 先写入基线值。因此使用手动 GUI 入口时，等启动器准备完再调。重新通过 GUI 启动器读档后需要重新核对松弛值。自动控制器回退重试时可主动恢复原松弛。单独运行 `b24.py` 依赖完整包。

[Fluent 2025 R1 多相流求解策略，26.8.2.1.6](https://ansyshelp.ansys.com/public/views/secured/corp/v251/en/flu_ug/flu_ug_sec_multiphase_solution.html) 说明了瞬态 PISO 与松弛因子的关系。0.60、0.70、0.50 是本项目的对照值。

## 3　单独编译时复制哪些文件

本手册配套 ZIP 中 `Lee` 和 `Tanasawa` 两个子目录各含一套未改动的原始源码，分别来自原包 `solver/udf/source/`。同一 case 只选其中一个目录。两套函数的名字相同，不能把两份 `model.c` 一起编译或把两个库混挂。

| 加到哪里 | 文件名 | 作用 |
|---|---|---|
| Source Files | `model.c` | 宏观相变、壁面膜历史、质量与能量回调、步末提交、轴线检查 |
| Source Files | `axi_harness_sync.c` | 并行存档前同步面 UDM |
| Source Files | `batch_io.c` | 可选逐步统计及按需导出 |
| Header Files | `interface_heat.h` | 界面传热相关定义 |
| Header Files | `film_interface_overlap.h` | 微液层与宏观界面重叠计算 |
| Header Files | `film_reservoir.h` | 膜蒸发计划及汽相质量源 |
| Header Files | `departure_watch.h` | 主泡连通与脱离诊断 |

1. 使用新的可写工作目录，例如 `work/B24_Tana/`。7 个文件放在同一目录。不要与旧版生成的库目录混放。保留原有存档和库。
2. 在 Fluent 2025 R1 以 2D、Double Precision、压力基瞬态、轴对称方式打开匹配的 case。先设置两相、Energy，在 **用户自定义 → 内存（User-Defined Memory）** 分配 **72 个全局 UDM，编号 0–71**。不采用按区域局部分配。新源码没有自动偏移到其他 UDF 空闲槽的功能。若已有其他 UDF 占用相同槽位，先解决冲突。
3. 进入 **用户自定义 → 函数 → 已编译（Compiled）**，库名填写 `ml_tana_axi`，将 3 个 C 文件加入 Source Files，将 4 个 H 文件加入 Header Files。用内置编译器 Build，确认 `win64/2ddp_host/libudf.dll` 和 `win64/2ddp_node/libudf.dll` 都生成后 Load。Fluent 自带的 `udf.h` 等文件由安装环境提供。
4. 本包源码的默认宏与原编译配置一致。原发布库额外使用 `/O2 /fp:precise /clang:-ffp-contract=off`。手工 GUI 构建的优化选项可能不同，不要求手动输入这些选项。若要严格复现已测二进制与初始化流程，用原完整包。编译失败先看 Build 中的第一条 error。
5. 若读入的 case 已经绑定同名旧库，先在独立副本中核准库的加载路径，确保只有一套同名函数。启动器会复核源码和 DLL 指纹。独立编译后不要将新 DLL 直接覆盖回原完整包。

[Fluent 2025 R1 UDF 手册第 5、6 章](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_Fluent_UDF_Manual.pdf) 介绍编译与挂接界面。以下函数名、ID 和启动顺序依据本项目实际源码与已运行的 case。

## 4　先核对网格和相序

**原网格可直接保留源码。** 换网格先按物理邻接关系识别流体面及其铜侧 shadow。不能仅凭名称或按 ID 大小判断配对。

| 区域 | 原 ID | 在模型里的用途 |
|---|---:|---|
| `aokeng` | 84 | 坑内流体、初始气核所属区 |
| `liuti` | 138 | 主流体区 |
| `cu` | 111 | 铜固体 |
| `kengbi` ↔ `kengbi-shadow` | 40 ↔ 4 | 外平台流体侧 ↔ 铜侧 |
| `kengnei` ↔ `kengnei-shadow` | 37 ↔ 5 | 坑内壁流体侧 ↔ 铜侧 |
| `heatsource` | 44 | 铜外加热面 |
| `outlet` | 42 | 压力出口及主流体连通性判定 |
| `kenkou` | 35 | 坑口内部连通面，保持 interior，不挂壁面热流 |

更换 ID 时按以下清单修改独立副本，并重编、复验。以下行号与附带源文件对应。

| 文件 | 需要检查的定义或语句 |
|---|---|
| `model.c` | `pm_wall_ids={40,37}`、`pm_shadow_ids={4,5}`、`pm_pit_zone_ids={84}`、`PM_IH_OUTLET=42`。Lee 见第 20–24、41 行，Tanasawa 见第 8–12、28 行。两数组必须按相同次序配对 |
| `model.c` | 核对 `PM_WALL_COUNT=2`、`PM_PIT_COUNT=1` 与 `PM_AMR_OUTLET`。改数量不能自动使单坑算法适用于多坑 |
| `axi_harness_sync.c` | 第 21、28 行都有 `37` 和 `40` 两个壁面 ID |
| `batch_io.c` | 第 18–21 行的 `batch_fluid_ids`、`batch_solid_ids`、`batch_wall_ids`、`batch_shadow_ids` |
| `departure_watch.h` | 第 108 行 `wall->wall == 40` 判断平台 |
| 完整包的其他文件 | `seed_mesh.py`、`follow_interface.py`、`native_readback.py`、`startup_step.py`、`run_portable.py`、区域名称、几何尺寸、网格注册和 `inputs/runtime_model.template.set` 也有算例依赖 |

换大网格另核对 `model.c` 中 `PM_MAX_CELLS=200000`、`PM_MAX_WALL_FACES=20000`、`PM_MAX_NEIGHBORS=64` 和内存占用。这里有全局容量限制，加进程不能消除这些限制。

不要把所有数字 40、42 等全局替换，它们还可能代表 UDM 索引、迭代次数等。新 case 若改变了几何、相序、物性或壁面拓扑，应单独校核，不可改历史签名强行续算。

## 5　原工况与源码参数

### Fluent 工况核对

这些是复现原 B24 所用的条件。只做快速 PISO 试验时，保持你自己算例的物理条件。

| 设置 | B24 已用值 |
|---|---|
| 求解器与坐标 | 压力基、瞬态、二维轴对称。X 为轴向，Y 为半径，y=0 边界类型为 Axis。重力 X = −9.81 m/s²，Y = 0，操作压力 101325 Pa |
| 相序 | VOF 两相，`phase-1` 为主相液水，索引 0，`phase-2` 为次相水蒸气，索引 1。不要用 HDF5 内部组号代替 Fluent 相序 |
| 密度 | 液水 998.2 kg/m³。Lee B 蒸汽使用 `ideal-gas`，Tanasawa 蒸汽为常数 0.5542 kg/m³。沿用原材料的参考焓、热物性和铜材料设置 |
| VOF | 显式，Sharp，界面反扩散关闭，截断 1e−6，VOF 子步 Courant 0.25，隐式体积力勾选 |
| 时序 | 在流动方程之前求显式 VOF，`solve_exp_vof_at_end=false`、`solve_vof_every_iter=false`。使用原顺序，避免试算时同时改变多个因素 |
| 空间离散 | 压力 Modified Body Force Weighted，动量和能量 Second Order Upwind，体积分数 Compressive，低阶 Rhie–Chow。Lee 密度亦为二阶迎风 |
| 热与润湿 | 开启 Energy，表面张力 0.059 N/m，开启壁面黏附。原相序下壁面 40、37 接触角均为约 125°，不要把角度误填在轴线上 |
| 外边界 | 外加热面 44 热流 50000 W/m²，原外绝热面 43 和 1 为 0。其他压力出口和回流条件沿用所匹配的实际 case |

### 代码中的常用开关

原网格和原模型不必改源码。以下开关都在各自的 `model.c` 文件开头。Lee B 的 `PM_LEE_MODE` 在第 9 行，`PM_LEE_FE`、`PM_LEE_FC` 与 `PM_ACCOMMODATION` 在第 64–66 行。Tanasawa 的 `PM_ACCOMMODATION` 在第 49 行。保留原来的 `PM_MACRO_CLOSURE=2`，实际模型还取决于对应版本的代码及第 7 节的按需选择。

| 设置 | Lee B | Tanasawa |
|---|---|---|
| `PM_GEOMETRY`、`PM_UDM_COUNT` | 1、72 | 1、72 |
| `PM_LIQUID_INDEX`、`PM_VAPOR_INDEX` | 0、1 | 0、1 |
| `PM_FILM_ENABLED` | 1 | 1 |
| `PM_MACRO_CLOSURE`、`PM_MACRO_TSAT_PRESSURE` | 2、0，与原编译清单一致 | 2、0 |
| `PM_TSAT_MODE`、`PM_TSAT_CONST` | 1、373.12429580541163 K | 同左 |
| `PM_LEE_MODE`、`PM_FIXTURE` | 1、0 | 不用于选择本版模型 |
| `PM_LEE_FE`、`PM_LEE_FC` | 各为 100 s⁻¹，实际作用见下文 | 不用于调节局部热流 Tanasawa |
| `PM_ACCOMMODATION` | 0.0345，保留原膜热阻参数 | 0.0345，涉及界面动理学及膜热阻 |
| `PM_HFG`、`PM_SIGMA` | 2.2564×10⁶ J/kg、0.05891 N/m | 同左。此处为 UDF 物性，Fluent 相互作用面板为 0.059 N/m |
| `PM_MAX_MASS_CO` | 1.0 | 1.0。与显式 VOF 子步 Co 0.25 不同，也不等于每步原始联合源 Co 都 ≤1 |
| 壁面历史签名 | 27131 | 23121 |

**Lee B 的蒸发频率为自适应。** 在 `model.c` 第 3381–3394 行，蒸发按局部液体导热系数、液相率和网格尺度计算。只改 `PM_LEE_FE` 不会改变这条蒸发公式。`PM_LEE_FC` 仍是冷凝频率。`PM_LEE_MODE=2` 是固定频率对照，涉及新签名，原包只为模式 1 配置，不能把旧膜历史直接搬过去。Tanasawa 通过 `PM_ACCOMMODATION` 等控制热流闭合，不用 Lee 的 FE/FC。

**微液层不需要手填初始膜厚。** 两包保留原有扫过判据和初膜厚闭合。`PM_WET_ALPHA_V_MAX=0.10`、`PM_SWEEP_ALPHA_V=0.50`、`PM_REWET_STEPS=2`、`PM_DRY_DELTA=1e-9 m`。它们是物理或判断参数，快速 PISO 不改这些值。更改物理参数后需在新副本中重新编译、检查历史指纹并重新做精度对照。

## 6　Fluent 挂接表

两套常规包保留了相同的 `pmf_tanasawa_axi_` 函数前缀。下表写的是下拉列表里的函数主体。若 Fluent 同时显示库名，选择后缀为 `::ml_tana_axi` 的项目。用模型横幅和历史签名分辨 Lee 与 Tanasawa。

### 6.1 宏观相变与微液层质量源

**宏观传质**　在多相流模型 → 相间相互作用 → 热量、质量、反应 → 质量（Mass Transfer）中，将本相对的质量传递机制数量设为 **1**，From Phase 选 `phase-1`，To Phase 选 `phase-2`，机制选 user-defined，绑定 `pmf_tanasawa_axi_transfer`。同一函数包含正反向传质。不再叠加内置 Lee、第二条反向机制或重复的体积传质源。

该函数的宏为 `DEFINE_LINEARIZED_MASS_TRANSFER`。保持 Fluent 的 `linearized-mass-transfer-udf` 为 yes。若下拉列表没有该函数，先检查加载的库、相序和该开关，可在 TUI 输入 `/solve/set/advanced/linearized-mass-transfer-udf` 并按提示确认启用。[Fluent 2025 R1 UDF 手册，6.3.5](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_Fluent_UDF_Manual.pdf#page=598)

**膜汽源**　在单元区域条件（Cell Zone Conditions）中选对相，进入对应流体区的 Source Terms，Mass 添加 1 条 UDF。两处各挂一次。

| 区域 | 相与源项 | 绑定 |
|---|---|---|
| `aokeng`，84 | phase-2 → Mass | `pmf_tanasawa_axi_film_vapor` |
| `liuti`，138 | phase-2 → Mass | `pmf_tanasawa_axi_film_vapor` |
| 84、138 | phase-1 → Mass | **不挂**这条膜源，原包该相的外加源关闭 |
| 84、138 | mixture → Mass | **不重复挂**宏观传质或膜汽源 |

仅加载 `runtime_model.template.set` 会漏掉两处汽相质量源。完整启动器在读取场后再绑定。单独编译时两处都要人工核对。`film_vapor` 在代码中检查它收到的是汽相线程。

### 6.2 流体和铜的能量源

在各区域开启 Source Terms，Energy 各设 1 项。两流体区选 **mixture**。固体在铜区自身设置。

| 区域 | 位置 | 绑定 |
|---|---|---|
| `aokeng`，84 | mixture → Energy | `pmf_tanasawa_axi_heat` |
| `liuti`，138 | mixture → Energy | `pmf_tanasawa_axi_heat` |
| `cu`，111 | solid → Energy | `pmf_tanasawa_axi_heat` |

这三处都要挂。两处流体源只加到混合物。不要再额外手工加一份同一相变的潜热源。

### 6.3 壁面热边界

原包用邻壁流体与铜单元的成对能量源处理常规导热及膜换热。壁面保留两侧的配对几何关系，Thermal 选择 **Heat Flux**，在热通量处选择下表对应 Profile。两侧均不再叠加 Fluent 原生 Coupled 换热。

| 位置 | Thermal → Heat Flux |
|---|---|
| 流体侧 `kengbi`，40 | `pmf_tanasawa_axi_zero_heat_fluid` |
| 流体侧 `kengnei`，37 | `pmf_tanasawa_axi_zero_heat_fluid` |
| 铜侧 `kengbi-shadow`，4 | `pmf_tanasawa_axi_zero_heat_solid` |
| 铜侧 `kengnei-shadow`，5 | `pmf_tanasawa_axi_zero_heat_solid` |
| 铜外加热面 `heatsource`，44 | 常数 50000 W/m²，不挂上述零热流函数 |

**四个零热流 Profile 与三条 Energy 源必须配套。** 只有零热流而漏掉能量源会切断该路径的传热。保留原生 Coupled 并同时加这套源会重复计算。

### 6.4 函数挂钩

在 **用户自定义 → 函数挂钩（Function Hooks）** 设置。[Fluent 2025 R1 UDF 挂接说明](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/pdf/Ansys_Fluent_UDF_Manual.pdf#page=490)

| 位置 | 函数 | 状态 |
|---|---|---|
| Adjust | `pmf_tanasawa_axi_update` | 必需，每内迭代刷新源 |
| Execute At End 第 1 项 | `pmf_tanasawa_axi_commit` | 必需，提交步末膜历史，内部执行已启用的轴线检查 |
| Execute At End 可选 | `batch_metrics` | 需要逐步统计时，在 commit 之后执行，先看第 9 节 |
| Execute At End 可选 | `departure_watch_end` | 脱离监测，自动 B24 入口添加，放在 commit 后，若有统计可排在统计之后 |
| Initialization | 留空 | `_start` 是按需函数，不放这里 |
| Time Step | 固定步长，无需挂 UDF | `pmf_tanasawa_axi_deltat_shadow` 不能替代控制器 |

未开 CSV 时，GUI 原包 End 只有 commit，自动 B24 原包依次为 commit 和 departure_watch_end。`_after_case`、`_after_data`、`_version` 由 Fluent 随读档或加载触发，不能再放进 Adjust 或 End。

## 7　新算与续算的按需函数

在 **用户自定义 → 函数 → 按需执行（Execute On Demand）** 中一次选一个。以下用于自己搭建的普通 B24 库。若原启动器已完成准备并停在手动计算界面，不要重复执行。

### 新算

1. 准备好已经初始化且预热完成的场，分配好 72 个 UDM，完成初始气核、温度、压力设置。预热前不要让尚未 start 的质量、能量源参加迭代。原包在流动时间 0.1 s、第 100 步从无气核预热档出发，利用 `seed_mesh.py` 设置坑内球冠气核及压差，气核顶点在坑口下方约 50 µm。`pmf_tanasawa_axi_start` 读取已存在的汽核，不会替你创建原气核。原包的初始过渡场不能只靠复制这 7 个源文件复现。
2. 完成第 6 节，固定步长先设置好再按需执行。原预热档初始短测值为 Tanasawa `1.25e-7 s`、Lee B `2.5e-7 s`。这些是成核阶段的基准，具体 case 仍需检查响应和步长敏感性。
3. 模型选择只执行一条。Lee B 执行 `pmf_tanasawa_axi_closure_adaptive_lee`。Tanasawa 执行 `pmf_tanasawa_axi_closure_local_tanasawa`。尤其注意 Tanasawa 常规库在读入 case 或 data 后会回到 probes 状态，必须在最后一次读档之后再选闭合。
4. 仅新建膜历史时执行 `pmf_tanasawa_axi_start`。确认新历史成功、时钟未提前推进。
5. 依次执行 `axis_drop_enable_auto` 和 `axis_drop_auto_status`，核对 `enabled=1`。本轴对称包按原设定启用轴线清理。若要输出逐步源和压力日志，再执行 `pmf_tanasawa_axi_step_trace_on`。`departure_watch_snapshot` 可查看当前气泡连通状态。
6. Lee 若要复现原网格策略，按第 8 节完成 AMR 调度。先算 1 步并核对控制台，随后再试 10–20 步。核对 `[PM-LEE-BUILD]` 中的 `adaptive_lee` 和签名 27131，或 Tanasawa 的 `local_tanasawa`、23121。出现未准备缓存、错误相线程或壁历史时间不一致时应停止，重读最后一个完整档。

### 续算

1. 从同一模型、相序、物理参数与网格历史的已接受 `.cas.h5` 和同名 `.dat.h5` 读入，核实库路径、72 个 UDM、挂接和实际物理时钟。未保存膜历史的纯流场不能用 resume 恢复原膜。不初始化、不重新 Patch。
2. 设置下一步时间步，最后一次读档后执行相应的模型选择函数，随后执行 **`pmf_tanasawa_axi_resume`**。不要再执行 start。确认 `RESUMED` 的时间和步号与存档一致。
3. 重新执行 `axis_drop_enable_auto` → `axis_drop_auto_status`，按需恢复日志、脱离监测和 AMR 命令。若只是同一会话在已接受步末改变步长，待 AMR 重绑定结束后设置新步长，再执行 `pmf_tanasawa_axi_retime`，核对 `[PM RETIME]`。重新读档应走 resume。
4. 原版读档时，Fluent 可能在 resume 之前查询旧源。普通 B24 的首个显式 VOF 步存在明显的汽库存变化偏差。常规库的手动挂接无法完成双源恢复。已有 Tanasawa 原档要做重启质量对照时，用独立的 TanaReplayBoth 试验包和配套入口，在 read_data 前后受控恢复。Lee 双源试验仅核验过指定的原始检查点。比较时分开记录两种读档策略的结果。
5. 不要调用 `batch_reset_history` 修复时间错误。不要修改模型签名或 UDM 时标来绕过检查。计算中断在未接受步时先回到最后完整档。

**同一会话中，调 PISO 松弛值不触发以上新算或续算流程。**

## 8　网格、保存与控制器

### Tanasawa 固定网格

原版不启用移动 AMR。开始计算时保留预热档的网格和已有悬挂节点层级。不要把 Lee 的网格命令加到 Tanasawa。

### Lee B 自适应网格

要完整复现 Lee B，推荐保留原包 `launch_gui.py`、`solver/amr_schedule.py` 等整个入口。只编译 7 个文件不会自动建立网格注册器和定时命令。若在自己的 GUI 工程手工搭建，下面是原包的调度规格。

1. 关闭求解步内另外的自动 AMR，选择 hanging-node，最大细化级别 2，几何重构关。在 start/resume 后按需执行 `pmf_tanasawa_axi_amr_mark`。
2. 根据单元 `udm-63` 建立 Field Value → In Range 注册器，不求导、不缩放。加密用 `pmf_interface_band`，范围 0.5–1.5。粗化用 `pmf_coarsen_far`，范围 1.75–2.25。在 Manual Adapt 中分别选作细化和粗化条件。
3. 在 Calculation Activities → Execute Commands 设置**每 2 个时间步**调用一次下列三个操作，顺序必须保持，原脚本通过 `exterior_amr.jou` 串行执行。勿把这三个操作按每次内迭代挂到 Adjust。若移机，必须核对新工作目录和 journal 路径。

~~~text
/define/user-defined/execute-on-demand "pmf_tanasawa_axi_amr_begin::ml_tana_axi"
/mesh/adapt/adapt-mesh
/define/user-defined/execute-on-demand "pmf_tanasawa_axi_amr_rebind::ml_tana_axi"
~~~

该段只说明手动调度顺序。需先建好注册器和选择条件。若发生重映射，必须完成 rebind 再同步保存或继续计算。保护壁膜邻区及坑内网格，避免出现物理壁面数量或拓扑变化。原包会动态生成和校验调度。仅靠改 UDF 中的一个参数不能复现这套控制。

### 存档

B24 自动控制器的 `--save` 默认每 100 步保存完整 case/data，运行结束还会按控制器策略存档。单独编译没有自动设置文件保存。独立 GUI 工程请在 Calculation Activities → Autosave 同步设置 case 和 data，使用带步号的新文件名。并行保存前先完成 commit 和当步 AMR，再同步物理面的膜历史。手工另存前在 TUI 执行

~~~text
/define/user-defined/execute-on-demand "axis_harness_sync::ml_tana_axi"
~~~

并行多进程下核对 `changed_owner_faces=0`，随后 Write Case & Data。需要自动化时应在相应保存步、写文件前调度同步，并用一次写出再读入验证顺序。首次使用独立 GUI 工程，建议先做一次保存、重读、续算一步的对照。仅挂 `departure_watch_end` 会输出连通性，不会自行停止求解。分段控制、回退和脱离判断由完整包的 `b24.py` 实现。

## 9　微液层、壁温与逐步统计

### 逐步 CSV

常规包默认不挂 `batch_metrics`。独立工程若需要，先在 Fluent **实际工作目录** 建立可写的 `reports` 和 `diagnostics` 子文件夹，再到 Execute At End 按以下次序设置。若不需要脱离监测，可省略最后一项。

~~~text
pmf_tanasawa_axi_commit::ml_tana_axi
batch_metrics::ml_tana_axi
departure_watch_end::ml_tana_axi
~~~

- `batch_metrics` 每计算步末检查数据并输出 `reports/step_metrics_part0.csv`、`step_metrics_part1.csv` 等。源码按分区写出，不自动生成全局汇总。并行时质量、功率和库存按分区求和，平均壁温及平均膜厚按有效壁面面积加权，极值要排除无壁面的分区。结果按物理时间和步号对齐，回退过的试算段另行剔除。
- 平均膜厚的分母包含所选的无膜壁面。若只关心有膜区，另按有效膜面面积统计。`batch_metrics` 的 CSV 只含分区汇总，不能恢复每个面上的厚度分布。
- `batch_io.c` 的通用导出逻辑只覆盖前 64 个 UDM 槽位，完整 B24 仍要求分配 72 个。需要壁面分布时，在已接受步末按需执行 `batch_export_faces`，查看 `diagnostics/udm_faces_s<步号>_part<分区>.csv`。保留完整 case/data 以便复算。
- 报告路径不可写、膜历史尚未提交或字段非法会触发停止。单独挂接后先测一步，核对 CSV 的 step、time_s、invalid_sample_count 和 nonfinite_count。原计时基准未启用此 CSV，附加开销没有实测。
- 完整入口会重设回调列表，GUI 启动完成后再加可选统计并检查实际顺序。无界面的 b24 自动入口若要常驻输出，需在副本中调整 Python 的 End 列表并复验。仅将三个 C 文件编进库不会自动启用 CSV。

### 关键面变量

| 物理壁面 37、40 的面 UDM | 含义 | 单位 |
|---:|---|---|
| 20 | 当前膜厚 | m |
| 24 | 已接受的历史时间 | s |
| 27 | 最近一次生成时的初始膜厚 | m |
| 31 | 历史签名 | 无量纲 |
| 32 | 该面累计蒸发质量 | kg |
| 35 | 膜蒸发热流密度 | W/m² |
| 36 | 模型重建的壁面温度 | K |
| 37 | 记录的接触线扫过速度 | m/s |
| 48 | 已接受步号 | 无量纲 |

面 UDM 和单元 UDM 含义不同。例如壁面 UDM20 是膜厚，单元 UDM20 是缓存索引。模型壁温取壁面 UDM36，不能直接用邻壁单元温度代替。单元 UDM27、29 分别为宏观净相变源和膜汽源，单位 kg/(m³·s)。Lee 刚完成 AMR 重映射时另查 UDM62 和重映射诊断。

## 10　计算前最后核对

- 只改快速 PISO 时，确认三个松弛值与时间步，检查原模型挂接未变。
- 独立 UDF 检查 72 个全局 UDM、1 条线性化宏观传质、2 条汽相质量源、3 条能量源、4 处零热流、1 个 Adjust 和 1 个必需的 commit。其他函数按需选用。
- 第一步后核对选择的闭合、压力、泡核、源与膜历史。新气核尚未扫过原湿壁时，膜蒸发量可以为零。第一步完成不表示整周期精度得到验证。
- 轴线清理有非守恒修改。必须单独记录 `[ASC APPLIED]` 中人工移除的液体和增加的蒸汽。此前的短窗计时不能证明整泡用时和精度。
- 本清单核对了两套原版源码、编译回执、运行脚本、已有试算记录与 case/data。配套 ZIP 只包含说明、未修改的源码和校验清单，没有自动建模脚本、网格、初始化场、Python、DLL 或 Fluent。用户新 case、手工 GUI 新编译、附加统计与全周期未在本次重新运行。
