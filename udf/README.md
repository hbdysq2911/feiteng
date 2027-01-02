# Fluent 相变 UDF 源码索引

这是用于版本管理和重建的源码快照。提供轴对称、早期对照、重启、多模型及双凹坑版本。完整标识见版本清单。重复内容按 SHA-256 只存一次。`versions.json` 给出每个版本的项目相对来源、导出路径、实际对象路径和完整指纹。

## 校验与导出

在此目录用 Python 3.10 或以上版本执行。第一条只核对所有登记文件。后两条示例将完整的版本源码和共享依赖写入全新的目录，已存在的目标会拒绝覆盖。

```powershell
python -B export.py
python -B export.py b6-tanasawa ../export-b6
python -B export.py b24-lee ../export-lee
```

导出后在独立工作目录编辑。不要仅下载一个 `model.c` 或直接修改 `shared` 里的公共文件。原始 UDF、配置和头文件按字节保留，本目录的 `.gitattributes` 禁止 Git 自动转换换行。七套新版 `solver/run_portable.py` 去掉了硬编码安装盘符，支持通过 `config.json` 的 `fluent_exe` 或环境变量 `AWP_ROOT251` 定位 Fluent，原始脚本和公开脚本的散列分别记录。

## 双凹坑 R1

[平面 2 mm、平面 3 mm、三维 2 mm 的构建及挂接说明](doublepit/r1/README.md)。导出标识为 `doublepit-r1-planar-2mm`、`doublepit-r1-planar-3mm`、`doublepit-r1-3d-2mm`。目前为短窗验证版，存在启动压力和加密后源项偏差。

[三维两层邻格法向重构试验版](doublepit/r1/3d-2mm-cv2/README.md) 的导出标识为 `doublepit-r1-3d-2mm-cv2`。与 R1 的面历史签名不同。

## 轴对称单坑

### B24 手动编译与快速 PISO

[在线操作手册](axisymmetric/b24-standalone/B24_manual.md) · [下载独立源码及离线手册 ZIP](https://github.com/hbdysq2911/feiteng/raw/refs/heads/main/udf/axisymmetric/b24-standalone/B24_Standalone_UDF.zip) · [SHA-256 校验清单](axisymmetric/b24-standalone/SHA256SUMS.txt)

已有 PISO 算例只需按手册第 2 节设置松弛因子。独立编译时，解压后从 `Lee/` 和 `Tanasawa/` 中选一个目录，使用其中全部 3 个 C 文件和 4 个头文件。两套源码分别与下表的 `b24-lee`、`b24-tanasawa` 一致。包内附有可离线打开的 HTML 手册，不含初始场、网格或自动控制器。

### 版本与导出标识

| 导出标识 | 对应版本 | 用途 |
|---|---|---|
| [b6-tanasawa](axisymmetric/b6-tanasawa/model.c) | 第六版，12 月 24 日发布 | 宿主温度、独立膜和自适应控制 |
| [b24-lee](axisymmetric/b24-lee/model.c) | 12 月 18 日 B24 Lee | 常规 Lee 计算 |
| [b24-tanasawa](axisymmetric/b24-tanasawa/model.c) | 12 月 18 日 B24 Tanasawa | 常规 Tanasawa 计算 |
| [lee-surface-b](axisymmetric/lee-surface-b/model.c) | 12 月 15 日 Lee Surface B | 早期表面模型对照 |
| [tanasawa-gui](axisymmetric/tanasawa-gui/model.c) | 12 月 12 日 Tanasawa GUI | 轴线清理基线 |
| [replay-lee](axisymmetric/replay-lee/model.c) | 12 月 18 日 Lee 双源读档试验 | 仅用于指定的原始配对档 |
| [replay-tanasawa](axisymmetric/replay-tanasawa/model.c) | 12 月 18 日 Tanasawa 双源读档试验 | 仅用于相容的固定网格配对档 |

这七套实现均使用 72 个全局 UDM。每套的 3 个 C 源文件和 4 个头文件已逐项比对本地已有构建回执。编译宏和模型选择以对应版本的 `solver/model_profiles.py` 和 `versions.json` 为准。Lee 版需同时使用 `PM_LEE_MODE` 和匹配的其他宏，单看某一个宏会误判模型。请保持轴线清理开启，切勿在不同版本间直接混用膜历史。

编译示例在导出目录中运行，要求 Windows x64 和已安装的 Fluent 2025 R1。每个导出目录仅运行其对应命令。适用于 Tanasawa 版本的命令为 `python -B solver/build_udf.py --profile tanasawa-ml`，Lee 版本则用 `python -B solver/build_udf.py --profile adaptive-lee`。部分原版启动器另依赖匹配的 PyFluent、NumPy、h5py 和 psutil 环境。编译后启动计算还需要原包的 `solver/inputs` 与对应初始场，可用 `solver/inputs_sha256.json` 核对。仅凭源码库无法恢复流场。

## 历史对照与多模型

- `batch-01` 至 `batch-06` 分别导出一个早期算例的 `model.c`、`batch_io.c` 与 `case_spec.json`。前三套为单坑轴对称 Lee 无膜、Tanasawa 带膜和 IHF 带膜。后三套为平面双坑 Lee，中心距依次 2、3、4 mm。第 04 和第 05 组 C 源码相同，仍须分别使用各自工况参数。该组不会替换成后来的多模型闭合。
- `rfix-lee-axi` 和 `r4-lee-planar` 分别保留单坑重启修复和双坑 R4 早期源文件，仅供追溯和相容性核对。
- [c1-v2](c1-v2/README.md) 来自 10 月 27 日带公式说明的 v2 原包外层目录。与 ZIP 内清单逐项核对了 33 个文件。共有 Lee、IHF、Tanasawa 和 Schrage 四种闭合，每种有轴对称、平面和三维入口，每库只选其一编译。需 64 个 UDM。三维须先填写真实区域编号。`compatibility` 仅供相容旧档。独立 C 文件已含配置和内核，无需生成器。若要重新生成源码，还需额外提供 10 月 21 日冻结基线和配套测试文件。

仅收入项目自有源代码、必要配置和模型说明。仓库不含求解器运行时、厂商头文件、DLL、网格、实验数据、case/data、读档票据或计算结果。已有构建回执与离线校验只能说明源码来源及完整性，本次整理未重新进行求解器验收。
[三维 CV3 分两次拟合界面法向](doublepit/r1/3d-2mm-cv3/README.md) 的导出标识为 `doublepit-r1-3d-2mm-cv3`。历史签名 73223。仅用于独立的三维验证。

[三维 CV4 几何初值与两次体积拟合](doublepit/r1/3d-2mm-cv4/README.md) 的导出标识为 `doublepit-r1-3d-2mm-cv4`。历史签名 73224。仅用于独立的三维验证。

[平面双凹坑 Long1 续算修复 Fix1 和独立上浮加密网格 Path1](doublepit/r1/planar-fix1/README.md)。两个间距各有两个导出版本，历史签名不可混用。

## Axis8 R1 轴对称系列

使用导出标识 axis8-r1 获取 [独立工况调度、储汽统计与 B6 并行 UDF 扩展](axisymmetric/scale-r1/README.md)。基准源码和共享依赖由导出工具组合。公开版本不包含求解输入、运行时或验证日志。

使用导出标识 axis8-r1-fix1 获取 [先加密再植核及时间步恢复控制器](axisymmetric/scale-r1/fix1/FIX1.md)。保留原版独立导出。

用 axis8-r1-fast1 导出 [Axis8 Fast1 自适应网格、通信和计时改进](axisymmetric/scale-r1/fast1/FAST1.md)。运行入口为 server_fast.py，旧版标识保持可用。
