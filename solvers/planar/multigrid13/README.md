# 双凹坑压力投影与递归多重网格

## 范围

在原三角网格上，用同一个冻结的变密度压力线性系统、同一个右端和零初值，对照两级预条件器与递归 V 循环。程序只读取快照，没有启动 Fluent、替换 Fluent 的压力方程、改变物理网格或在时间上推进相变。没有需要在 Fluent 中挂接的函数。

## 细网格与求解

只取流体三角形。体积分数给出 \(\rho_i=(1-\alpha_i)\rho_{\rm l,i}+\alpha_i\rho_{\rm v,i}\)。用面长 \(L_f\) 和形心到面的垂距 \(d_i,d_j\) 构造两点通量
\[
(Ap)_i=\sum_{j}\frac{L_f(p_i-p_j)}{d_i\rho_i+d_j\rho_j}
       +\sum_{f\in\mathrm{outlet}(i)}\frac{L_f p_i}{d_i\rho_i}.
\]
出口对角项消除常数模态。代理矩阵未涉及 Fluent 压力速度耦合、非正交修正或完整动量离散。原始矩阵和外部快照的摘要逐一交叉检查。读 CFF 时要求铜域 125、流体 179、152、206、出口 40，初始物理网格不带自适应树。换网格需要同步核对这些假设。

- `vcycle.py` 用 \(-A_{ij}>0.045\sqrt{A_{ii}A_{jj}}\) 构造强连接图，以确定性独立集选粗点。直接插值时粗点注入，其他点按最多四个负耦合的绝对值归一。\(R=P^\top\)，取 \(P^\top AP\) 的对称部分，细矩阵完整保留。前后各一次加权 Jacobi，权重为 \(4/(3\max_i\sum_j |A_{ij}|/A_{ii})\) 乘对角逆，递归至不超过 550 个未知量后做稀疏 LU。所有权重都在代数误差方程内。没有平滑汽率或温度，没有限制微液层和相变源。
- `bench.py` 试筛普通双精度迭代。`d` 是直接插值，`d2` 每侧两次 Jacobi，`a` 是聚合插值。所有制造解测试使用已知压力 \(p_*\) 构造 \(b=Ap_*\)，迭代器只接收矩阵与右端。逐格最大绝对误差和均方根误差单独检验。
- `precision.py` 用补偿乘加计算缺陷，只支持 CSR 每行最多四项。`--raw-rhs` 使用与原两级程序逐位相同的标准双精度右端。默认模式另保留制造右端低位，两个预条件器均需复测。第一次 PCG 目标 \(10^{-10}\|b_{\rm hi}\|\)，再至少更正一次，更正目标 \(2\times10^{-15}\|b_{\rm hi}\|\)。`strict.py` 单独将更正目标改成 \(2\times10^{-17}\|b_{\rm hi}\|\)。显式重算真残差 \(\|b_{\rm hi}-Ax\|_2/\|b_{\rm hi}\|_2\) 必须不大于 \(2\times10^{-10}\)，总上限 900 次。`sym` 调前一阶段的两级程序，虽合并多轮聚合标签，每次仅解一个粗层。
- `change.py` 在原网格逐位核对第 104 步矩阵。`motion.py` 用外部构造的窄缝、并合、漂升帧汽率更新密度系数。`repeat.py` 核对 104 与 105 步的几何、索引后，用第 105 步的实际压力制造新右端。一组固定第 104 步矩阵，另一组按第 105 步实际汽率、相密度更新。后者仅试复用传递矩阵，重装全部粗算子、对角权重、最粗层 LU。物理网格改变时需要重新建层。
- `flux.py` 还有独立的非制造右端。面体积通量读取 `SV_VFLUX`，流体内面按 c0 流出、c1 流入，出口计入净流出。仅静止不渗透的壁面可缺省零法向通量。按二维单位深度面积 \(V_i\) 和单元相变率 `SV_MASS_TRANSFER` 计算 \(s_i=V_i\dot m_i(1/\rho_{\rm v,i}-1/\rho_{\rm l,i})\)。取 \(b_i=(s_i-\sum_f Q_{if})/\Delta t\)。求解对象是已存流场的剩余散度投影，压力快照不参与右端和误差计算。该投影缺少 Fluent 内部尚未校正的预测通量，不能代替完整 PISO 重演。
- `summarize.py` 汇总制造解系列各次 JSON 和 SHA-256。时间为建层加求解，三帧实验还计每帧重装细矩阵。输入、初次几何读取和双方共有的右端生成另计。缺陷更正和真残差重算包含在求解时间。等待内存的时间不计求解。

## 复算

依赖 Python 3.11 以上、NumPy、支持 `cg(rtol=...)` 的 SciPy、psutil、h5py。实测 Python 3.14.6、NumPy 2.4.6、SciPy 1.18.0。脚本限制数学库单线程，Windows 采用低于正常优先级，检查可用提交空间超过 1.6 GB，采样内存超过 580 MB 时退出。不要用 `python -O`，它会关闭输入断言。

以下 PowerShell 命令在本目录执行。前两行按归档位置调整，输出目录须新建。前一阶段的 `basis.py` 和 `verified_pressure.py` 供两级对照。源码不含私有快照。

```powershell
$old = '../../stage12/precond'
$runs = '../../../runs'
$out = './measured'
New-Item -ItemType Directory -Path $out -ErrorAction Stop | Out-Null
foreach ($j in 2,3) {
    $a = "$runs/stage12/gpu/p$j.npz"
    $g = "$runs/stage12/farfield/p$($j)_104"
    $c = "$runs/stage11/fast$j/checkpoints"
    $f = "$runs/stage13/moving/p$j/frames.npz"
    $b = "$old/basis.py"
    $o = "$out/p$j"
    python -B "$old/verified_pressure.py" $a $g "$($o)old.json" sym --rtol 2e-10
    foreach ($k in 'a','d','d2') {
        python -B bench.py $a $g "$o$k.json" $k
    }
    python -B precision.py $a $g "$($o)direct-raw.json" $b direct --raw-rhs
    foreach ($k in 'direct','sym') {
        python -B precision.py $a $g "$o$k.json" $b $k
    }
    foreach ($k in 'motionmg','motionsym') {
        python -B motion.py $a $g "$o$k.json" "$c/step00000104.cas.h5" $f $k $b
    }
    python -B repeat.py $a $g "$($o)repeat.json" $c
    if ($j -eq 2) {
        python -B strict.py $a $g "$($o)motionmg-strict-neck.json" "$c/step00000104.cas.h5" $f motionmg $b --frameset 3
        python -B flux.py $a $g "$($o)flux.json" "$c/step00000104.cas.h5" $b
    } else {
        python -B flux.py $a $g "$($o)flux.json" "$c/step00000104.cas.h5" $b --order direct sym
    }
}
python -B summarize.py $out "$out/summary.json"
```

矩阵 NPZ 含 `rows,cols,a,x`，相邻同名 JSON 记录算例、数据和 NPZ 的 SHA-256。`check.json` 中的 `cas,dat,step,pitch` 用于核验。`parents.npz` 的 `cell_map` 仅供两级方法。`frames.npz` 包含 `alpha,labels,cas_sha,dat_sha`，取零基编号 2、3、6。`step00000104.json` 的 `dt_s`、`step` 和 `hash` 用于核对投影右端。仅集成多重网格时可将 `vcycle.Hierarchy(A).asop()` 传给 SciPy 的 `cg`，须另行验算正定性、真残差和物理精度。

## 非制造右端的舍入检查

第 104 步存的是已经过校正的面通量。扣除相变源后，二范数只有原净通量的约 \(4\times10^{-9}\)。这样小的剩余体积散度仍要满足相对真残差 \(2\times10^{-10}\)。如果 `flux.py` 在写出两组结果后报 `true residual criterion missed`，将该组记录为未通过。不要调大容差。当两个文件均有完整的 `records` 时，再进行如下复查。

`audit_flux.py` 对比独立 `monitor.csv` 的蒸发、冷凝、膜源和时间步长。只接受当前两个无膜源的第 104 步。若其他步骤微液层已产汽，必须从独立汽相源另行构造相应体积贡献。`dual.py` 复读同一矩阵和真实面通量，核对右端 SHA-256，再以两个 FP64 分量表达一个压力增量。第一次 PCG 后用补偿残差求更正，借助 TwoSum 将主项 \(x_h\) 和低位项 \(x_l\) 分开保留。显式计算 \(b-Ax_h-Ax_l\)。另报丢弃低位后的标准 FP64 结果。只在后续通量投影也保留两个分量时，双分量结果才适用。两种预条件器在相同表示内比较，不能把高低位结果当作单个双精度压力的精度。如果 `flux.py` 返回失败使批处理停止，请先按上面两条 `flux.py` 命令分别生成诊断文件，再单独执行以下检查。

```powershell
python -B audit_flux.py $out "$runs/stage11" "$out/flux_check.json"
foreach ($j in 2,3) {
    $a = "$runs/stage12/gpu/p$j.npz"
    $g = "$runs/stage12/farfield/p$($j)_104"
    $c = "$runs/stage11/fast$j/checkpoints/step00000104.cas.h5"
    $o = "$out/p$j"
    if ($j -eq 2) {
        python -B dual.py $a $g "$($o)dual.json" $c "$old/basis.py" "$($o)flux.json"
    } else {
        python -B dual.py $a $g "$($o)dual.json" $c "$old/basis.py" "$($o)flux.json" --order direct sym
    }
}
```
