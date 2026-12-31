"""Create a short Chinese record from successful cv4_frozen.py output."""
import json, sys, hashlib
from pathlib import Path
from statistics import median
path=Path(sys.argv[1])
record=json.loads(path.read_bytes())
runs=record['runs']
if len(runs)<3 or any(not (r['status']==0 and 0<=r['residual']<=record['rtol']) for row in runs for r in row.values()):
    raise RuntimeError('Incomplete runs or explicit residual not met')
if hashlib.sha256(Path(__file__).with_name('cv4_frozen.py').read_bytes()).hexdigest()!=record['script_sha256']:
    raise RuntimeError('Benchmark source differs')
if record['matrix_diff_nnz']!=0 or len(record['assembly'])!=7:
    raise RuntimeError('Assembly audit failed')
timings={k:median(z[k] for z in record['assembly']) for k in ['ref','cache']}
a=timings['ref']; b=timings['cache']
D=[r['diag']['solve_s'] for r in runs]; M=[r['amg']['solve_s'] for r in runs]
d=median(D); m=median(M)
d0=record['setup_diag_s']; m0=record['setup_amg_s']
src=record['sources']; grid=record['grid']
both=(d+d0)/(m+m0); cost=(a+d+d0)/(b+m+m0)
rows='\n'.join(f"| {i+1} | {v:.4f} | {w:.4f} | {v/w:.2f} |" for i,(v,w) in enumerate(zip(D,M)))
output=f"""# CV4 三维冻结场算子实测

**结论**　在单一冻结状态下，缓存稀疏位置的串行装配相对 NumPy COO 组装快 {a/b:.2f} 倍。按各自{len(runs)} 轮中位耗时，采用聚合多重网格预条件器的 CG 相对对角预条件 CG 快 {d/m:.2f} 倍。加上各自一次预条件构造后，估计单个线性系统约快 {both:.2f} 倍。整算例实际加速仍需完整时间推进测量，本页没有与 Fluent 比速。

## 数据与精度

- 原始输入为 {record['pair']['base']}.json 指向的配对档，流动时间 {record['pair']['time_s']:.16g} s。原网格 {grid['cells']} 格，{grid['flow']} 流体单元、{grid['fluid_internal_faces']} 流体内面、{grid['outlet_faces']} 出口面。冻结混合密度为 {grid['min_rho']:.5g} 至 {grid['max_rho']:.5g} kg/m³。输入与脚本的 SHA-256、包版本和全量时标见 {path.name}。
- 由 UDM65 和 UDM66 提供的有效面积密度与宿主温度核算 {src['cells']} 个活跃格。面积 {src['active_area_m2']:.12g} m²，Tanasawa 蒸发率 {src['recomputed_evap']:.15g} kg/s，原记录 {src['logged_evap']:.15g} kg/s，逐格相对 L2 为 {src['relative_l2']:.3g}。独立复核了本构，未独立重构面积。该步未施加膜蒸汽源。
- 直接使用步末 SV_T 时与源项温度最大差 {src['max_abs_Taccepted_vs_Tsource_K']:.3g} K，源相对 L2 为 {src['accepted_T_source_rel_L2']:.3g}。后续跨程序交换应区分源组装温度和已接受温度。
- 双精度压力矩阵 {record['nnz']} 个非零元，对称性与两种组装逐项差均为零。采用实际表压构造制造右端，同一保守通量算子从零初值求解。首轮对角组 {runs[0]['diag']['iterations']} 次，聚合组 {runs[0]['amg']['iterations']} 次，分别含 {runs[0]['diag']['restarts']} 和 {runs[0]['amg']['restarts']} 次缺陷修正。显式残差分别为 {runs[0]['diag']['residual']:.3g} 与 {runs[0]['amg']['residual']:.3g}，最大绝对压力误差分别为 {runs[0]['diag']['max_abs_Pa']:.3g} 与 {runs[0]['amg']['max_abs_Pa']:.3g} Pa。
- 本版本使用逐面压差计算算子乘积，原因见 README.md。在同一表压场上，直接 CSR 和通量差右端的相对差为 {record['CSR_to_flux_relative_roundoff']:.3g}。

## 计时

单线程、绑定逻辑核 {record['cpu'][0]}、空闲优先级，峰值工作集 {record['peak_rss_MB']:.1f} MB。与其他任务并发，墙钟受同机负载影响。初始化单列，数据导入及核对 {record['load_s']:.4f} s，稀疏位置准备 {record['prepare_s']:.4f} s，含即时编译的两次预热共 {record['jit_plus_warmup_s']+record['jit_flux_plus_warmup_s']:.4f} s。七次交错计时的组装中位数分别为 {a:.5f} 和 {b:.5f} s。对角及聚合多重网格预条件一次构造耗时分别为 {d0:.5f} 和 {m0:.5f} s。表中求解时长不含初始化或预条件构造。

| 轮次 | 对角 PCG 秒 | 聚合 PCG 秒 | 耗时比 |
|---|---:|---:|---:|
{rows}
| 中位耗时及其比值 | {d:.4f} | {m:.4f} | {d/m:.2f} |

逐轮耗时比的中位数为 {median(v/w for v,w in zip(D,M)):.2f} 倍，范围 {min(v/w for v,w in zip(D,M)):.2f} 至 {max(v/w for v,w in zip(D,M)):.2f} 倍。它与分别取两列中位数再相除的口径不同。这些样本来自同一冻结状态，不能当作独立工况。

## 范围与复算

真实网格上的冻结混合密度、两点压力近似与制造右端用于比较自编算法。该试验不含实际流量缺陷、变物性步进、非正交校正、表面张力、重启或气泡事件。完整求解耗时和精度仍未验证。按 src/accel1/tetra/README.md 复算。采用相同脚本、空闲逻辑核、--repeat 3 及 --rtol 1e-11，可将结果交给 report.py 生成摘要。
"""
path.with_suffix('.md').write_text(output,encoding='utf8')
print(output)


