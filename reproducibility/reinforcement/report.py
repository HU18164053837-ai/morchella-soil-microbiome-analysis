from common import *
import csv, importlib.metadata as md, re, subprocess
from PIL import Image
import pypdfium2
import xml.etree.ElementTree as ET

def verify():
    core=(BASE/'RELEASE_SHA256SUMS.txt').read_text(encoding='utf-8-sig').splitlines()
    for row in core:
        h,name=row.split('  ',1)
        assert sha(BASE/name)==h,name
    for n in ('Figure_4_updated','Figure_New_Ecology','Figure_S5_DM_and_Benchmark','Figure_S6_Soil_Physicochemistry'):
        path=OUT/'Figures'/n
        with pypdfium2.PdfDocument(path.with_suffix('.pdf')) as p: assert len(p)==1
        with Image.open(path.with_suffix('.tiff')) as i:
            assert min(i.info['dpi'])>=599
            i.verify()
        ET.parse(path.with_suffix('.svg'))
    assert len(read(OUT/'CrossKingdom_Procrustes_Mantel.tsv'))==60
    assert len(read(OUT/'Soil_Community_Associations.tsv'))==187
    z=read(OUT/'Beta_Baselga_Decomposition.tsv')
    assert len(z.query("scale=='stage comparison'"))==14 and len(z.query("scale=='position'"))==9
    assert (z.query("scale=='stage comparison' and system=='Greenhouse soil'").pairs==9).all()
    assert np.allclose(z.beta_sor,z.beta_sim+z.beta_sne)
    nl=pd.read_csv(OUT/'Table_S6_updated.tsv',sep='\t',dtype=str).query("source=='frozen v5.3'")
    old=pd.read_csv(BASE/'Phase5A/Cross_Study_Compositional_Null_Results.tsv',sep='\t',dtype=str)
    def num(f):return sorted(map(tuple,f[['feature_set','metric','observed','null95','MC_tail']].to_numpy()))
    assert num(nl)==num(old) and len(nl)==56
    print('Verified',len(core),'frozen core file hashes, 56 archived numeric rows and 4 figure sets.')
    env={p:md.version(p) for p in ['numpy','pandas','matplotlib','Pillow','pypdfium2','openpyxl']}
    (OUT/'Software_Environment.tsv').write_text('component\tversion\nPython\t'+sys.version.split()[0]+'\n'+'\n'.join(f'{p}\t{v}' for p,v in env.items())+'\n',encoding='utf-8')
    chemistry=read(OUT/'Soil_Verified_Input.tsv').set_index('sample')
    import os
    paths=list(Path(os.environ['MORCHELLA_AUDIT_ROOT']).glob('morchella_analysis/**/soil_metrics_normalized_v[12].tsv')) if 'MORCHELLA_AUDIT_ROOT' in os.environ else []
    matches=[]
    for p in paths:
        t=read(p).set_index('sample_id')
        overlap=chemistry.index.intersection(t.index)
        compared=t.iloc[:,2:].loc[overlap].values
        verified=chemistry.iloc[:,:8].loc[overlap].values
        assert len(overlap)==18 and np.allclose(compared,verified,rtol=1e-13,atol=1e-13)
        matches.append(dict(path=str(p),rows=len(t),columns=len(t.columns)+1,match_count=len(overlap),measurement_NAs=int(t.iloc[:,2:].isna().sum().sum()),sha256=sha(p)))
    save(matches,'Soil_Normalized_File_Crosscheck')
    return len(core)
def markdown(table):
    header=list(map(str,table.columns))
    def fmt(x):
        if isinstance(x,(float,np.floating)): return f'{x:.6g}'
        return str(x)
    return '\n'.join(['| '+' | '.join(header)+' |','| '+' | '.join(['---']*len(header))+' |']+
                     ['| '+' | '.join(map(fmt,row))+' |' for row in table.itertuples(index=False,name=None)])
def load(name):return read(OUT/f'{name}.tsv')
def links(*n):return '、'.join(f'[{x}.tsv]({x}.tsv)' for x in n)
def main():
    ncore=verify()
    audit=load('Input_Audit')
    scan=load('Project_Tabular_Search_Summary')
    s2=load('Table_S2_updated')
    dm=load('DM_Overdispersion_Sensitivity')
    synth=load('Synthetic_Benchmark_Summary')
    hil=load('Alpha_Hill_Paired_Greenhouse_Summary')
    guild=load('FungalTraits_Coverage_Audit')
    co=load('CrossKingdom_Procrustes_Mantel').query("scope=='Residual' and pcoa_axes==3")
    soil=load('Greenhouse_Soil_Physicochemical_Summary')
    assoc=load('Soil_Community_Associations')
    beta=load('Beta_Baselga_Decomposition')
    alpha=load('Alpha_Hill_EqualDepth')
    aa=alpha.pivot(index=['system','sample','order'],columns='scope',values='hill_mean').reset_index()
    aa['residual_minus_full']=aa.Residual-aa.Full
    b=beta.groupby(['system','scale']).turnover_fraction.agg(minimum='min',maximum='max').reset_index()
    dm0=dm.assign(level=pd.Categorical(dm.level,categories=['1','2','5','10','25','50','calibrated'],ordered=True)).groupby(['level','system'],observed=True).above.agg(above='sum',total='size').reset_index()
    cal=load('DM_Empirical_Calibration')
    report=f"""# 羊肚菌栽培微生物组计算补强结果

本轮在独立目录完成七个分析模块。使用冻结的 **126 份核心文库（75 ITS、51 16S）**。核验 v5.3 核心清单的 {ncore} 个文件，且 Table S6 的 56 条既有结果保留了原始数值字符串。新数据表保留计算精度，本文展示表为阅读方便使用有效数字。未修改主稿、补充材料、Cover Letter 或 GitHub 发布版本。

## 0. 数据核验

- 在羊肚菌项目及原始交付目录筛查 {scan.files.sum()} 个表格文件，包括 {int(scan.loc[scan.extension=='.xlsx','files'].iloc[0])} 个 XLSX 和 6 个测序交付的旧式 XLS。旧式 XLS 仅依据文件名筛查，TSV/CSV 扫描文件首部。原始化验工作簿 Sheet1 为 22×10，18 个样本与核心样本 ID 一一匹配，8 个指标共 144 个有效测量，无缺失。pH 无量纲，全氮、全磷、全钾、速效氮与有机质用 g/kg，有效磷和速效钾用 mg/kg。化验单分段日期只作为化验来源记录。
- 已下载并验证 Põlme 等原刊 Supplementary Table S1 的 XLSX。工作表 10,771×25，1,322 格 primary_lifestyle 缺失。属名和主生活型的唯一记录集合与固定 GloBI 转录一致。下面 SHA-256 为本地文件指纹，校验依据是压缩容器完整性、字段结构及逐映射交叉核对。 [原刊附表](https://static-content.springer.com/esm/art%3A10.1007%2Fs13225-020-00466-2/MediaObjects/13225_2020_466_MOESM4_ESM.xlsx) · [固定版本转录](https://github.com/globalbioticinteractions/fungaltraits/blob/edac5137e67e2a30b0ae18881248bcd14cf78f0a/polme2020-s1-fungal-traits-genera.csv)
- 原始土壤表绝对路径为 `{audit.path.iloc[0]}`。FungalTraits 原刊附表保存在本目录，SHA-256 为 `{audit.sha256.iloc[1]}`。原始表与历史标准化表的 18 样本、8 指标已逐值核对。
- 文件和字段说明见 {links('Input_Audit','Project_Tabular_Search_Summary','Project_Chemistry_and_Trait_Search_Candidates','Soil_Normalized_File_Crosscheck','Soil_Variable_Units','Software_Environment')}。

## 1. Aitchison 条件有限读数参照

按对比选用至少一次检出的剩余 ASV，CLR 伪计数 0.5，按实际深度进行 2,000 次多项抽样。大棚分别计算 9 个配对位置距离，覆土计算 3 个阶段平均 CLR 向量距离。补齐 24 条 Aitchison 记录。Tan 的 CLR 观测距离重新计算并与已发布结果核对，Tan 上界和尾概率沿用冻结结果。完整表包含 80 条记录。

{markdown(s2)}

完整数据见 {links('Table_S2_updated','Table_S6_updated','Frozen_Null_Observed_Verification')}。图件见 [Figure 4 updated](Figures/Figure_4_updated.pdf)。

## 2. Dirichlet–multinomial 敏感性

固定 VIF 从 1 到 50 时三个系统合计均为 20/20。经验校准用阶段内样本组成总方差除以按实际深度计算的多项方差，得到有效 VIF {cal.effective_vif.min():.3f}–{cal.effective_vif.max():.3f}。这些估计混合生物、空间和技术异质性，并来自同一批观测样本。经验参照下大棚仅 2/9 超界，覆土 3/3，Tan 8/8。校准差异直接影响对本地残差的解读。未触发 VIF 大于或等于对应样本深度的保护分支。

{markdown(dm0)}

20×7 条对比记录和样本组校准见 {links('DM_Overdispersion_Sensitivity','DM_Empirical_Calibration')}。

## 3. 具备真值的模拟

在覆土背景平均组成的前 200 个 ASV 上估计对数丰度标准差（{synth.lognormal_sigma.iloc[0]:.6f}），为模拟生成 200 个背景 ASV。每情景、深度组合 200 次独立重复，内层条件参照 499 次模拟。A 的背景真实 Bray 距离为 0；B 对 30% ASV 施加正负 2–5 倍乘数后闭合；C 随机打乱背景丰度与 ASV 的对应关系。A 未加入额外过度离散，该设计隔离了分母变化和读数抽样。

**纯分母情景的经验组间距在三个深度下均 200/200 大于组内均值。** 删除优势属后距离明显缩小，但阶段剩余读数不等使经验差值仍普遍为正。经验参照提供观测尺度，单独使用会把这个零情景误读为背景变化。条件参照的 A 超界计数依次为 15/200、16/200、8/200，B/C 本参数下均为 200/200。超界比例只适用于本模拟设置。

{markdown(synth[['scenario','depth','full_centroid_mean','residual_centroid_mean','residual_gap_mean','finite_exceed_rate','empirical_exceed_rate','combined_exceed_rate']])}

见 {links('Synthetic_Benchmark_Summary','Synthetic_Benchmark_Replicates')} 与 [Figure S5](Figures/Figure_S5_DM_and_Benchmark.pdf)。

## 4. 等深 Hill 数与 Baselga 分解

75 份文库的最小剩余深度为 1,837 reads。完整与剩余真菌各做 100 次无放回稀释并按文库保存 Hill q=0/1/2。下表给出完整和剩余组成的等深 Hill 差值。差值随系统、阶数和阶段而变，需结合原始丰度轨迹解读。

{markdown(aa.groupby(['system','order']).residual_minus_full.agg(mean='mean',minimum='min',maximum='max').reset_index())}

在每次稀释所得二元矩阵中计算 Sørensen、Simpson turnover 及其差值 nestedness，然后跨稀释和样本对求均值。周转比例为组件均值之比。输出 9 个逐一列出的局部位置配对和 14 个阶段对比，阶段比较用各阶段间全部样本对。组件描述表征差异，无从确定替换、消失或定殖的生物过程。

{markdown(b)}

见 {links('Alpha_Hill_EqualDepth','Alpha_Hill_Stage_Summary','Alpha_Hill_Paired_Changes','Alpha_Hill_Paired_Greenhouse_Summary','Beta_Baselga_Decomposition')}。

## 5. FungalTraits 真菌生活型

仅使用属名精确匹配且主生活型无冲突的记录。保留无属级注释、数据库缺项及冲突的审计类别。图中展示总体均值最高的五个已注释生活型，以及未分配类。全量表把所有系统均值均低于 1% 的已分配类别合为 Other assigned guilds。覆盖率按文库均值汇总，读数百分比和 ASV 百分比的分母分别为文库剩余读数与被检出的剩余 ASV。分类注释描述潜在生活型，无法测量活动、功能通量或致病性。

{markdown(guild.groupby('system')[['database_match_read_pct','database_match_ASV_pct','assigned_read_pct','assigned_ASV_pct']].mean().reset_index())}

见 {links('Residual_FungalTraits_Guilds','Residual_FungalTraits_Guilds_BySample','Residual_FungalTraits_Paired_Shifts','Residual_FungalTraits_Greenhouse_Shifts','FungalTraits_Coverage_Audit','FungalTraits_ASV_Mapping','FungalTraits_Lifestyle_Display_Rules')}。

## 6. 跨界群落结构关联

本地 18 份样本按同一土样 ID 匹配。Tan 的 33 个 ITS/16S 对按处理、日龄、重复编号匹配，档案给两种 marker 分配了不同 BioSample accession。原文报告每个培养盘合样后提取微生物 DNA 并分析两种 marker。当前映射支持同期样本标签匹配，独立的档案物理 aliquot 验证及跨时间培养盘追踪仍缺失。NC 第 0 天继续缺失。 [Tan 等原始研究](https://doi.org/10.3389/fmicb.2021.656656)

Mantel 为 Spearman、上尾 Monte Carlo；对称 Procrustes 将 PCoA 前三条正轴居中并缩放至单位平方和，再用奇异值之和求 r 和 m²。另给两轴敏感性。各方案 9,999 个随机置换，记录实际不同排列数及负惯量。大棚仅按 greenhouse 限制仍保留显著统计结构，而同时限制 greenhouse 和 stage 后，剩余真菌 Mantel P=0.8414。Tan 按 treatment×day 限制后剩余真菌 Mantel P=0.9997。全局关联主要与分组结构共同出现。分层小样本、标签可交换性及批次混杂限制推断。

{markdown(co[['system','stratum','permutation_scheme','n','mantel_r','mantel_p','procrustes_r','procrustes_p']])}

见 {links('CrossKingdom_Procrustes_Mantel','Tan_Marker_Pair_Map')} 与 [Figure New Ecology](Figures/Figure_New_Ecology.pdf)。

## 7. 实测理化指标与群落

GH4 的 M 全钾均值为 23.487 g/kg，GH2/GH3 分别为 17.031、17.908 g/kg。GH4 有效钾在 M/A 均低，分别为 41.569 和 43.819 mg/kg。GH4 有效磷 M→A 增加 9.070 mg/kg，GH2/GH3 分别下降 21.545 和 4.427 mg/kg。这些量化结果显示 GH4 有不同的化学基线和响应。阶段、棚间历史、土壤和测序运行效应无法在现有设计中独立归因。

{markdown(assoc.query("method=='Mantel Spearman descriptive'")[['stratum','n','estimate']])}

理化环境距离为分层重新标准化的 8 变量欧氏距离。向量拟合用冻结剩余真菌 PCoA 的前两轴；结果表还包括阶段内、总体、配对变化的焦点属和放线菌类群相关。所有关联均为描述性，三个大棚分别列出，无显著性或因果归因。见 {links('Greenhouse_Soil_Physicochemical_Summary','Soil_Community_Associations','Soil_Paired_Values','Soil_Verified_Input')} 与 [Figure S6](Figures/Figure_S6_Soil_Physicochemistry.pdf)。

## 复现

种子为 20261126。按顺序执行 module0_audit.py、modules1_2_null.py ait、modules1_2_null.py dm、module3_benchmark.py、module4_diversity.py、module5_guilds.py、module6_coupling.py、module7_soil.py、figures.py、report.py。project scan 记录更广的文件候选。Python 环境见 Software_Environment.tsv。本地 M/A 与测序运行完全混杂，9 对位置嵌套在 3 个大棚内。覆土和 Tan 无跨阶段配对假设，NC 第 0 天缺失。新版图件独立于正式 Phase 6E 图件，主稿科学叙事与模型结论等待作者审阅。 
"""
    (OUT/'Enhancement_Results_Report.md').write_text(report,encoding='utf-8')
if __name__=='__main__':main()

