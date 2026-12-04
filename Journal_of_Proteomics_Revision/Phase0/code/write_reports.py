from pathlib import Path
import json,csv,statistics,re
O=Path(__file__).resolve().parents[1]; R=O.parents[1];E=O/'evidence';S=json.loads((E/'support_summary.json').read_text())
def md(n,t): (O/(n+'.md')).write_text('# '+n.replace('_',' ')+'\n\n审计日期：2026-11-28。范围：Phase 0；以下新增分析均为待授权方案，非已取得的结果。\n\n'+t.strip()+'\n')
def tsv(n,cols,rows):
 with (O/(n+'.tsv')).open('w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(cols);w.writerows(rows)
shop='https://shop.elsevier.com/journals/journal-of-proteomics/1874-3919';guide='https://www.sciencedirect.com/journal/journal-of-proteomics/publish/guide-for-authors';ai='https://www.elsevier.com/about/policies-and-standards/generative-ai-policies-for-journals';data='https://www.elsevier.com/about/policies-and-standards/research-data'
md('JOURNAL_SCOPE_AUDIT',f'''结论：范围适配 PASS，发表竞争力 PARTIAL，两者分别判断。[Elsevier 官方期刊介绍]({shop})明确涵盖计算和数据驱动方法，以及蛋白质组与转录组等多组学整合。本文的结局是基因级蛋白丰度，符合范围；仅把既有小样本内增量换期刊包装，科学贡献不足。

2023—2026 的实际计算论文包括 MASSyPupX（10.1016/j.jprot.2025.105494，公共/离线数据处理工具）、SequenceAssembler（10.1016/j.jprot.2025.105542，序列组装软件），以及邻近氨基酸与质谱强度预测（10.1016/j.jprot.2024.105322）。元数据已由 Crossref 核验，见 evidence/crossref_metadata.json。它们支持计算方法能进入该刊，不证明该刊接受任意公共数据重分析，也不证明这些研究完全没有新实验。

官方 Aims 页面及 Guide 页面均 403；以官方商店范围介绍作为替代证据。未使用 Journal of Proteome Research、Proteomics、Current Proteomics 的规范替代本刊。未作影响因子、分区、录用概率声明。检索为有边界的竞争审查，并非系统综述。''')
md('JOURNAL_AUTHOR_REQUIREMENTS',f'''核验源：[本刊作者指南]({guide})（HTTP 403）；[期刊官方介绍]({shop})；[Elsevier AI 政策]({ai})；[研究数据政策]({data})。访问日志和 HTML 保存在 evidence/。

|事项|状态|本轮可落实的结论|
|---|---|---|
|原始研究类型|PARTIAL|实际目录存在 Research article；投稿系统正式类型名称待核验|
|正文/摘要字数、参考文献上限|UNKNOWN|不得套用其他期刊数值|
|Highlights 必选性、条数和字符数|UNKNOWN|后续拟备独立可编辑文件，具体限额待指南可读后确认|
|Graphical Abstract 必选性和尺寸|UNKNOWN|不把 Elsevier 通用建议当成本刊硬性要求|
|参考文献编号格式、图表格式和分辨率|UNKNOWN|保留可编辑表与源图，正式转排前核验|
|补充材料允许扩展名、大小和上传类别|UNKNOWN|先前 MCP 上传经验不适用于本刊|
|数据代码共享|PARTIAL|出版社支持研究数据共享；本刊具体政策级别 UNKNOWN。已有版本 DOI 和代码地址可保留|
|AI 辅助写作|VERIFIED_PUBLISHER|需要按实际用途披露，作者审阅并承担责任|
|AI 用于研究过程|VERIFIED_PUBLISHER|研究方法中的用途应具体说明，不能仅以语言润色概括代码辅助|

现有作者已明确要求披露 ChatGPT 用于代码、翻译、润色与格式。后续依实际用途审核声明，不添加虚构工具版本。出版社政策不允许把 AI 列为作者。图像相关最新政策应按实际绘图用途逐项核查，不能把合成示意当实测结果。

本轮没有制作投稿文件，也没有确认任何未核实的篇幅要求。正式投稿前补齐 UNKNOWN 是格式资格前置条件；不妨碍当前计算方案评审。''')
comp=[
('Arnaout et al.','10.1002/pro.70806','Protein Science; published 2026-09-16','10 CPTAC cohorts; 1351 pooled observations; exact case overlap UNKNOWN','gene RNA and interactor RNA predict protein','fivefold CV; Pearson correlation','median prediction correlation 0.64','single reference proportion conditional on total RNA differs; generic RNA-protein prediction novelty weakened','DIRECT','https://onlinelibrary.wiley.com/doi/10.1002/pro.70806'),
('Karakulak et al.','10.1038/s41416-026-03638-0','British Journal of Cancer; published 2026; publisher/PubMed verified, Crossref blocked','TuPro/TCGA/GTEx; direct CPTAC overlap not established','dominant transcript switches; predicted interaction changes','matched DIA peptide support; not complete functional validation','subset of switches has isoform-specific peptide support','reference principal usage is distinct from sample-dominant switching; functional claims face stronger competition','DIRECT','https://www.nature.com/articles/s41416-026-03638-0'),
('Kedan et al.','10.1016/j.celrep.2026.117898','Cell Reports; 2026-09','RPE-1 cells; no demonstrated tumor overlap','IsoFrac isoform candidates','long-read RNA plus fractionated MS','integrates RNA and protein isoform diversity','different measurement level; our gene protein outcome cannot compete as isoform quantification','METHOD','https://www.sciencedirect.com/science/article/pii/S2211124726009769'),
('Testa et al.','10.1073/pnas.2614319123','PNAS; published 2026-09-16','schizophrenia/control; no demonstrated CPTAC overlap','Bayesian latent isoform abundance','simulation and multiomic application','uncertainty-aware peptide-to-isoform inference','distinct target; do not confuse April preprint with final PNAS version','METHOD','https://pmc.ncbi.nlm.nih.gov/articles/PMC13598158/'),
('Bollon et al.','10.1093/bioinformatics/btaf450','Bioinformatics; 2025','Jurkat and WTC-11','Bayesian isoform inference','simulation and cell-line MS/RNA','models shared-peptide uncertainty','our processed matrices lack corresponding information','METHOD','https://academic.oup.com/bioinformatics/article/41/8/btaf450/8231069'),
('Li et al.','10.1016/j.ccell.2023.06.009','Cancer Cell; 2023','CPTAC pan-cancer; upstream overlap','harmonized proteogenomics resource','resource processing and quality control','makes integrated cancer data available','resource reuse is not independent validation','SOURCE','https://pubmed.ncbi.nlm.nih.gov/37582339/'),
('AACR abstract 7687','10.1158/1538-7445.AM2026-7687','Cancer Research meeting abstract; 2026','CPTAC; potential same cohorts','peptide-to-isoform grouping','abstract-level evidence only','protein isoform analysis reported','not a full peer-reviewed methods validation; weakens broad novelty','ABSTRACT','https://doi.org/10.1158/1538-7445.AM2026-7687'),
('Baldoni et al.','10.1093/nar/gkaf1305','Nucleic Acids Research; 2025','mouse mammary data; no demonstrated overlap','DTU with quantification uncertainty','simulations and real data','read ambiguity affects power/error control','our rounded matrix has no inferential replicates; uncertainty cannot be recovered','UNCERTAINTY','https://doi.org/10.1093/nar/gkaf1305'),
('MASSyPupX','10.1016/j.jprot.2025.105494','Journal of Proteomics; 2025','DDA/DIA workflows; exact datasets not fully inspected','computational processing','software workflow demonstration','supports reproducible processing','scope precedent, not a direct transcript-usage competitor','SCOPE','https://pubmed.ncbi.nlm.nih.gov/40754233/'),
('SequenceAssembler','10.1016/j.jprot.2025.105542','Journal of Proteomics; 2026','MS sequence data; exact overlap UNKNOWN','protein sequence assembly','software demonstration','aggregates sequence evidence','computational scope precedent; validation strength not inferred from metadata','SCOPE','https://doi.org/10.1016/j.jprot.2025.105542'),
('Abdul-Khalek et al.','10.1016/j.jprot.2024.105322','Journal of Proteomics; 2024','peptide intensity data; exact overlap UNKNOWN','sequence-context intensity prediction','model evaluation; full split details UNKNOWN','sequence affects MS intensity output','measurement/detectability precedent; not finite-sample R2 calibration','SCOPE','https://doi.org/10.1016/j.jprot.2024.105322'),
('Public data reuse audit','10.1002/pmic.70175','Proteomics; 2026-09-01','500 human ProteomeXchange datasets released 2025','computational reusability','metadata/output audit','many datasets lack complete usable metadata','supports explicit provenance limits; journal is not Journal of Proteomics','UNCERTAINTY','https://doi.org/10.1002/pmic.70175')]
tsv('LITERATURE_COMPETITION_MATRIX',['study','DOI','formal_status','data_overlap','estimand','validation','finding','substantive_difference','relationship','primary_source'],comp)
md('NOVELTY_ASSESSMENT','''创新资格 PARTIAL。剩余空间是：预先按注释选择的单一主转录本比例，在总 RNA、纯度及 CNV 条件下，对各癌种基因级蛋白丰度的额外信息；进一步区分训练内增量、有限样本零效应参考和测试病例增量。该贡献属于估计目标和评价边界，不是新异构体定量技术。

Arnaout 的同类 CPTAC 预测已含交叉验证；Karakulak 的主导转录本切换具有肽证据；IsoFrac、PAQu、IsoBayes 直接面向蛋白异构体。详见竞争矩阵中的 DOI 和原文链接。不得宣称首次 RNA–蛋白整合、首次主导转录本研究或功能损失验证。

仅补上共同集而没有校准及预测评价，独立贡献仍弱。若后续预测为零或负，仍可报告可信的边界性结果，但不能据此保证本刊竞争力。没有证据量化“剩余创新百分比”。''')
md('DATA_PROVENANCE_REAUDIT','''本地事实链为 source manifests → acquisition/repaired → GENCODE → historical fit records → manuscript/supplement。51 个冻结输入的既往复现记录在 phase4h；本轮在执行前建立 2,399 文件 SHA256 清单，结束后再次逐一核验。

十癌种病例数为 BRCA121、CCRCC103、COAD96、GBM99、HNSCC108、LSCC108、LUAD110、OV82、PDAC105、UCEC95，总计1,027。这里是三个矩阵病例 ID 的交集，不是每个基因均有1,027个观测。544病例具有多个 Primary Tumor 记录；无组织块或 aliquot 一一对应证据。

GENCODE v34 SHA256=941926bde63e86f4eebbd29a8f747937288750da6b7dda8b21a920980c38b6e1。唯一 MANE 优先；仅无 MANE 时使用唯一 APPRIS principal-1。候选10,795；候选内 MANE9,927、APPRIS868。历史冻结 principal 清单和模型记录一致。

BRCA isoform、UCEC gene RNA、PDAC CNV 必须走 phase0_6/repaired，不能恢复使用损坏旧下载。common.acquisition_path 明确此分流。run_phase1a.fit_rows 的 finite protein/CNV/purity/logG/P 掩码可重建主要模型基因级病例成员；不能从汇总表反推全部敏感性成员。

上游恢复有边界：复核当前 LinkedOmics LSCC portal，仍标记 upper-quartile-normalized log2 FPKM；检索原始资源论文及 LinkedOmicsKB 论文，并尝试全文 XML、官方下载页面。访问结果保存在 upstream_access.json、provenance_access.json。未找到本文件的明确伪计数/截断代码。其他 TPM log2(x+1) 文件不能替代这份 FPKM 定义。WES_purity 的逐癌种算法及蛋白矩阵精确归一化仍未闭环，不把相关研究用 CNVEX 等方法的记录移植为本项目事实。

真实稿件来源为下载目录中的 Main manuscript.docx、Cover letter.docx、Supplementary materials.docx、Supplementary tables.xlsx、Supplementary data .xlsx。未找到指令列出的完全相同版本后缀名；按最新现有提交件审计，全部路径、SHA 和工作表名见 submission_inventory.json。主稿和补充材料已提取只读文本；没有改写。

GitHub v1.0.0 commit=78db0ac8910f75e7925e04add29f7f3fd293082a，Zenodo version DOI=10.5281/zenodo.24279929。本地归档 ZIP 的205项 payload 全通过自身 SHA 清单；在线 GitHub API 受速率限制、Zenodo403，本轮在线状态 UNKNOWN。后续文字修订和诊断不等于已归档内容，不能覆盖 v1.0.0。''')
measure=[('RNA transform','PARTIAL','log2 FPKM label; floor/pseudocount unresolved','conditional two-representation arithmetic study only'),('Literal A/B','VERIFIED_ARITHMETIC','2^Y and 2^Y-1; 0 maps to1/0','neither identifies original transcript abundance'),('RSEM versus G','PARTIAL','RSEM UQ1500; G sums measured inverted FPKM','rank correlation is not measurement equivalence'),('WES_purity','UNKNOWN_ESTIMATOR','numeric field documented; exact estimator not recovered','residual confounding possible'),('Protein normalization','PARTIAL','filename reference intensity; portal MS1 intensity label','do not call absolute or isoform protein'),('Pairing','PARTIAL','case-level intersection1027','aliquot/tissue block UNKNOWN'),('Annotation','PASS','v34 frozen mappings;10795 candidates','reference identity is not tumor dominant isoform'),('Eligibility','PASS','N>=71; complete cases; numerical checks','outcome observability selection'),('Case membership','PASS_PRIMARY','deterministic mask in fit_rows','sensitivity masks need separate reconstruction')]
tsv('MEASUREMENT_QUALIFICATION',['item','status','evidence','interpretive_limit'],measure)
md('UNRESOLVED_DATA_LIMITATIONS','''最严重限制是原转换不可识别。A 中全零向量对应 G=转录本行数和等比例，B 中 G=0 无法定义比例；两者均不能重建未知的真实低表达分布。因此仅允许同时报告两种表示条件下的关联与预测，不将一致性当作测量真值认证。该限制不阻断条件性计算研究，但阻断“真实转录本使用的生物效应大小”结论。

无法靠现有矩阵补救：read-to-transcript量化不确定性、组织块一致性、蛋白异构体丰度、实际功能损失、完整批次信息、绝对蛋白归一化流程、外部验证。完整病例假设也无法仅凭观察数据检验。可计算补救的是样本内乐观偏差的模型条件校准、基因支持组成差异、病例外预测、数值有效性和不确定性报告；均不能消除上述测量限制。''')
sel=S['selection'];m=list(csv.DictReader((E/'selection_measurements.tsv').open(),delimiter='\t'));p=[x for x in m if x['layer']=='protein'];rn=[x for x in m if x['layer']=='rna_gene'];j=list(csv.DictReader((E/'pairwise_jaccard.tsv').open(),delimiter='\t'))
md('COMMON_GENE_SELECTION_AUDIT',f'''真实历史状态集合审计：A 十癌种交集3,200；B 交集3,126；严格20组合交集3,126，占候选28.958%。B 的成功集合在每个癌种均为 A 的子集。逐癌种数量及覆盖率见 CROSS_CANCER_GENE_SUPPORT_AUDIT.tsv；190组两两比较见 evidence/pairwise_jaccard.tsv，Jaccard范围 {min(float(x['jaccard']) for x in j):.4f}–{max(float(x['jaccard']) for x in j):.4f}。逐基因状态在 gene_membership.tsv，可重算而非只看总数。

严格集 MANE 2,965/3,126（94.85%），候选9,927/10,795（91.96%）；APPRIS161和868。两组转录本行数中位数均3，并不证明全部分布相同。

从已校验矩阵分行读取，未拟合任何效应。严格集各癌种蛋白观测比例均值范围 {min(float(x['mean_observed_fraction']) for x in p if x['group']=='strict20'):.3f}–{max(float(x['mean_observed_fraction']) for x in p if x['group']=='strict20'):.3f}，其余候选明显更低；原始逐癌种对照见 selection_measurements.tsv。缺失整行按观测覆盖0；蛋白丰度比较仅对有数值的基因取基因内中位数后再汇总，不能视为全候选无偏比较。严格集的蛋白和 RSEM 水平更高。RSEM 仅为独立的发布表达尺度代理，不冒充重构 G 的分布比较。没有重构 G 的组间强度结果，记为尚未审计。

适用总体是跨10癌种、两种表示都可估计且通常更易检出的基因，不是所有癌症基因。共同集不解决病例支持或测量误差，亦不能仅靠 I² 下降断言生物异质性消失。''')
md('COMMON_GENE_ANALYSIS_PROTOCOL','''冻结目标：以严格20组合3,126基因为主共同集，A-only3,200和B-only3,126为补充。每癌种每表示均作无权基因平均；不按效应筛选。原成功集结果继续原样保留。

先重建病例掩码并逐条核验 n_complete、状态与归档一致。A/B 配对病例敏感性用各基因两种完整掩码交集，同时重拟合 M0/M1；两种表示在同一配对病例上都要求原始 N>=71。失败记录并报告目标集减少量。癌种内 A/B 共同基因分析与跨癌种交集分开命名。

病例级删除重估平均的不确定性，采用 JACKKNIFE_VALIDITY_REVIEW 的严格规则，不直接挪用旧 SE。共同集主推断要求所有原定基因的所有删除拟合有效；任何失败则该目标 CI 标记不可估计，不动态删除基因维持“成功”。预定义设计稳定集作为单独敏感性，不替换主目标。

REML 和原始 Hartung–Knapp公式沿用 models.reml_meta：CI用t(k−1)，PI用t(k−2)。报告τ²、τ、I²、Q、癌种点估计和区间；τ²在不同目标间比较仅作描述。另报modified HK（q至少1）敏感性，清楚区分于历史公式。若SE缺失或非正，不任意添加小常数，暂停相应汇总。

样本量与覆盖比较为描述性；不启动十癌种高维meta回归。预定义共同完整病例N>=75敏感性以考察低N影响，同时报告OV纳入变化；不能追逐使异质性下降的样本量截点。''')
md('FINITE_SAMPLE_BIAS_AUDIT','''经典条件零效应下，RSS0−RSS1与RSS1除以同一σ²分别独立服从χ²1和χ²ν，ν=df_residual_M1。因此partial R²~Beta(1/2,ν/2)，期望1/(ν+1)，不是零。该推导要求固定满秩嵌套设计、一个新增自由度、独立同方差正态误差及不依结局择优筛选。

历史 models.fit_nested 已保存 expected_null_partial_r2 和 null_excess_partial_r2。S8历史癌种平均参考范围0.0098351–0.0136075，非每个基因的极值。原合并均值A0.0248099285、B0.0239638545，原始I²0.9182448、0.9099705，预测区间下界约0.01642。有限样本参考占原始增量不可忽略，但不能直接对合并均值减一个常数得到新的推断。

S8只有描述均值，无正式 null-excess CI/随机效应推断。合成80病例、256正态结局测试均值0.012766，对照理论0.013158，MCSE0.001140；183个负null-excess保留。该小测试验证算术，不验证实际异方差或CI覆盖。真实数据未做新拟合。''')
md('NULL_EXCESS_ANALYSIS_PROTOCOL','''每个原定目标集、癌种、表示，逐基因 e_g=partialR²_g−1/(n_g−rankM1+1)，保留全部负值。主目标是e_g的无权均值。它是模型参考以上的增量，不命名“无偏生物学效应”。不沿用0.02，不设事后实践阈值。

每次病例删除对受影响基因重算partialR²、有效n、rank和参考值；不能固定原参考值后仅对raw部分Jackknife。未使用该病例的基因保持原值。按严格数值有效性检查和固定分母规则，SE=sqrt((m−1)/m*sum((delete_mean−delete_average)^2))；CI为全样本均值±t(m−1)*SE。病例相依和纳入不连续使该CI仍需经验校准，不能先称为有效。

分别为原成功集和严格共同集做REML/HK及PI；A/B不合并为独立研究。并列报告raw、解析reference和excess，保留原raw端点定义。分析是否高于零属于新增估计；若两表示任一CI跨零，不能称两者共同支持超参考增量。固定设计选择条件、缺失条件及校准失败均随表报告。''')
md('EMPIRICAL_NULL_CALIBRATION_PROTOCOL','''此方案未获真实数据全量模拟授权。未来需要独立批准后才执行。固定所有病例顺序、每个基因的缺失掩码、真实RNA/CNV/purity/P设计和目标集合。在M0下生成Y*=fitted0+e*，不重新下载或重选有利基因。

主经验参考采用HC2残差wild bootstrap：e*_gi=e_gi/sqrt(1−h_gi) * w_i。同癌种同次模拟共享病例级Rademacher权重w_i；A/B也共享病例编号对应权重。基因只取自身掩码上的权重。保留异方差形状和重叠病例上的残差依赖近似，不能声称恢复缺失病例间协方差。高杠杆1−h<=1e−8则该目标校准失败，不截断以掩盖。HC3单独作为敏感性。

残差置换只在同方差/交换性合理时作敏感性。缺失掩码不同时，共享病例置换不能简单映射到各基因可用行：只在完全相同掩码块内实施同一置换，块间相关不保留，明确此限制。独立逐基因置换不得宣称保留跨基因依赖。正态参数零效应用于理论算术基准，不能替代wild结果。

冻结B=2,000，每癌种×方法随机流由SeedSequence([20261128,癌种排序号,方法号])生成；索引排序使用BRCA,CCRCC,COAD,GBM,HNSCC,LSCC,LUAD,OV,PDAC,UCEC。报告均值、SD、2.5/97.5分位、raw对解析参考偏移、observed−empirical-null-mean，以及尾概率(1+超越次数)/(B+1)。尾概率最大MCSE0.01118；均值MCSE为模拟SD/sqrt(B)，目标<=0.0005。若不达标报告不确定，不自动加模拟次数或改阈值。任何数值无效都保留失败记录；目标级失败率>1%则整项BLOCKED；即使<=1%也不得只删除失败并视为固定集完整推断，另报失败范围，主校准不通过。

设计资格预检一次、固定纳入为主；另审计把完整原纳入过程重放后的变化，二者估计对象不同。不能通过模拟蛋白缺失以替代固定掩码主方案。真实矩阵零效应分布不证明备择下CI覆盖。CI资格另外设计纯合成32基因、N=80/100、同方差/异方差/共享因子三情形，每情形500外层重复，内部完整病例Jackknife；95%覆盖MCSE约0.00975，预定可接受0.925–0.975，同时记录偏差、区间宽度、失败率。此完整覆盖实验也待另行授权。

当前仅synthetic_checks.py执行了256个小正态结局和近共线反例；没有上述全量模拟结果。''')
md('JACKKNIFE_VALIDITY_REVIEW','''历史1,992次删除复现、20组合SE和meta复现 PASS，含103个基因×删除失败、97个含遗漏的重复、14个组合受影响、分母最多减少1–3。历史原因97次低变异/非有限设计、6次秩不足。来源phase4h/reports/jackknife_reproduction_report.md。原重复成功指程序能完成，不是所有基因都有效，也不是CI覆盖校准。

源码对比：fit_nested 检查蛋白变异、标准化设计、SVD秩、残差P RSS阈值1e−18*max(1,P′P)、RSS0和相关平方交叉验证；partial_r2_fast 未独立执行残差P及全部完整检查。合成近共线测试中完整函数NO_RESIDUAL_P_VARIATION而fast返回0.01428746，证实资格差异而非推测。

后续必须用同一完整有效性谓词进行点估计和删除拟合，固定目标基因、固定原病例掩码，删除时不重用N>=71门（71删到70仍可估计），但须df>0且数值有效。浮点比较统一1e−10+1e−8*abs(reference)，严重RSS逆序报错。记录每次case、gene、状态、rank、df、RSS、残差P、分母。

主固定集任一删除失败，CI不可估计，不能把失败值置零或静默减分母。预定义仅依协变量的全删除稳定子集单列敏感性，其点估计亦在此子集重算。历史变分母程序仅作复现基线，不能继续作为新固定总体推断。后续比较新旧SE及HK，不修改旧结果。病例独立假设、缺失选择、低N、非线性有界统计量都可能影响覆盖，需要前述覆盖实验；技术复现不能替代。''')
md('OUT_OF_SAMPLE_VALIDATION_PROTOCOL','''Phase2设计，未执行。每癌种以三矩阵病例交集为拆分框架，按病例ID排序，重复10次五折。随机种子SeedSequence([20261128,癌种序号,重复号])，重复号0–9。全部基因及M0/M1共享分折；A/B共享病例分折但可能有不同可用掩码。配对A/B敏感性再取掩码交集。

候选框架只按冻结注释10,795定义；不得用全样本成功集或严格共同集筛选主要预测目标。每折训练完整病例>=50，训练蛋白变异及完整数值检查通过才预测；N=71是历史全数据门，不机械套用于约62个训练病例的OV。标准化均值/SD、任何过滤都只看训练数据。测试蛋白仅用于计算损失；不按测试方差、相关或增量正负选择基因。缺失不填零。

主指标采用可评价测试病例的配对平方误差改善：ΔR²_pred=(SSE0−SSE1)/D，D=sum((y_test−training_mean_y)^2)，对应训练均值截距基线。每个基因先跨折加总同一次重复的SSE与D后取比，不能平均折R²。各折仅使用同一M0/M1可预测且结局观测的病例；报告可预测覆盖、训练失败和D=0的NA。D=0不影响配对绝对/平方损失差的报告。另报ΔRMSE=RMSE0−RMSE1、ΔMAE=MAE0−MAE1，正值均代表改善。保留负值。

每重复癌种级先对可估计基因无权平均；同时报告每基因被评价次数及病例覆盖。该总体随训练资格变化，不能称为固定3,126基因总体。固定共同集只作事后标明选择条件的敏感性。训练失败数值须透明报告，不能隐藏难预测基因。若一个癌种没有可估计目标，保留不可估计，不删除癌种制造阳性。

10次重复用于描述拆分敏感性，不能当10个独立样本，50折更不是独立观测；本方案主要给点估计、重复范围和病例配对损失分布，不作折级t检验或将重复SE喂入meta。正式预测CI需另外授权病例级外层重采样并重跑整套CV；同病例多份副本必须在同折，避免泄漏。所有评价为同队列病例外验证，无外部队列证据。''')
md('PROTEOMICS_BIOLOGICAL_VALUE_ASSESSMENT','''优先回答哪些测量与分子属性关联解释增量，而非寻找功能损失。MANE/APPRIS和P变异量可行；转录本数、蛋白可检测性是必要调整因素。复合物成员需冻结CORUM版本和映射；半衰期需可靠实测资源和细胞背景，目前未建立可用注释输入，暂不进入主分析。

历史S2−S1调整差A0.004644、B约0.004697，点估计低于原0.005参考、CI跨该参考；统计非零不等于功能损失，也不支持绝对“无关联”。S2=4829、S1=4779、S0=1181、未解析6；无isoform-specific level3证据。既有序列和域信息可复用，但不提高为实测蛋白产物。

假设及资格先于检验冻结。连续P变异、log转录本数、测量覆盖、表达代理、样本数、注释机会和癌种必须进入预定义比较；P变异本身影响可估计性，相关并非机制。优先连续变量和全适用总体，拒绝先取高增量尾部再寻找有利富集。若进行预定次级检验，对全部假设×A/B×方向统一BH，报告原P和q。基因跨癌种重复依赖用基因聚类稳健方差或基因块重采样；病例不确定性仍需对应处理，不把行当独立基因。

仅有2个注释大组或覆盖偏倚严重时，先描述，不强作功能结论。无GO/KEGG撒网、预后、免疫、药敏或无关深度学习扩展。''')
tsv('SECONDARY_ANALYSIS_PRIORITY',['analysis','priority','qualification','hypothesis_and_controls','multiplicity'],[
('MANE/APPRIS','P1','available;imbalanced','annotation source;control expression,coverage,transcript count,cancer','BH all secondary tests and A/B'),('P variability','P1','available summaries;gene-level reconstruction needed','continuous SD;control N and coverage;not mechanism','same family'),('Transcript count/detectability','P1','available','selection/control analysis;not independent validation','same family'),('Structural S2/S1','P2','available historical result','reuse restrained contrast;adjust annotation opportunity','same family'),('CORUM membership','P2 CONDITIONAL','version and ID mapping not frozen','stoichiometry hypothesis;coverage/expression controls','same family'),('Protein half-life','DEFER','no qualified matched annotation','tissue mismatch and confounding unresolved','not tested'),('High-increment gene enrichment','DEFER','selection risk','no fishing;continuous prespecified annotation comparison instead','not tested')])
md('JOURNAL_OF_PROTEOMICS_REVISION_BLUEPRINT','''暂定标题：The Incremental Explanatory Value of Principal Transcript Usage for Protein Abundance Across Ten Cancer Proteogenomic Cohorts。

Title保持估计目标；Abstract并列历史raw、待获得校准和预测，不以0.02单一阈值领衔。Introduction压缩通用异构体背景，直接定位竞争研究后剩余问题；Methods明确测量、缺失、固定集、数值判定和训练/测试分离；Results先数据资格，再raw、共同支持、null-excess、预测、最后条件注释。Discussion解释小平均增量及跨队列差异，将检测性与生物差异分开，比较直接竞争者；Conclusion依实际校准和预测结果决定可保留的解释价值。Highlights只写最终得到的结果；Cover Letter具体说明边界性价值及与Arnaout等的差异，不能保证临床意义或首次性。本轮均未改写。

|图|内容|必要输入/状态|
|---|---|---|
|1|设计与测量层次|病例匹配、RNA表示、基因蛋白结局；可用|
|2|raw及零效应参考|历史raw；正式excess待计算|
|3|癌种效应及REML/HK|历史raw与新增excess并列；后者未估计|
|4|原始/共同集异质性|集合已有；共同集效应、τ²和PI待授权|
|5|病例外预测|全部待Phase2授权，不画占位假结果|
|6|条件生物注释|需通过注释资格和校准；不支持则移补充|

补充材料保留完整状态、缺失、成员、失败、种子、MC误差及全部负结果。原论文已有正确句子不为转投强改。正式全文改写前再做结构/引文密度审计；当前仅测量现有结构，不为了达到参考文献数扩充引用。''')
md('COMPUTATIONAL_FEASIBILITY_REPORT','''实测硬件：16 GiB内存、10逻辑CPU；项目约4.7GB；外置盘可用约2.8TiB。历史文件哈希2,399个；无需删旧文件或改swap。

线程固定1：OMP/OPENBLAS/MKL/VECLIB/NUMEXPR均1。逐癌种处理，只加载目标基因和病例；原矩阵按行流读，gene×case双精度数组约8.6MB/1万基因×108例，一组6–12数组约52–104MB；108,777转录本×121例完整矩阵约105MB，避免重复字典和全癌种常驻。预估Python含解析、QR和临时数组峰值1–3GiB，硬门6GiB（估计，非实测峰值）；超过则缩小gene块至128，不并发癌种。

共同集Jackknife约3126×1992=623万受影响上界拟合；原全集约千万量级，允许完整SVD优先准确，未来小规模计时后才给可靠工时。CV10×5×215,900癌种表示候选基因上界约1,080万模型对；使用训练资格后可能减少。经验零效应B2000约2.2亿gene×replicate，必须固定设计预缓存QR、每块128–256基因、每批32次共享权重，不能在每次内部再做全真实数据Jackknife。

未来工时暂估共同集数小时、全部稳健推断半天至数天、CV数小时至一天、经验模拟数小时至数天，均未经计时验证，不承诺。Phase1先做最小充分任务，不能自动扩大到上述全部量。

磁盘预算：重构缓存<2GB、删除/失败和CV摘要<5GB；模拟只留摘要和必要校准样本，预计总新增<10GB，禁止保存全部gene×replicate×case蛋白数组。以癌种/表示/方法/批次建立完成清单，每块写临时文件原子重命名，保存输入hash、协议hash、随机流索引、行数和checksum；恢复时逐项验证，不因文件存在就跳过。日志与缓存必须留在授权修订目录。''')
gates=[('G1','PASS','official scope explicitly permits computational integrated proteomics; detailed author guide blocked'),('G2','PARTIAL','distinct conditional estimand remains; broad novelty weakened by direct competitors'),('G3','PARTIAL','reproducible matrices; transform,purity estimator,normalization and tissue match unresolved'),('G4','PASS','strict common support3126; detectable-gene selection documented'),('G5','PARTIAL','analytic reference defined; new fixed-set SE and CI calibration not performed'),('G6','PARTIAL','shared-weight protocol and synthetic smoke viable; real calibration not authorized or passed'),('G7','PASS','within-cancer repeated CV design feasible; no prediction results yet'),('G8','PARTIAL','resources sufficient for bounded work; biological added value remains conditional')]
tsv('PHASE0_GATE_DECISIONS',['gate','status','evidence'],gates)
md('PHASE1_FROZEN_ANALYSIS_PLAN','''版本1，冻结于Phase0交付；不是执行授权。依次：1核验成员及完整/快速有效性一致；2严格3126基因集合主目标和原成功集并列；3严格病例Jackknife、REML/HK、PI；4逐删除重算解析null-excess参考及推断；5原A/B共同病例敏感性与设计稳定集敏感性。原raw端点及历史数字保持不动，所有新增估计单列。

采用各专题协议的固定集、失败停止、阈值和随机规则。共同集无效不能换集后仍称同一主目标。两表示分别报告，不挑有利表示。历史0.02仅适用于raw历史解释，不适用于excess或预测。病例独立和测量条件必须明示。

最小充分Phase1为共同支持和解析excess推断的数值修补及描述比较；不含全量经验模拟、CV、扩展注释、全文改写、公共仓库更新。经验模拟需要单独授权并先验证资源；Phase2 CV另审。任何主要目标CI不可估计或两表示相反，进入人工复核，禁止自动追加救援。协议变更须新版本并说明变更发生在何种结果可见之前。''')
md('PHASE0_EXECUTIVE_REPORT','''裁决：LIMITED_REDESIGN。适合以有边界的统计与测量研究继续评审，不具备直接转投的完成资格。

1. Journal of Proteomics范围合适；具体作者要求仍有UNKNOWN，不能声称已满足投稿规范。
2. 创新剩在预定义比例的条件增量及可信评价边界；普通CPTAC RNA预测已经有直接竞争，未建立新异构体蛋白测量或功能发现。
3. 可计算补救：共同基因组成、解析null-excess、病例级不确定性实现、数值资格、病例外预测。经验校准尚未通过。
4. 无法从当前矩阵恢复原log转换、read量化不确定性、aliquot匹配、绝对蛋白处理流程和功能验证。双表示可用于条件性关联/预测，不能当真实比例的点识别。
5. 真实共同规模：A3200、B3126、严格AB×十癌种3126，约29%候选。主群体明显偏高表达、易检出。
6. 正态同方差零效应参考可解析推导；真实误差结构下的可信校准需要共享病例wild和覆盖检查，当前只有小合成测试。
7. 重复五折可行，必须训练内资格和预处理，不能把50折视为独立样本；没有任何新增预测结果。
8. 值得投入有限资源先完成严格共同支持和解析excess推断的资格修补；不值得先做大规模注释筛选或重写包装。
9. 最小充分下一步见PHASE1_FROZEN_ANALYSIS_PLAN，需人工审核后授权。原始均值A0.024810、B0.023964及高I²原样保留；预测区间均跨到0.02以下。新实证结果不足时，应保留负结论或停止转投。

所有新增文件仅在Phase0目录；主稿、补充材料、公开版本未修改。本轮没有真实数据模型重拟合、共同集效应推断、正式excess CI、CV或全量模拟。''')
# Existing structure diagnosis only; no revisions
text=(E/'Main manuscript.txt').read_text();lines=text.splitlines()
def segment(a,b):
 i=lines.index(a);j=lines.index(b,i+1);return '\n'.join(lines[i+1:j])
i=segment('Introduction','Materials and Methods');d=segment('Discussion','Conclusions') if 'Conclusions' in lines else segment('Discussion','Supplementary information') if 'Supplementary information' in lines else ''
refs=lines[lines.index('References')+1:];diag={'introduction_words':len(i.split()),'discussion_words':len(d.split()),'discussion_introduction_ratio':len(d.split())/len(i.split()) if i else None,'reference_entries':sum(bool(re.match(r'^\d+\. ',x)) for x in refs),'intro_citation_markers':len(re.findall(r'\[[^\]]+\]',i)),'discussion_citation_markers':len(re.findall(r'\[[^\]]+\]',d)),'action':'diagnosis only; no manuscript editing'}
(E/'structure_diagnosis.json').write_text(json.dumps(diag,indent=2))
print('Reports written',len(list(O.glob('*.md'))))
