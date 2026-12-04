from util import *
rows=[
 dict(journal='BMC Genomics',priority='FIRST',scope_fit='HIGH: transcriptomics and proteomics',negative_descriptive_fit='HIGH: validity-based editorial criterion',innovation='Sound specific question and supported analysis; narrow contribution acceptable for consideration',mechanism='No universal experimental mechanism requirement stated on reviewed scope page',external_validation='No blanket external cohort requirement stated; internal-only limitation must be explicit',independent_value='Annotation-defined principal proportion, explanation/prediction separation and representation-dependent extrapolation',revision='Rebuild narrative around limited in-sample information and no consistent average held-out gain; full support/coverage disclosure',CAS_version='2025-03-20 upgraded; secondary public verification',CAS_major='Biology 2',CAS_minor='Biotechnology & Applied Microbiology 2; Genetics & Heredity 3',official_source='https://link.springer.com/journal/12864/aims-and-scope',ranking_source='https://www.booksci.cn/journal/9030.htm'),
 dict(journal='PLOS ONE',priority='BACKUP_1',scope_fit='HIGH: broad original research',negative_descriptive_fit='HIGH: technical validity and conclusions supported by data',innovation='Original contribution required; significance/positive result not a substitute for rigor',mechanism='Not universally mandated by reviewed publication criteria',external_validation='Not universally mandated; conclusions limited to evaluated cohorts',independent_value='Focused reproducible incremental predictor evaluation',revision='Same restrained narrative; adapt reporting and supporting-information presentation',CAS_version='2025-03-20 upgraded; secondary public verification',CAS_major='Multidisciplinary 3',CAS_minor='Multidisciplinary Sciences 3',official_source='https://journals.plos.org/plosone/s/criteria-for-publication',ranking_source='https://m.booksci.cn/journal/20189.htm'),
 dict(journal='Journal of Proteomics',priority='BACKUP_2',scope_fit='HIGH: protein bioinformatics and multiomics',negative_descriptive_fit='MODERATE: no exclusion of negative studies identified; contribution must matter to proteomics',innovation='Official scope encourages innovative computation and new biological insights/translational relevance',mechanism='No blanket wet-lab rule identified; absence of new biological mechanism weakens positioning',external_validation='No blanket requirement established from accessible scope; internal-only study is a limitation',independent_value='Predictor-specific limitations and extrapolation audit; no new pathway/function mechanism',revision='Lead with proteogenomic interpretation and model support; do not claim technological innovation',CAS_version='2025-03-20 upgraded; secondary public verification',CAS_major='Biology 3',CAS_minor='Biochemical Research Methods 2',official_source='https://shop.elsevier.com/journals/journal-of-proteomics/1874-3919',ranking_source='https://www.booksci.cn/journal/16891.htm'),
 dict(journal='Journal of Proteome Research',priority='NOT_SELECTED',scope_fit='HIGH: multiomics/global protein analysis',negative_descriptive_fit='MODERATE: technically sound negative analysis still must satisfy originality and field value',innovation='Originality, technical quality and importance to the field explicitly assessed',mechanism='No blanket experiment mandate; present work lacks mechanistic advance',external_validation='No blanket external cohort mandate identified; no validated generalization claim',independent_value='Narrow incremental predictor question; less compelling as a new proteomics method',revision='Substantial positioning effort without a corresponding new substantive claim; do not add unrelated analyses',CAS_version='2025-03-20 upgraded; secondary public verification',CAS_major='Biology 2',CAS_minor='Biochemical Research Methods 2',official_source='https://researcher-resources.acs.org/publish/author_guidelines?coden=jprobs',ranking_source='https://m.booksci.cn/journal/48.htm')]
write(O/'JOURNAL_COMPARISON.tsv',rows)
(O/'FINAL_JOURNAL_SELECTION.md').write_text('''# 最终期刊选择

核查日期：2026-11-28（Asia/Shanghai）。首选 **BMC Genomics**，备选依次为 **PLOS ONE、Journal of Proteomics**。Journal of Proteome Research完成比较但不列入本次备选。该排序是对现有研究与编辑标准的匹配判断，不是录用概率或已获期刊认可。

## 官方范围与适配性

BMC Genomics明确覆盖转录组学和蛋白质组学，并以科学有效性、明确问题、合适的方法和分析作为判断依据，不按预期关注度或影响力决定。本文的窄问题、完整阴性预测结果和可复现诊断与这一取向最贴合。[官方范围](https://link.springer.com/journal/12864/aims-and-scope)

PLOS ONE的正式标准强调原创研究、技术质量、充分报告和结论与数据相符，适合保留阴性及描述性结果。[发表标准](https://journals.plos.org/plosone/s/criteria-for-publication)

Journal of Proteomics范围涵盖蛋白质组学、计算方法和多组学；官方介绍特别鼓励带来新生物学见解或转化相关性的多组学整合。本文方向契合，但贡献主要是单个预定义预测量的性能边界，新生物机制证据有限，因此列为第二备选。ScienceDirect范围页访问受限，已采用Elsevier出版社可访问的本刊正式介绍核验。[出版社本刊介绍](https://shop.elsevier.com/journals/journal-of-proteomics/1874-3919)

Journal of Proteome Research涵盖多组学和蛋白信息学，明确按原创性、技术内容和领域价值评审计算论文；现有研究不宜包装为新预测方法或机制发现，竞争定位较弱。[官方作者指南](https://researcher-resources.acs.org/publish/author_guidelines?coden=jprobs)

以上公开页面未列出适用于所有研究的湿实验或外部队列硬性要求。这仅表示没有查到普遍条款，不表示编辑不会针对本稿提出验证要求。不得为抬高期刊层次追加无关补分析。详见JOURNAL_COMPARISON.tsv的逐维评价。

## 与直接竞争文献的实质差异

Arnaout、Helms和Papazian（2026）使用1,351个匹配样本（含328个正常组织），对5,447个基因建立跨癌种模型，以自身及STRING互作基因的转录表达、癌种和组织状态预测蛋白，采用五折预测相关系数评价。本项目只分析1,027例肿瘤，按癌种拟合，以总RNA、纯度、CNV为基线，评价一个注释确定的主要转录本比例的嵌套增量，使用重复病例级交叉验证与共同基线ΔR²。二者问题和评价总体不同，不能直接比较性能高低。[Arnaout等原文Methods 4.1–4.2](https://onlinelibrary.wiley.com/doi/full/10.1002/pro.70806)

独立价值在于把有限样本内解释量与实际病例留出表现放在同一预定义预测量上比较，并记录RNA表示和支持变化如何暴露外推风险。不能声称首次用转录组预测蛋白、发现新功能机制，或优于互作网络模型。相关预测任务已有[DREAM研究](https://doi.org/10.1016/j.cels.2020.06.013)和[Srivastava等研究](https://doi.org/10.1371/journal.pcbi.1010702)。

## 中科院分区：版本与来源

下表明确采用公开可核验的**2025年3月20日中科院升级版**。本轮没有机构账号直接读取官方授权数据库；等级经公开二级来源核验，机构认定仍以其订阅版本为准。2026新锐分区为另一套体系，不冒充中科院2026版。JCR Q1/Q2也不作为中科院等级。

| 期刊 | 中科院大类 | 中科院小类 | 来源 |
| --- | --- | --- | --- |
| BMC Genomics | 生物学2区 | 生物工程与应用微生物2区；遗传学3区 | [2025表](https://www.booksci.cn/journal/9030.htm) |
| PLOS ONE | 综合性期刊3区 | 综合性期刊3区 | [2025表](https://m.booksci.cn/journal/20189.htm) |
| Journal of Proteomics | 生物学3区 | 生化研究方法2区 | [2025表](https://www.booksci.cn/journal/16891.htm) |
| Journal of Proteome Research | 生物学2区 | 生化研究方法2区 | [2025表](https://m.booksci.cn/journal/48.htm) |

## 实际修改工作与停止点

在主要指标和异常预测均通过核验的前提下，建议进入BMC Genomics定向改稿审核：重构解释与预测的主线、保留原始极端均值并配套分布/诊断、清楚区分原始S2与事后稳定集合、收紧功能与外推表述。先完成内容改稿，后按所选期刊检查投稿格式。无需追加全量模拟、CV、模型或富集。本轮仅生成蓝图，未改写主稿、未提交、未更新公开归档。
''')
