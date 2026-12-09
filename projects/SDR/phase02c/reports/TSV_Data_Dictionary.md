# Phase 02C 表字段说明

所有表为 UTF-8 制表符分隔文本。NA 表示缺失、该方法不提供判定或指标无可用分母。True 和 False 为布尔值，多 ID 通常用分号相连。坐标为 1-based 闭区间，蛋白长度单位 aa，基因组重叠单位 nt，模型得分单位 bits。

| 表 | 行单位 | 字段及分母 |
|---|---|---|
| input_manifest.tsv | 原文件 | path 为项目相对路径，source_stage 为来源阶段，bytes、sha256 为实际值，recorded_sha256 为历史清单值，status 为本次核对状态。 |
| method_member_matrix.tsv | 物种、基因座 | protein_id、transcript_id 保留全座异构体。A 原多 Pfam，B 扩库沿用原联合规则，C 改进联合，D 加入局部树。主方法在座内任意异构体获准即为真。method_union 和 method_intersection 是 A–D 基因座并集与交集。legacy 和 phase02 对应早期方法。expanded_blastp、calibrated_family_hmm、auxiliary_far 为证据组件。以 family 结尾的列是已获准异构体的唯一可用家族。historical_reference_status 和 historical_record_ids 记录映射分母与键。known_control_status 使用序列一致的开发对照。expected_family 是可比的历史家族。final_evidence_level 为改进规则加树后的座状态。evidence_sources、conflict_reason 保留依据及差异。 |
| method_transcript_matrix.tsv | 物种、基因座、蛋白、转录本 | 与座矩阵对应的方法布尔值在单异构体计算。status 为联合规则身份，phylogeny 列为局部树评估，Pfam、HMM 及正负 BLAST 列为证据。integrity 为序列完整性观察。 |
| method_discordant_audit.tsv | 基因座 | 列同基因座矩阵。入表理由见 conflict_reason，包含历史命中差、规则与组件差异、家族分歧、对照错误和竞争模型。 |
| method_metrics.tsv、panel_metrics.tsv | 评估范围、方法 | admitted 为获准单位数。historical_hit/total 只计可唯一映射的历史座。TP/FN 来自实验阳性，TN/FP 来自困难阴性。precision=TP/(TP+FP)，recall=TP/(TP+FN)，specificity=TN/(TN+FP)，false_admission=FP/(TN+FP)，F1=2TP/(2TP+FP+FN)。MCC 为 Matthews 相关系数。95ci 列为 Wilson 下限与上限。family_correct/assigned/total 为正确、获准并给家族及具可比较家族真值的单位数。unresolved 是未获准且改进证据仍为歧义的单位。对照面板每个连通簇只用一条代表。 |
| independent_positive_panel.tsv、hard_negative_panel.tsv | PDB 实体或 UniProt 对照 ID | accession、protein_name、species、SDR_family、label、experimental_evidence 和论文 DOI/PMID 记录真值来源。sequence_representation 区分实验构建体和 UniProt 序列。sequence_length、sequence_hash 指实际评分序列。cluster 为同源连通分量，partition 为纳入或排除状态，representative 控制去重，linked_prior_count/examples 记录与历史参考的连接。 |
| panel_method_outcomes.tsv | 面板代表 | panel_id 与 cluster 为关联键，保存各方法、家族、真值、模型与结构域证据和树评估。known_control_status 为实验标签。 |
| hmm_family_calibration.tsv | 家族、模型、来源 | previous_status 为 02B 原判定，phase02c_status 是本次开发结论。training_rows/seed_clusters 为训练规模。calibration 的 target、other、negative 为三种簇分母。alignment_columns 为比对长度，occupancy_80_columns 与 conserved_90_columns 为覆盖和保守列数。floor、ceiling 和 gap 为目标最低分、竞争最高分及差值。weakest_target、strongest_other 为边界成员，shared_label_clusters 是跨家族簇。 |
| hmm_threshold_comparison.tsv | 模型、阈值类型 | policy 区分 GA、TC、原自定义与探索性阈值。sequence_bits 和 domain_bits 同时通过才计命中。target_detected、other_SDR_admitted、hard_negative_admitted 使用三种不同分母。availability 表示阈值有无定义。 |
| hmm_strict_negative_scores.tsv | 模型、严格阴性代表 | sequence_bits/domain_bits 为定阈完成后的独立面板得分。 |
| member_case_resolution.tsv | 病例 | historical、previous 列为历史记录与前期解释。current_gene_ids 是登记映射，candidate_genes 加入局部匹配邻座。new_hsp_query_coverage 按坐标并集计算。same_historical_strand_hits 是与旧 GFF 同链的 HSP 数，outside_CDS_homology 是当前 CDS 外的高一致性窗口证据。method_A–D 是原映射座结果。status 和 interpretation 给出结论及保留争议。 |
| member_case_isoforms.tsv、member_case_genomic_hsps.tsv | 病例异构体或 HSP | 异构体表含 GFF3 外显子、CDS、相位和方向。cds_translation_match 为官方 CDS 翻译，genome_cds_translation_match 为根据基因组与注释拼接翻译。local 和 aligned 字段是历史序列和当前蛋白的局部比对。HSP 表含 BLAST 坐标、读框、链和与同链外显子或 CDS 的 nt 并集重叠。 |
| vitis_historical_mapping.tsv、vitis_mapping_links.tsv | 历史转录本或历史/候选连接 | v0/v1 使用同一坐标转移组装。v0_gff_coordinate 保留旧坐标。old_cds_fraction、v1_cds_fraction 是两个 CDS 方向的重叠比例。phase02c_mapping_status 区分有蛋白的单座坐标候选、多座、缺蛋白及重叠不足。exact_historical_archive_protein 单独登记历史序列。 |
| external_grass_species.tsv | 物种 | Phase 01 组装与质控状态，Phase 02B 参考、训练、校准和出处记录，selected 为本次选择。 |
| external_grass_validation.tsv、external_grass_isoforms.tsv | 大麦基因座或异构体 | selection 记录同源提名或哈希背景抽样。expected_label/family 为唯一对照映射允许的真值，known_anchors 为全部匹配。called_family 和 accepted_statuses 为实际判定。near_prior_reference_count 为本地旧参考近邻数。interpretation 记录多座、漏检、误纳入和需复核的解释。 |
| external_grass_anchors.tsv | 实验序列 accession | mapped_genes 为达到阈值的座，其余列登记论文、实验、版本、日期、大小和校验。 |
| provisional_locus_decisions.tsv | 物种、基因座 | candidate_discovery 是证据筛选范围，identity_status 与 accepted 为身份结果。family_call 为可保留的唯一家族，sequence_integrity 独立记录序列，review_required 标示需复核。 |

runs 目录的 Pfam/HMM 与 BLAST 表沿用原项目的序列、模型、HSP 和通过状态字段。BLAST pident 为百分数，query_coverage 与 target_coverage 为覆盖比例。hmm_calibration_scores.tsv 的 role 为家族目标、其它 SDR 或开发阴性。panel_leakage_edges.tsv 保存达到近邻判据的 BLAST 边。下载清单保存本阶段相对路径、来源 URL、版本、时间、实测大小和校验类型。来源排除表登记未入表的数据及原因。new_seeds.tsv 连接模型、训练序列、同源簇和物种。
