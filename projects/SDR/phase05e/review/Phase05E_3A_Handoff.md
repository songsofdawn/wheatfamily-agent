# Phase 05E-3A 交接

本阶段在第 25 次提交 047c2016188162e8a37fbb077717c652a224d85e 上完成独立审查。当前交付是本地 review/ 目录，未提交，远端基准不包含本轮文件。未修改项目上下文或历史任何交付。后续正式修订需使用独立副本。旧验证器可能对目录外未跟踪文件报错，切勿为通过它删除本阶段结果。

## 建议阅读顺序

1. [报告](Phase05E_3A_Report.md) 和 [编辑决定](Editorial_Decision.md) 定义可保留的主张。
2. [问题表](Review_Issue_Register.tsv) 为后续回复主键，行号对应 layout/manuscript/manuscript_review.md。G、S、N、W 分别对应比较、统计、查新和图文。按 [修订方案](Revision_Plan.md) 逐项记录修改页、理由和验收结果。
3. [焦点核查](Focal_4A7A_Evidence_Audit.tsv) 连接 S2B 顺序 50–51、54–57、04E 侧翼和 [已发表坐标核对](checks/published_interval.tsv)。勿在冻结主队列内升格 Zavitan 暂定 4A，勿以同品种第二版充作另一个种质。
4. [主张表](Claim_Evidence_Audit.tsv) 保留上游主张和原分母，审查判断在右侧。E01–23 进入审查，A- 前缀 11 项只检查边界。表内 checks 文件名相对于本目录的 checks/，S1–9 均指正式数据包，L 加两位数字指文献矩阵，组版稿行号另见 review_lines。
5. [文献矩阵](Literature_Comparison.tsv) 和 [检索记录](literature/queries.tsv) 可用于追索旧清单，尤其 L02。不要把未取得成员表写成未有人研究。

## 复核和停止边界

在仓库根目录用 Python 3.11 或以上执行下列只读校验，使用本地实际输入字节。缺少大型官方文件的副本不能完成全量校验。

~~~powershell
python -B -X utf8 projects/SDR/phase05e/review/scripts/seal.py --verify
~~~

数值复核入口、软件版本和命令见 [运行记录](run_manifest.json)。重跑生成脚本会写本目录内相应结果，已封存的交付优先使用只读校验。不能因历史基线改变而自动重封本阶段。关闭条件是证据与口径一致，不要求重启受阻表达分支。作者身份、资助及正式披露由作者确认，未擅自添加。
