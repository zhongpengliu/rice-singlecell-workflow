# 09：按案例接口导出GMT和TXT

真实脚本仍是`regulon2gmt.py`，不是另加展示脚本。一个`load_signatures`、一个`for r`导出循环：`len(r.genes) >= min_members` → 保留r.name → 排序genes → 直接写GMT/TXT。入口有main保护，import不启动导出或读配置。

## 两种入口，同一逻辑

**项目模式**：零个位置参数，现有workflow仍传`--config <runtime.yaml>`；经原SCENIC_STAGE/config guard与事务、上游08来源hash检查运行。门槛取config的export_min_members，不能用--min-members覆盖。禁止手工设置内部环境标记当作合法上游验证。

**案例式独立模式**：两个位置参数，明确读取用户给定ctx文件，不检查/伪造workflow上游_SUCCESS。需要已含pySCENIC的环境，不是任意裸base Python都可用。以下仅占位符示例，不表示真实ctx当前已存在，不是要求现在运行：

```text
python "/PATH/TO/regulon2gmt.py" "/PATH/TO/EXISTING_CTX.tsv" "/PATH/TO/NEW_OUTPUT_PREFIX"
python "/PATH/TO/regulon2gmt.py" "/PATH/TO/EXISTING_CTX.tsv" "/PATH/TO/NEW_OUTPUT_PREFIX" --min-members 10
```

只给一个位置参数、位置参数混用--config、项目模式混用--min-members均明确报错。门槛必须为正整数；默认10。路径含空格可用引号包住，脚本内部不用shell拼接。

## 精确输出与列定义

|模式|GMT|新增TXT|说明文件|
|---|---|---|---|
|项目|02_ctx.regulons.gmt（保留）|02_ctx.regulons.txt|POLICY.txt（保留）|
|独立CLI|<prefix>.regulons.gmt|<prefix>.regulons.txt|<prefix>.POLICY.txt|

GMT每行：`canonical_regulon_ID<TAB>members_including_TF_if_present<TAB>gene1<TAB>gene2...`，无表头。TXT有表头`Regulon<TAB>Genes`，每行原ID和逗号分隔的排序genes。不输出权重或human logo URL。

10是成员数，含集合内已有TF自身，不删除TF；不是至少10个非自身靶基因。不套TF(Ng)重命名，重复canonical ID拒绝；regulon按r.name、gene按ID稳定排序。为避免写坏TSV/逗号列表，非法空ID、制表/换行及带逗号gene ID会拒绝，不静默修改。零个regulon达门槛允许空GMT、仅表头TXT，POLICY记录n_exported=0。

这只是展示/导出子集，完整ctx和统一AUCell集合不变；POLICY保留原首行说明。09不会启动10–14。

## 不覆盖与失败边界

三份目标统一提前检查（包括坏符号链接）；在同目录私有临时目录写完并fsync后，硬链接排他发布，POLICY最后。任何目标已存在则拒绝，无--force。常规异常回收本次临时文件和仍指向自身临时inode的发布链接，不主动删除预先存在文件。目标文件系统需支持同目录硬链接；不支持则失败，不降级为覆盖写。

项目模式仍有外层目录事务，未成功不能消费；独立CLI不可能把三个独立文件名变成跨文件原子提交，SIGKILL/断电仍可能留不完整一套，须人工检查，不能将POLICY冒充_SUCCESS。普通错误的收尾也尚未运行验证。

本轮只有AST/源码路由/hash静态检查，未运行脚本、mock/pytest/合成测试、preflight、真实ctx/RDS、容器或Slurm。细节见../../docs/09_EXPORT_CLI_20261125.md。
