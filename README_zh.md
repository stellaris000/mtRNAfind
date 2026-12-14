# mtRNAfind 0.311

mtRNAfind 根据长读长 RNA 测序中同一条 read 的 5′ 和 3′ 端点，发现线粒体 RNA 坐标候选。软件以比对后生成的 SSC 文件为输入，候选发现阶段不依赖参考注释。

输出的 GTF 是坐标候选展示轨道，而非经过验证的转录本注释。

English version: [README.md](README.md).

## 系统要求与测试环境

软件版本：mtRNAfind 0.311。

软件需要 Python 3.10 或更高版本，已在 GitHub 托管的 Ubuntu 环境中通过 Python 3.10–3.13 的运行测试。

参考测试环境如下：

- 操作系统：Ubuntu 24.04.5 LTS（x86_64）
- CPU：Intel Xeon 6975P-C（4 vCPU）
- 内存：15 GiB
- Python：3.12.16
- NumPy：2.2.6
- pandas：2.3.3
- Matplotlib：3.10.9
- pysam：0.24.0
- Bash：5.2.21

运行随附的 SSC 示例无需 GPU 或其他非标准硬件。

## 安装

克隆仓库并安装 Python 依赖：

```bash
git clone https://github.com/stellaris000/mtRNAfind.git
cd mtRNAfind
python3 -m pip install -r requirements.txt
```

### 安装耗时

在参考测试环境中，使用全新的 Python 虚拟环境，在不使用 pip 缓存的情况下，安装全部 Python 依赖约需 10 秒。

实际安装时间可能因网络速度、硬件配置及软件包可用性而有所不同。

## 一键示例

本仓库提供一个来源于公开 SG-NEx A549 direct RNA 测序样本的线粒体 SSC 文件。

在仓库根目录运行：

```bash
bash examples/sgnex_a549/run_demo.sh
```

脚本使用 mtRNAfind 0.311 对该 A549 输入已记录的运行参数，并在 `examples/sgnex_a549/output/` 目录中生成结果。若该目录已存在，脚本会拒绝覆盖。

输出包括：

- 包含高置信度坐标候选的 GTF 文件。
- 详细的候选与聚类审计表。
- 运行参数记录。
- 输入文件与分析代码副本。

示例数据来源及引用要求见 [DATA_PROVENANCE_zh.md](examples/sgnex_a549/DATA_PROVENANCE_zh.md)。

除高置信度 GTF 外，`results/tables/annotation_free_supercluster_table.tsv` 还记录全部发现的坐标候选，包括未通过展示阈值的候选，供使用者进一步复核。

### 示例运行耗时与预期结果

随附的 A549 SSC 示例包含 91,996 条 read 级端点观测记录及 34,616 个不同的端点对。

在参考测试环境中，完成整个示例约需 1 秒，最终在高置信度 GTF 文件中生成 14 个坐标候选。

运行耗时包括 SSC 处理、端点对聚合、噪声过滤、聚类、候选筛选及结果文件生成，不包括依赖安装及上游 BAM 转 SSC 流程。

自动化测试结果可通过 [GitHub Actions](https://github.com/stellaris000/mtRNAfind/actions/runs/49247527976) 查看。

## 运行自己的 SSC 输入

指定 SSC 路径、新的输出目录和样本名即可运行；其余参数均使用 mtRNAfind 0.311 默认值（`MT`、16,569 bp 和 `full` 模式）。

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc examples/sgnex_a549/SGNex_A549_directRNA_replicate6_run1.doradov300.sup.mt.sorted_flnc.ssc \
  --outdir results/a549_default \
  --sample-id SGNex_A549_directRNA_replicate6_run1
```

如需调整部分参数，可在同一命令中补充对应选项。例如：

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc examples/sgnex_a549/SGNex_A549_directRNA_replicate6_run1.doradov300.sup.mt.sorted_flnc.ssc \
  --outdir results/a549_custom \
  --sample-id SGNex_A549_directRNA_replicate6_run1 \
  --run-mode data \
  --adaptive-depth-mode fixed \
  --density-min-raw-pair-support 25 \
  --display-min-cluster-support 1000 \
  --display-score-threshold 0.55
```

`--display-score-threshold` 默认值为 `0.40`，用于设定候选展示评分的最低阈值。提高该值会使筛选更保守，通常减少输出候选；降低该值会放宽筛选，通常增加输出候选。实际有效阈值还受样本内相对评分下限约束。

查看全部可用参数：

```bash
python3 code/annotation_free_adaptive_depth.py --help
```

## 可选：从 BAM 制作 SSC

已有 SSC 文件时可跳过此步骤。

`code/bam2ssc.py` 是独立的上游转换脚本，需要在同一 Python 环境中安装 `pysam`，并确保 `samtools` 位于 `PATH`。

输入应为按坐标排序且已建立索引的 BAM 文件，以及带有 `.fai` 索引的对应参考 FASTA 文件。BAM 中的 contig 名称须与 FASTA 序列名一致。

安装及建立索引的方法参见 [pysam](https://pysam.readthedocs.io/en/latest/) 与 [samtools](https://www.htslib.org/doc/) 官方文档。

在仓库根目录执行以下命令，将路径替换为自己的文件路径，并指定新的输出目录：

```bash
python3 code/bam2ssc.py \
  --reference /path/to/MT.fa \
  --bam /path/to/sample.mt.sorted.bam \
  --output results/ssc_sample \
  --threads 4
```

使用生成的 SSC 文件运行 mtRNAfind：

```bash
python3 code/annotation_free_adaptive_depth.py \
  --ssc results/ssc_sample/sample.mt.sorted_flnc.ssc \
  --outdir results/mtfind_sample \
  --sample-id sample
```

每个 BAM 文件会生成：

- `*_flnc.ssc`：逐 read 的端点记录。
- `*_ssc.count`：汇总计数。

转换脚本默认排除 secondary 和 supplementary 比对，并会覆盖已有目录中的同名输出，因此 `--output` 应指向新目录。

mtRNAfind 只读取 `*_flnc.ssc`，不需要 BAM、参考 FASTA、索引或计数文件。直接使用 SSC 文件运行 mtRNAfind 时无需 samtools。

mtRNAfind 默认的 `MT` 与 16,569 bp 适用于人类线粒体；使用其他参考序列时，需要相应设置 `--chrom` 和 `--sequence-length`。

## 仓库内容

- `code/annotation_free_adaptive_depth.py`：mtRNAfind 候选发现主程序。
- `code/bam2ssc.py`：可选的 BAM 转 SSC 脚本。
- `code/gtf_coordinate_benchmark.py`：可选的运行后坐标比较模块。
- `examples/sgnex_a549/`：真实数据 SSC 示例、运行脚本及数据来源说明。
- `tests/test_seed_backfill.py`：seed/backfill 聚类回归测试。
- `requirements.txt`：Python 依赖文件。

## 快速检查

查看软件版本：

```bash
python3 code/annotation_free_adaptive_depth.py --version
```

运行回归测试：

```bash
python3 -m unittest discover -s tests -v
```

## 开源许可证

mtRNAfind 采用 MIT 开源许可证发布，详见 [LICENSE](LICENSE)。随附示例数据遵循原始数据来源的使用条款，详见 [DATA_PROVENANCE_zh.md](examples/sgnex_a549/DATA_PROVENANCE_zh.md)。
