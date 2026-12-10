# FQFold 短文投稿准备 TODO（3+1 图框架）

目标定位：面向测序实验室冷存储与常规生信流程的“即插即用、低内存、可流式传输、自带抗坏道纠错（ECC）”无损 FASTQ 归档工具（适配 GPB / Bioinformatics Advances / Bioinformatics 等 Application Note 短文）。

## 1. 核心故事线与论文定位

- [ ] 将论文叙事从“又一个 FASTQ 压缩工具”升级为**实验室冷存储与日常生信归档方案**。
- [ ] 在摘要与引言中明确实验室痛点：
  - 传统 `fastq.gz` 长期冷存储体积大；
  - 重排类专用压缩软件（如 SPRING、zDUR）内存占用高（动辄几十 GB），且破坏读段顺序/MD5 或不支持管道流式接入；
  - 商业工具（如 DRAGEN ORA、Genozip）存在硬件或商业授权限制；
  - 外置硬盘冷备份普遍缺乏单文件级的抗坏道与恢复机制。
- [ ] 在引言/讨论中坦诚说明 FQFold 受 NYX 分流思想启发，并清晰界定差异化贡献：
  - 无需预训练模型，采用自研轻量 Rust + zstd 流水线；
  - 公开透明的 FF v2 二进制规范（`docs/FORMAT.md`）；
  - 零依赖静态 Linux 二进制与极低有界内存（<0.5 GiB RSS）的流式 `.fq.gz` 替代；
  - 内置 Reed–Solomon 条带 ECC（`audit` / `repair`）抗冷盘坏道能力。

## 2. Figure 1：FQFold 格式设计原理及内置功能

- [ ] 规划双模块结构图（上下或左右排布）：
  - **格式与压缩管线**：FASTQ 四流拆分（ID / Sequence / Plus / Quality）→ 按块自适应轻量变换（`PACKED_SEQUENCE` 2-bit + 末端 homopolymer 编码与异常补丁、`PACKED_QUALITY` Markov RLE、`TRANSPOSED_IDS` 列转置）→ 独立 zstd 帧 + CRC32 块头 → 可选 FF v2 条带 ECC（64 × 64 KiB 数据切片 + `p` 个 Leopard-RS 校验切片 + 尾部 28B `FFECC2` Locator）。
  - **实验室工作流闭环**：展示 `pack`、`unpack`（支持 `.fq.gz` 读写及 stdin/stdout 管道直连下游生信软件）、`test`、`audit`、`repair` 五大命令的端到端流转。

## 3. Figure S1：主要参数对压缩率与运行时间的影响

- [ ] 基于 `--level`（1–19）、`--threads`（1–16）和 `--max-mem-mb` 扫描数据绘制参数权衡图。
- [ ] 在图中清晰标注**性价比拐点**与默认/推荐配置依据：
  - 单核默认 `--level 6` 的压缩率与耗时权衡；
  - 多核推荐 `--threads 8 --level 9` 几乎不损失压缩率且显著缩短打包时间；
  - 解压时间基本不受压缩等级影响。

## 4. Figure 2：与同类软件的 Benchmark 结果

- [ ] **将 Peak RAM（峰值内存）纳入主图展示**（如压缩率 vs 吞吐量散点图并用点大小/颜色编码峰值内存，或单设内存子图），突出 FQFold 8 线程仅 ~260–410 MiB RSS 的低内存优势。
- [ ] 完善横向对比软件清单，覆盖三类基线：
  - 通用压缩工具：`gzip` / `pigz`、`zstd`；
  - 开源专用无损 FASTQ 工具：`repaq`、`SPRING`（lossless 模式）、`NAF`、`NYX` 或 `zDUR`；
  - 在图/附表中明确标注各工具是否支持**保序无损（byte-for-byte）**、**流式 I/O**、**直接读写 `.fq.gz`** 与 **内建 ECC**。
- [ ] 补充公开可复现标准数据集：
  - 在现有实验室多模态数据（空间转录组、scRNA-seq、扩增子、DBiT-TAPS）之外，补充 1–2 个公开 SRA / GIAB 经典短读长数据集；
  - 可选补充 1 个 ONT / PacBio 长读长数据集，验证变长读段兼容性。

## 5. Figure 3：硬盘损坏性测试与 ECC 代价评估（全文核心亮点）

- [ ] 设计贴近真实外置硬盘冷存储故障的破坏模型：
  - **随机位翻转 / 随机字节损坏**（模拟静态存储 bit-rot）；
  - **连续坏道突发破坏**（如单个 4 KiB 扇区、64 KiB 切片、连续 128 KiB / 256 KiB 坏块）；
  - **关键元数据破坏**（如破坏 archive header，验证仍可通过文件尾 `FFECC2` locator 完成 `audit` 定位与 `repair` 无损修复）。
- [ ] 评估不同 `--ecc-parity` 参数（如 `0, 1, 2, 4, 8, 16`）的综合表现：
  - 单条带最大可容忍坏切片/连续损坏量与修复成功率；
  - 额外存储开销（默认 `--ecc-parity 2` 约 3.13%）；
  - 压缩与解压时间的额外代价。
- [ ] 加入与无 ECC 的 `fastq.gz` / `zstd` 的受损对比（展示传统压缩流单点损坏即导致后续崩溃或文件不可用）。

## 6. 投稿前可复现性与归档检查

- [ ] 整理最小可运行测试数据集与完整 benchmark / 损坏实验复现脚本。
- [ ] 确认发布版本代码与二进制资产在 GitHub 打 tag，并完成永久归档 DOI（如 Zenodo / Figshare）；若投 GPB，同步注册提交 NGDC BioCode 编号。
