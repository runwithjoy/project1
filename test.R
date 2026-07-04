# 加载核心包
library(SingleR)        # 自动注释
library(celldex)        # 参考数据集
library(org.Mm.eg.db)   # 小鼠基因注释
library(clusterProfiler) # 富集分析
library(enrichplot)     # 富集可视化
library(Seurat)
library(tidyverse)
library(patchwork)
library(DoubletFinder)
library(ragg)

set.seed(123)

#工作目录是在Rstudio编辑器里面要写的，在我们的VS CODE中一般默认是项目位置
#setwd("D:\\研究生任务大全\\实验数据分析任务大全\\一型糖尿病\\心脏\\SCRNA seq\\GSE213337\\read 10 × GSE213337\\GSE_Single_Cell")
# 步骤1：

# ===================== 1. 配置你的真实样本信息（核心！完全对应你的文件） =====================
# 样本ID、分组、文件夹路径，1:1对应你整理后的文件夹
sample_info <- data.frame(
  sample_id = c("GSM6579149", "GSM6579150"),  # 样本唯一标识（批次）
  group = c("Control", "DM"),                  # 分组：Ctrl=对照组，DM=糖尿病组
path = c("project1_data\\Ctrl", 
           "project1_data\\DM")
)
#解释：
# 作用：创建一个数据框，存储两个样本的基本信息，便于批量处理。
# 三列：
# sample_id：样本的唯一标识符（GSM编号），将作为后续批次变量。
# group：实验分组（Control = 对照组，DM = 糖尿病模型组）。
# path：每个样本整理好的10x标准文件夹路径，文件夹内应包含 barcodes.tsv、features.tsv、matrix.mtx 对应的 .gz 压缩文件。

# 步骤2：

# ===================== 2. 分样本流程：读取 → 初筛 → 去双细胞 → 终筛 =====================
seurat_list <- list()

for (i in 1:nrow(sample_info)) {
  # ---- 2.1 读取数据 ----
  count_matrix <- Read10X(data.dir = sample_info$path[i])
  
  seurat_obj <- CreateSeuratObject(
    counts = count_matrix,
    project = "T1D_Heart",
    min.cells = 3,
    min.features = 200
  )
  
  # 添加样本信息
  seurat_obj$sample_id <- sample_info$sample_id[i]
  seurat_obj$group <- sample_info$group[i]
  
  # 计算线粒体基因比例
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
  
  # ---- 2.2 过滤前 QC 可视化 ----
  plot_data <- FetchData(seurat_obj, vars = c("nFeature_RNA", "nCount_RNA", "percent.mt"))
  plot_data_long <- plot_data %>%
    rownames_to_column("cell") %>%
    pivot_longer(cols = -cell, names_to = "feature", values_to = "value")
  
  p_vln_before <- ggplot(plot_data_long, aes(x = feature, y = value, fill = feature)) +
    geom_violin(scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    facet_wrap(~ feature, scales = "free", ncol = 3) +
    labs(title = paste0(sample_info$sample_id[i],"_Before Filtering"), y = "Count", x = "") +
    theme_bw() +
    theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())
  ggsave(filename = paste0(sample_info$sample_id[i],"_QC_小提琴图_过滤前.png"), plot = p_vln_before, width = 12, height = 5, dpi = 300)
  print(p_vln_before)
  
  p1_before <- ggplot(plot_data, aes(x = nCount_RNA, y = percent.mt)) +
    geom_point(alpha = 0.2, size = 0.3, color = "steelblue") +
    geom_smooth(method = "loess", se = FALSE, color = "red", span = 0.75) +
    coord_cartesian(xlim = c(0, 30000), ylim = c(0, 30)) +
    labs(x = "Total UMI Counts", y = "Mitochondrial Ratio (%)") + theme_bw() + theme(panel.grid = element_blank())
  p2_before <- ggplot(plot_data, aes(x = nCount_RNA, y = nFeature_RNA)) +
    geom_point(alpha = 0.2, size = 0.3, color = "firebrick") +
    geom_smooth(method = "loess", se = FALSE, color = "black", span = 0.75) +
    coord_cartesian(xlim = c(0, 30000), ylim = c(0, 6000)) +
    labs(x = "Total UMI Counts", y = "Detected Genes") + theme_bw() + theme(panel.grid = element_blank())
  p_scatter_before <- p1_before + p2_before + plot_annotation(title = paste0(sample_info$sample_id[i],"_QC_散点图_过滤前"))
  ggsave(filename = paste0(sample_info$sample_id[i],"_QC_散点图_过滤前.png"), plot = p_scatter_before, width = 12, height = 6, dpi = 300)
  print(p_scatter_before)
  
  # ---- 2.3 初步过滤（mt调整为30%） ----
  seurat_obj_filtered <- subset(
    seurat_obj,
    subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
      nCount_RNA > 500 & nCount_RNA < 30000 &
      percent.mt < 30   # 调整为30%
  )
  
  # ---- 2.4 DoubletFinder 去双细胞 ----
  seurat_obj_filtered <- NormalizeData(seurat_obj_filtered, verbose = FALSE)
  seurat_obj_filtered <- FindVariableFeatures(
    seurat_obj_filtered,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  seurat_obj_filtered <- ScaleData(seurat_obj_filtered, verbose = FALSE)
  seurat_obj_filtered <- RunPCA(
    seurat_obj_filtered,
    features = VariableFeatures(seurat_obj_filtered),
    npcs = 30,
    verbose = FALSE
  )
  
  # DoubletFinder 建议先做简单聚类，用于同型双细胞比例估计
  seurat_obj_filtered <- FindNeighbors(seurat_obj_filtered, dims = 1:10, verbose = FALSE)
  seurat_obj_filtered <- FindClusters(seurat_obj_filtered, resolution = 0.5, verbose = FALSE)
  
  # 参数优化 pK
  sweep_res <- paramSweep(seurat_obj_filtered, PCs = 1:10, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  optimal_pk <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  
  # 预期双细胞数量
  homotypic_prop <- modelHomotypic(seurat_obj_filtered@meta.data$seurat_clusters)
  nExp_poi <- round(0.075 * ncol(seurat_obj_filtered))
  nExp_poi_adj <- round(nExp_poi * (1 - homotypic_prop))
  
  # 运行 DoubletFinder
  seurat_obj_filtered <- doubletFinder(
    seurat_obj_filtered,
    PCs = 1:10,
    pN = 0.25,
    pK = optimal_pk,
    nExp = nExp_poi_adj,
    reuse.pANN = NULL,
    sct = FALSE
  )
  
  # 提取 Singlet
  df_class_col <- grep(
    "DF.classifications",
    colnames(seurat_obj_filtered@meta.data),
    value = TRUE
  )
  
  df_class_col <- tail(df_class_col, 1)
  
  seurat_obj_singlet <- subset(
    seurat_obj_filtered,
    cells = colnames(seurat_obj_filtered)[seurat_obj_filtered@meta.data[[df_class_col]] == "Singlet"]
  )  
  # ---- 2.5 过滤后 QC 可视化（使用单细胞数据） ----
  plot_data_after <- FetchData(seurat_obj_singlet, vars = c("nFeature_RNA", "nCount_RNA", "percent.mt"))
  plot_data_after_long <- plot_data_after %>%
    rownames_to_column("cell") %>%
    pivot_longer(cols = -cell, names_to = "feature", values_to = "value")
  
  p_vln_after <- ggplot(plot_data_after_long, aes(x = feature, y = value, fill = feature)) +
    geom_violin(scale = "width", trim = TRUE) +
    geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    facet_wrap(~ feature, scales = "free", ncol = 3) +
    labs(title = paste0(sample_info$sample_id[i],"_After Filtering (w/o doublets)"), y = "Count", x = "") +
    theme_bw() +
    theme(legend.position = "none", axis.text.x = element_blank(), axis.ticks.x = element_blank())
  ggsave(filename = paste0(sample_info$sample_id[i],"_QC_小提琴图_过滤后.png"), plot = p_vln_after, width = 12, height = 5, dpi = 300)
  print(p_vln_after)
  
  p1_after <- ggplot(plot_data_after, aes(x = nCount_RNA, y = percent.mt)) +
    geom_point(alpha = 0.2, size = 0.3, color = "steelblue") +
    geom_smooth(method = "loess", se = FALSE, color = "red", span = 0.75) +
    coord_cartesian(xlim = c(0, 30000), ylim = c(0, 30)) +
    labs(x = "Total UMI Counts", y = "Mitochondrial Ratio (%)") + theme_bw() + theme(panel.grid = element_blank())
  p2_after <- ggplot(plot_data_after, aes(x = nCount_RNA, y = nFeature_RNA)) +
    geom_point(alpha = 0.2, size = 0.3, color = "firebrick") +
    geom_smooth(method = "loess", se = FALSE, color = "black", span = 0.75) +
    coord_cartesian(xlim = c(0, 30000), ylim = c(0, 6000)) +
    labs(x = "Total UMI Counts", y = "Detected Genes") + theme_bw() + theme(panel.grid = element_blank())
  p_scatter_after <- p1_after + p2_after + plot_annotation(title = paste0(sample_info$sample_id[i],"_QC_散点图_过滤后"))
  ggsave(filename = paste0(sample_info$sample_id[i],"_QC_散点图_过滤后.png"), plot = p_scatter_after, width = 12, height = 6, dpi = 300)
  print(p_scatter_after)
  
  # 保存单细胞对象
  seurat_list[[i]] <- seurat_obj_singlet
  cat(sample_info$sample_id[i], 
      " 原始细胞：", ncol(seurat_obj), 
      " 初筛后细胞：", ncol(seurat_obj_filtered), 
      " 去双细胞后单细胞数：", ncol(seurat_obj_singlet), "\n")
}

# ===================== 3. 合并样本 & 全局标准化降维 =====================
sc_obj <- merge(
  x = seurat_list[[1]],
  y = seurat_list[[2]],
  add.cell.ids = sample_info$sample_id
)

table(sc_obj$sample_id)
table(sc_obj$group)

#分样本过滤低质量细胞其实可以先根据第一遍跑出来的结果QC图去进行阈值参数的选取，再重新跑一边即可得到自己想要的结果



# ===================== 步骤3：合并后全局标准化与降维（标准流程） =====================
# 1. 全局标准化（合并后必须重新做！）
sc_obj <- NormalizeData(sc_obj, normalization.method = "LogNormalize", 
                        scale.factor = 10000)
#作用：消除测序深度差异（技术误差）：
# 让不同细胞、不同样本的基因表达量可以直接比较
# 这是所有下游分析的基础

# 2. 筛选高变基因（2000个是行业标准）
sc_obj <- FindVariableFeatures(sc_obj, selection.method = "vst", nfeatures = 2000)
# 高变基因可视化（可选）
VariableFeaturePlot(sc_obj)
#作用：
#统计每个基因在所有细胞里的表达量
#计算细胞间的差异大小
#挑出差异最大的前 2000 个 → 就是高变基因
#其特点：
#不在所有细胞里都表达
#只在某一类细胞里高表达（是细胞的「身份证」）
#不是直接区分细胞类型而是根据不同类型的细胞的呈现某些基因特异性高表达(尤其是marker gene等，我们挑选出来就是高变基因)
#和细胞功能强相关

# 3. 数据缩放
all_genes <- rownames(sc_obj)
sc_obj <- ScaleData(sc_obj, features = all_genes)
#作用：把所有基因的表达量统一缩放成同一量级：
# 让所有基因均值 = 0，方差 = 1
# 消除基因表达量的数量级差异
# PCA、聚类、UMAP 必须用缩放后的数据（不做直接报错 / 结果作废）

# 4. PCA降维
sc_obj <- RunPCA(sc_obj, features = VariableFeatures(sc_obj))
#作用：把 2000 个高变基因（高维数据）压缩成几十个主成分（PC）：
#PCA 做的事情是：在这个 2000 维空间中，找到一根直线（方向），使得所有细胞点在这根直线上的投影差异最大。这根直线就是 PC1，以此类推
#然后再找第二根直线，必须与 PC1 垂直（正交），并且投影差异第二大 → PC2。
#依此类推，得到 PC3、PC4……
# 降维：2000 维 → 50 维
# 所有后续分析（聚类、UMAP、可视化）全部基于 PCA 结果

# 5. 碎石图确定PC数
ElbowPlot(sc_obj, ndims = 50)
# 常规用 1:15 即可，心脏组织数据完全适配。
# 作用：画一张图，看前 50 个 PC 分别贡献了多少差异，找到拐点：
# 碎石图是一条下降的折线：
# 拐点前：PC 贡献大（有用信息）
# 拐点后：PC 几乎没差异（纯噪音）
# 我们只需要拐点前的 PC做分析
# 意义：找到“拐点”（elbow）——拐点之前的 PC 解释的差异大、包含真实生物学信号；拐点之后的 PC 贡献很小，可以当作噪音丢掉。
# 你只需要用拐点之前的 PC 做聚类、UMAP、差异分析等。这样既降维（减少计算量），又去噪（排除随机波动），保留最核心的细胞差异结构。
# 一句话总结：碎石图帮你判断“保留多少个 PC 足够且不引入噪音”，是单细胞分析中确定维度参数的标准方法。

# ============================================================================
# 步骤4：批次效应检测（你的数据：批次=分组，禁止校正）
# 很明显：因为我们的数据是：同一个组全是一个批次，另一个组是另一个批次，所以没办法做消除批次
# 因为根本区分不了到底这个差异是生物学差异带来的还是批次效应带来的，所以强行做消除批次一定会
# 把真实差异全部消除，但是理论上同一个GSE数据批次应该都是一样的。（当然除非样本信息明确写了）
DimPlot(sc_obj, group.by = "sample_id", reduction = "pca")
# 可视化判断是否不同数据类型的细胞类型高度重叠，证明数据的批次效应非常低。这可和BULK RNA SEQ 看法不一样啊，具体看笔记

# ============================================================================
# 步骤5：聚类与UMAP可视化（【修正版】无缝衔接你的流程）
# ============================================================================
# 固定参数（来自你之前的批次检测：用PCA，1:15）
reduction_use <- "pca"
# 作用：后续所有分群、画图，都用我们之前跑的 PCA 结果

dims_use <- 1:30
#只用前 19 个 PC（碎石图的拐点，有用信息，扔掉噪音）

# 1. 构建细胞邻接图（计算细胞之间的相似性）
sc_obj <- FindNeighbors(sc_obj, reduction = reduction_use, dims = dims_use)
# 👉 核心一句话
# 电脑根据 PCA 结果，计算「每两个细胞之间的相似度」，给所有细胞建一张「关系网」
# 👉 超通俗比喻
# 把每个细胞当成一个人：
# 电脑看前 19 个 PC（细胞的核心特征）
# 计算：格局这前19个差异类别，判断谁和谁（细胞于细胞之间）长得最像？
# 给相似的细胞拉上关系线，不相似的不连线
# 最终建成一张细胞关系网
# 👉 专业原理
# 基于 PCA 降维后的19 个维度计算细胞距离
# 构建KNN 邻接图（K 近邻算法）
# 这是聚类的前置步骤，没有这一步，电脑无法分群
# 👉 你的数据意义
# 电脑把你的心肌细胞、免疫细胞、内皮细胞，先按相似度连上关系，为分群做准备。

# 2. 细胞聚类（分群，分辨率0.5完美适配你的心脏数据）
sc_obj <- FindClusters(sc_obj, resolution = 0.5)
# 👉 核心一句话
# 电脑根据「关系网」，自动把相似的细胞分成一个个「细胞群 / 簇」（比如簇 0、簇 1、簇 2...）
# 👉 通俗解释
# 看关系网：连线多的细胞 = 一家人
# 电脑自动把一家人分到同一个簇
# 最终把所有细胞分成若干个簇，每个簇就是一类细胞
# 👉 关键参数：resolution = 0.5（最重要！）
# 分辨率 = 分群的粗细程度
# 数值越大 → 分的群越细、越多
# 数值越小 → 分的群越粗、越少
# 0.5 = 心脏单细胞数据的行业标准值
# （不多不少，刚好分出心肌、免疫、内皮、成纤维细胞）
# 0.5 是合理起点，但不是必须的。
# 最终选择应基于生物学意义和数据探索，不存在唯一“正确”值。对于心脏组织，0.5 通常能分出主要类型；若你想细化巨噬细胞亚群，可以提高到 0.8 或 1.0，然后单独提取巨噬细胞再聚类。
# 👉 你的数据意义
# 电脑会自动把你的细胞分成：簇 0 = 心肌细胞、簇 1 = 巨噬细胞、簇 2 = 内皮细胞...（后续用 SingleR 注释名字）

# 3. UMAP降维可视化（把高维数据画成2D图）
sc_obj <- RunUMAP(sc_obj, reduction = reduction_use, dims = dims_use)
# 👉 核心一句话
# 把 15 维的 PCA 数据，压缩成「2D 平面图」，专门用来画图给人看！
# 👉 通俗解释
# PCA 是电脑用的高维数据（15 维，人看不懂）
# UMAP = 专门给人看的降维工具
# 把复杂的细胞数据，画成一张二维散点图
# 保留细胞的聚类关系，让你肉眼能看清分群
# 把你的心脏细胞，画成一张漂亮的 2D 图，相似的细胞聚在一起，一眼看出有多少类细胞。

# 4. 绘制UMAP聚类图（最终效果图！）
DimPlot(sc_obj, reduction = "umap", label = TRUE, repel = TRUE) +
  labs(title = "小鼠心脏细胞 UMAP 聚类", subtitle = "Control + DM 组") +
  theme_bw()

# 另外补充一张T-SNE图：
# 1. 运行 t-SNE 降维（核心步骤）
sc_obj <- RunTSNE(
  object = sc_obj,
  reduction = reduction_use,  # 依然用PCA结果
  dims = dims_use            # 前15个PC
)
#不用担心SC_obj的对象的数据改变，因为这里进行的UAMP和T-SNE降维都只是给SC_obj赋予一个新的图像详细，不用担心其进行可视化降维的结果
# 也就是：
# 聚类结果早已固定FindClusters 运行后，sc_obj@meta.data$seurat_clusters 就锁死不变了→ 两张图用的是同一套分群结果，数字、颜色完全一致
# UMAP 和 TSNE 是独立存储的
# UMAP 坐标存在 sc_obj@reductions$umap
# TSNE 坐标存在 sc_obj@reductions$tsne
# → 两个文件夹，互不打扰，不会覆盖
# RunTSNE 不依赖 UMAP它只读取你最早的 PCA 结果，和你有没有跑 UMAP 半毛钱关系都没有

# 2. 绘制 t-SNE 聚类图
DimPlot(sc_obj, reduction = "tsne", label = TRUE, repel = TRUE) +
  labs(title = "小鼠心脏细胞 t-SNE 聚类", subtitle = "Control + DM 组") +
  theme_bw()

# ============================================================================
# 步骤6：标记基因鉴定 + 细胞类型注释（✅ 修正版，完美适配你的数据）
# ============================================================================
# 加载依赖包（确保已安装）
library(SingleR)
library(celldex)
library(tidyverse)
library(patchwork)

# ===================== 1. 鉴定每个细胞簇的标记基因 (Marker Genes) =====================
# 寻找所有簇的正调控marker（只找高表达的）
sc_obj <- JoinLayers(sc_obj)
#把多个样本的数据合并成一层，新版 Seurat 必须运行，否则找 Marker 会报错

all_markers <- FindAllMarkers(
  sc_obj, 
  only.pos = TRUE,     # 只保留上调基因（细胞特有marker）
  min.pct = 0.25,      # 一个基因至少要在该簇25%的细胞中检测到，才算数
  logfc.threshold = 0.25  # 要求该基因在该簇的平均表达量（取对数后）比在其他簇至少高 0.25值
)
# 最终结果 all_markers
# 你会得到一个数据框，每一行是一个基因在某一个簇中的标记信息，包含：
# 
# 列名	含义
# p_val	差异显著性 p 值
# avg_log2FC	该簇 vs 其他簇的对数倍数变化
# pct.1	该簇中表达该基因的细胞比例
# pct.2	其他簇中表达该基因的细胞比例
# cluster	属于哪个细胞簇
# gene	基因名

# 筛选显著差异的marker（校正后p值<0.05）
sig_markers <- all_markers %>% 
  filter(p_val_adj < 0.05) %>%
  arrange(cluster, desc(avg_log2FC))
#只保留显著的 Marker 基因，并按差异从大到小排序。

# 保存marker结果（论文备用）
write.csv(sig_markers, "小鼠心脏_各细胞簇Marker基因.csv", row.names = FALSE)

# ===================== 2. 经典心脏细胞Marker可视化（验证分群质量） =====================
# 覆盖你要求的全部类型：Neural, Mural, Macrophage, Neutrophil, B_cell, T_cell, Fibroblast, Endothelial, Cardiomyocyte
# ===================== 【终极版】分面Marker气泡图
# 1. 定义基因+细胞类型对应表（核心：每个基因绑定它代表的细胞）
marker_anno <- data.frame(
  gene = c(
    # 心肌细胞
    "Tnnt2", "Myh6", "Actc1",
    # 内皮细胞
    "Pecam1", "Cdh5", "Kdr",
    # 成纤维细胞
    "Col1a1", "Pdgfra", "Col1a2",
    # 巨噬细胞
    "Adgre1", "Cd68", "Csf1r",
    # T细胞
    "Cd3d", "Cd3e",
    # B细胞
    "Cd79a", "Ms4a1", "Cd19",
    # 中性粒细胞
    "S100a8", "S100a9",
    # 壁细胞
    "Rgs5", "Acta2", "Myh11",
    # 神经细胞
    "Plp1", "S100b", "Sox10"
  ),
  cell_type = c(
    rep("Cardiomyocyte",3),
    rep("Endothelial",3),
    rep("Fibroblast",3),
    rep("Macrophage",3),
    rep("T_cell",2),
    rep("B_cell",3),
    rep("Neutrophil",2),
    rep("Mural",3),
    rep("Neural",3)
  )
)

# 2. 画基础气泡图
p <- DotPlot(sc_obj, features = marker_anno$gene) + RotatedAxis()
#画气泡图：
# X = 基因
# Y = 细胞簇
# 点越大 → 表达细胞越多
# 颜色越红 → 表达量越高

# 3. 手动添加分面（新版ggplot2兼容！）= 你要的「基因-细胞类型对应关系」
p$data$gene <- factor(p$data$features.plot, levels = marker_anno$gene)
p$data$cell_type <- marker_anno$cell_type[match(p$data$gene, marker_anno$gene)]
#按细胞类型分面，变成：心肌 | 内皮 | 成纤维 | 巨噬 | T | B | 中性粒 | 壁细胞 | 神经这样你一眼就能看清：哪个簇表达哪类基因。

# 4. 最终出图：按细胞类型分面，清晰对应！
p_dot <- p + facet_grid(.~cell_type, scales = "free_x", space = "free_x") +
  labs(title = "小鼠心脏细胞Marker基因表达（按细胞类型分面）",
       x = "Marker基因", y = "细胞簇") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size=14, face="bold"),
    axis.text.x = element_text(angle=45, hjust=1, size=9),
    strip.text = element_text(size=10, face="bold"), # 分面标题加粗
    panel.spacing = unit(0.2, "lines")
  )

# 显示+保存
print(p_dot)


# ===================== 3. SingleR 自动细胞注释（小鼠参考数据库） =====================
# 一般我们不会自动注释，因为这样是不准的，我们前面已经得到了小鼠心脏_各细胞簇Marker基因，也就是已经有了
# 不同的cluster对应于不同的细胞标记基因的表达分布热图，直接就手动注释即可，还更加准确。具体的注释就是根据这副
# 图将表达量最高的簇归为某一类细胞类型，如果有相同的簇则可以结合在一起为同一个细胞类型。

# ===================== 4. 手动精细注释（结合Marker+自动注释，最准确） =====================
# ⚠️ 重要：这是示例映射！运行后根据你的**实际聚类结果**修改数字对应关系
# 先看你的UMAP聚类和DotPlot结果，再对应修改！
cell_type_map <- c(
  # 心肌细胞
  "14"= "Cardiomyocyte",
  "9" = "Cardiomyocyte",
  # 内皮细胞
  "0" = "Endothelial",
  "2" = "Endothelial",
  "3" = "Endothelial",
  "4" = "Endothelial",
  "5" = "Endothelial",
  "8" = "Endothelial",
  "13" = "Endothelial",
  "18" = "Endothelial",
  "19" = "Endothelial",
  # 成纤维细胞
  "15" = "Fibroblast",
  "1" = "Fibroblast",
  "10" = "Fibroblast",
  # 巨噬细胞
  "12" = "Macrophage",
  "7" = "Macrophage",
  # T细胞（一般是簇4、13）
  "20" = "T_cell",
  # B细胞（一般是簇5）
  "21" = "B_cell",
  # 中性粒细胞（一般是簇6、14）
  "16" = "Neutrophil",
  # 壁细胞（一般是簇7、15）
  "11" = "Mural",
  "6" = "Mural",
  # 神经细胞（一般是簇8、16）
  "17" = "Neural"
)

clusters <- as.character(sc_obj$seurat_clusters)
# 匹配细胞类型，没匹配到的自动填 Unknown
sc_obj$cell_type <- ifelse(clusters %in% names(cell_type_map), 
                           cell_type_map[clusters], 
                           "Unknown")
#把簇编号 → 替换成细胞类型名字

# 重置分组（可选）
Idents(sc_obj) <- "cell_type"

# 验证结果（一定会成功输出！）seurat_obj_filtered
table(sc_obj$cell_type)
#查看每种细胞有多少个（就是你刚才发我的那张比例图）

#============================================================================
#图：行=细胞类型，列=Marker基因
# ============================================================================
# 定义排序好的Marker基因
heart_markers <- c(
  "Tnnt2","Myh6","Actc1",    # 心肌
  "Pecam1","Cdh5","Kdr",     # 内皮
  "Col1a1","Pdgfra","Col1a2",# 成纤维
  "Adgre1","Cd68","Csf1r",   # 巨噬
  "Cd3d","Cd3e",             # T
  "Cd79a","Ms4a1","Cd19",    # B
  "S100a8", "S100a9","Ly6g",         # 中性粒
  "Rgs5","Acta2","Myh11",    # 壁细胞
  "Plp1","S100b","Sox10"     # 神经
)

# 绘制【行=细胞类型】气泡图（你要的效果！）
p_dot_cell <- DotPlot(sc_obj, features = heart_markers) +
  RotatedAxis() +
  labs(title = "小鼠心脏细胞类型 Marker 表达谱",
       x = "Marker 基因", y = "细胞类型") +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, size=14, face="bold"),
    axis.text.x = element_text(angle=45, hjust=1, size=10),
    axis.text.y = element_text(size=12, face="bold")
  )
print(p_dot_cell)
# 前面画的是不同的细胞的markr gene 和不同的簇对应关系，这里是细胞之间和marker gene对应关系。

# ============================================================================
# 【阶梯状排布 · 文献同款】气泡图（完美可视化，对前面气泡图的美化）
# ============================================================================
# 1. 固定细胞类型顺序
facet_order <- c(
  "Cardiomyocyte", "Endothelial", "Fibroblast", 
  "T_cell", "B_cell", "Neutrophil", 
  "Macrophage", "Mural", "Neural"
)

# Y轴细胞类型顺序（上→下）
y_axis_order <- c(
  "Neural", "Mural", "Macrophage", "Neutrophil",
  "B_cell", "T_cell", "Fibroblast",
  "Endothelial", "Cardiomyocyte"
)

# 基因顺序（严格按分面顺序，左→右，每个分面对应自己的Marker）
gene_order <- c(
  # Cardiomyocyte分面
  "Tnnt2", "Myh6", "Actc1",
  # Endothelial分面
  "Pecam1", "Cdh5", "Kdr",
  # Fibroblast分面
  "Col1a1", "Pdgfra", "Col1a2",
  # T_cell分面
  "Cd3d", "Cd3e",
  # B_cell分面
  "Cd79a", "Ms4a1", "Cd19",
  # Neutrophil分面
  "S100a8", "S100a9",
  # Macrophage分面
  "Adgre1", "Cd68", "Csf1r",
  # Mural分面
  "Rgs5", "Acta2", "Myh11",
  # Neural分面
  "Plp1", "S100b", "Sox10"
)

# 2. 绑定基因-分面对应关系（严格对应分面顺序）
marker_anno_fixed <- data.frame(
  gene = gene_order,
  facet_group = rep(facet_order, times = c(3,3,3,2,3,2,3,3,3)) # 每个分面的基因数
)

# 🔥 3. 核心修复：强制锁定Y轴顺序，用 levels = y_axis_order
sc_obj$cell_type <- factor(sc_obj$cell_type, levels = y_axis_order)
Idents(sc_obj) <- "cell_type" # 重置分组为Y轴顺序

# 4. 画基础气泡图（用固定的基因顺序）
p_stair_final <- DotPlot(sc_obj, features = gene_order) + RotatedAxis()

# 5. 强制数据顺序，绝不错乱
p_stair_final$data$gene <- factor(p_stair_final$data$features.plot, levels = gene_order)
p_stair_final$data$facet_group <- marker_anno_fixed$facet_group[match(p_stair_final$data$gene, marker_anno_fixed$gene)]
# 强制分面顺序（左→右）
p_stair_final$data$facet_group <- factor(p_stair_final$data$facet_group, levels = facet_order)

# 6. 最终画图：完美阶梯状
# p_stair_final <- p_stair_final +
#   facet_grid(. ~ facet_group, scales = "free_x", space = "free_x") +
#   labs(
#     title = NULL,
#     x = "Marker 基因",
#     y = "细胞类型"
#   ) +
#   theme_bw() +
#   theme(
#     plot.title = element_blank(),  # 去掉标题文本
#     
#     # 顶部留白：0.3 行（舒服、不顶边、不空旷）
#     plot.margin = unit(c(0.3, 0.5, 0.5, 0.5), "lines"),
#     
#     axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
#     axis.text.y = element_text(size = 11, face = "bold"),
#     strip.text = element_text(size = 10, face = "bold"),
#     panel.spacing = unit(0.2, "lines"),
#     legend.position = "right"
#   )
p_stair_final <- p_stair_final +
  facet_grid(. ~ facet_group, scales = "free_x", space = "free_x") +
  labs(
    title = NULL,
    x = NULL,  # 强制删除 X 轴标签
    y = NULL   # 强制删除 Y 轴标签
  ) +
  theme_bw() +
  theme(
    plot.title = element_blank(),

    # 仅保留加粗+字号，不指定任何字体！
    text = element_text(face = "bold", size = 18),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 18),
    axis.text.y = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold", size = 18),
    strip.text = element_text(face = "bold", size = 18),
    legend.text = element_text(face = "bold", size = 18),
    legend.title = element_blank(),

    # 透明背景 + 统一网格
    # plot.background = element_rect(fill = "transparent", color = NA),
    # panel.background = element_rect(fill = "transparent", color = NA),
    # legend.background = element_rect(fill = "transparent", color = NA),
    # panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    # panel.grid.minor = element_blank(),

    # 保留你原始的布局参数
    plot.margin = unit(c(0.3, 0.5, 0.5, 0.5), "lines"),
    panel.spacing = unit(0.2, "lines"),
    legend.position = "right"
  )

# 显示+保存
print(p_stair_final)
ggsave("Marker_Gene_StairPlot_Final.pdf", p_stair_final, width=20, height=8, dpi=300, bg="transparent")
ggsave("Marker_Gene_StairPlot_Final.png", p_stair_final, width=20, height=8, dpi=300, bg="transparent")

# 7. 显示+保存（300DPI高清，论文直接用）
# ===================== 5. 最终注释结果可视化（论文主图） =====================
# UMAP图按细胞类型着色（修正：显式指定分组+降维，100%稳定）
# DimPlot(sc_obj,
#         reduction = "umap",    # 固定UMAP降维
#         group.by = "cell_type",# 显式指定按细胞类型分组（和注释对应）
#         label = FALSE, repel = TRUE) +
#   labs(title = "小鼠心脏细胞 UMAP 注释", subtitle = "Control + DM 组") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5)) # 标题居中优化

p <- DimPlot(sc_obj, 
             reduction = "umap",    
             group.by = "cell_type",
             label = FALSE,
             repel = TRUE) +
  labs(title = NULL, subtitle = NULL) + 
  theme_bw() +
#   theme_transparent +
  theme(
    legend.title = element_blank(),
    plot.title = element_blank(),
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold", size = 18),
    legend.text = element_text(face = "bold", size = 18),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

print(p)

ggsave("UMAP_CellType_Final.png", p,
       width = 10, height = 6, dpi = 300, bg = "transparent",device = ragg::agg_png)


#画 UMAP 图，每个颜色是一种细胞类型。这是你最终的细胞分群图。

# # 分组查看（对照vs糖尿病，细胞分布）【核心修复：添加 reduction = "umap"】
# DimPlot(sc_obj, 
#         reduction = "umap",  # 🔥 必加！原代码缺失，修复后永不报错
#         group.by = "group") 

p <- DimPlot(sc_obj, 
             reduction = "umap",
             group.by = "group", 
             label = FALSE) +
  labs(title = NULL) + 
  theme_bw() +
  theme(
    legend.title = element_blank(),
    plot.title = element_blank(),
    
    # 背景全透明
    # plot.background = element_rect(fill = "transparent", color = NA),
    # panel.background = element_rect(fill = "transparent", color = NA),
    # legend.background = element_rect(fill = "transparent", color = NA),
    
    # 🔥 字体全部加大加粗！统一更大字号
    text = element_text(family = "Arial", face = "bold", size = 18),
    axis.text = element_text(family = "Arial", face = "bold", size = 18),  # 坐标轴刻度
    axis.title = element_text(family = "Arial", face = "bold", size = 18), # 坐标轴标题
    legend.text = element_text(family = "Arial", face = "bold", size = 18), # 图例文字
    
    panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

print(p)

# 论文级保存（透明背景）
ggsave("UMAP_Group_Final.pdf", p, width=10, height=6, dpi=300, bg="transparent")
ggsave("UMAP_Group_Final.png", p, width=10, height=6, dpi=300, bg="transparent")







# ============================================================================
# 步骤7：核心生物学分析 —— 巨噬细胞亚群分析（采纳你的修正·零错误版）
# ============================================================================
# 1. 提取巨噬细胞
macrophage <- subset(sc_obj, cell_type == "Macrophage")

#分辨率这个参数一般是根据现实情况来的，某一类细胞如：巨噬细胞有几个不同亚型就用分辨率调出来合适即可

# 1. 合并数据层（Seurat v5 必须）
macrophage <- JoinLayers(macrophage)

# 2. 设置默认 assay 为 RNA
DefaultAssay(macrophage) <- "RNA"

# 3. 归一化
macrophage <- NormalizeData(macrophage)

# 4. 寻找高变基因
macrophage <- FindVariableFeatures(macrophage)

# 5. 缩放数据
macrophage <- ScaleData(macrophage)

# 6. PCA 降维
macrophage <- RunPCA(macrophage)

#确定维度：
# 在 RunPCA 之后，绘制碎石图
ElbowPlot(macrophage, ndims = 30)

# 7. 构建邻居图
macrophage <- FindNeighbors(macrophage, dims = 1:15)

# 8. 聚类
macrophage <- FindClusters(macrophage, resolution = 0.2)

# 9. UMAP 可视化
macrophage <- RunUMAP(macrophage, dims = 1:15)

# 自动找Marker → 生成CSV文件
mac_markers <- FindAllMarkers(macrophage, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.csv(mac_markers, "巨噬细胞亚群特异性Marker基因.csv", row.names = FALSE)

# 画亚群图（此时只有0/1/2，没有M1/M2）
print(DimPlot(macrophage, label = FALSE) + 
        theme_bw() + 
        ggtitle("Macrophage Clusters") +
        theme(plot.title = element_text(hjust = 0.5)))  

#补充一个巨噬细胞 vs 其他图的对比图
# 1. 创建一个临时分组列：巨噬细胞 vs 其他
sc_obj$highlight <- ifelse(sc_obj$cell_type == "Macrophage", "Macrophage", "Other")

# 2. 设定颜色：巨噬细胞 = 红色，其他 = 灰色
highlight_colors <- c("Macrophage" = "red", "Other" = "grey80")

# 3. 画图：先画 Other（灰色背景），再画 Macrophage（红色在前）
# DimPlot(sc_obj, 
#         reduction = "umap",
#         group.by = "highlight",
#         cols = highlight_colors,
#         order = "Macrophage",   # 让巨噬细胞的点画在最上层
#         pt.size = 0.5) +        # 点的大小，可根据需要调整
#   labs(title = "小鼠心脏细胞 UMAP 注释") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5))

p <- DimPlot(sc_obj, 
        reduction = "umap",
        group.by = "highlight",
        cols = highlight_colors,
        order = "Macrophage",   
        pt.size = 0.5) +       
  # 彻底清空所有标题+轴标签
  labs(title = NULL, x = "umap_1", y = "umap_2") +
  theme_bw() +
  theme(
    # 清除图例标题
    legend.title = element_blank(),
    plot.title = element_blank(),
    
    # 统一加粗+大字体，不指定字体
    text = element_text(face = "bold", size = 18),
    axis.text = element_text(face = "bold", size = 18),
    axis.title = element_text(face = "bold", size = 18),
    legend.text = element_text(face = "bold", size = 18),
    
    # 统一透明背景
    # plot.background = element_rect(fill = "transparent", color = NA),
    # panel.background = element_rect(fill = "transparent", color = NA),
    # legend.background = element_rect(fill = "transparent", color = NA),
    
    # 统一网格线
    panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank(),
    
    # 统一布局边距
    plot.margin = unit(c(0.3, 0.5, 0.5, 0.5), "lines")
  )

# 显示
print(p)

# 论文级保存（和所有图格式统一）
ggsave("UMAP_Highlight_Final.pdf", p, width=10, height=6, dpi=300, bg="transparent")
ggsave("UMAP_Highlight_Final.png", p, width=10, height=6, dpi=300, bg="transparent")

# 发现一个问题：就是根据巨噬细胞内部高变基因表达模式进行聚类，发现一共有6个簇而不是通常所说的3个簇，这
# 是不是提醒着其实按照以往的巨噬细胞的分型其实是不太对的？


# ===================== 🆕 新增1：巨噬细胞绝对数量柱状图 =====================
mac_cell_count <- macrophage@meta.data %>%
  group_by(group) %>%
  summarise(cell_count = n(), .groups = "drop")

print(ggplot(mac_cell_count, aes(x = group, y = cell_count, fill = group)) +
        geom_col(color = "black", width = 0.6) +
        geom_text(aes(label = cell_count), vjust = -0.3, size = 4) +
        labs(x = "Group", y = "Macrophage Cell Count", title = "Macrophage Number in Control vs DM") +
        theme_bw() +
        theme(plot.title = element_text(hjust = 0.5)))
# ===================== 🆕 新增2：所有细胞类型 组内比例堆叠图 =====================
# 其实这个图应该放到聚类后面流程，这里我是后知后觉补上来的：

all_cell_ratio <- sc_obj@meta.data %>%
  group_by(group, cell_type) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(group) %>%
  mutate(ratio = count / sum(count))

print(ggplot(all_cell_ratio, aes(x = group, y = ratio, fill = cell_type)) +
        geom_col(position = "fill", color = "black", linewidth = 0.3) +
        scale_y_continuous(labels = scales::percent_format()) 
      +
        labs(x = "Group", y = "Cell Type Ratio", fill = "Cell Type") +
        theme_bw() +
        theme(plot.title = element_text(hjust = 0.5)))





# ============================================================================
# 步骤8：分细胞类型的组间差异分析（示例：巨噬细胞）【修正完整版】
# ============================================================================
if (ncol(macrophage) > 0) {
  Idents(macrophage) <- "group"
  # 差异分析（DM vs Control）
  mac_deg <- FindMarkers(macrophage, ident.1 = "DM", ident.2 = "Control",
                         test.use = "wilcox", logfc.threshold = 0.25, min.pct = 0.1)
  # FindMarkers 得到的是 差异表达基因（DEGs），而不是高变基因（HVGs）。
  # 
  # 两者区别
  # 高变基因 (HVGs)	FindVariableFeatures()	找出在所有细胞中表达变异最大的基因（不考虑分组）	用于降维（PCA）、聚类等
  # 差异表达基因 (DEGs)	FindMarkers()	比较两组（如 DM vs Control）之间的表达差异	用于揭示组间生物学变化
  #并且同时会根据筛选条件筛选掉两个组别之间差异在25%以下的基因，被认为没有意义
  
  # 显著差异基因
  mac_deg_sig <- mac_deg %>% filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.58) %>% arrange(desc(avg_log2FC))
  write.csv(mac_deg_sig, "macrophage_DM_vs_Control_DEG.csv", row.names = TRUE)
  
  # 火山图【修正：添加print+保存】
  mac_deg$gene <- rownames(mac_deg)
  mac_deg$change <- case_when(
    mac_deg$avg_log2FC > 0.58 & mac_deg$p_val_adj < 0.05 ~ "Up",
    mac_deg$avg_log2FC < -0.58 & mac_deg$p_val_adj < 0.05 ~ "Down",
    TRUE ~ "NotSig"
  )
  p_volcano <- ggplot(mac_deg, aes(x = avg_log2FC, y = -log10(p_val_adj), color = change)) +
    geom_point(alpha = 0.7, size = 0.8) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NotSig" = "gray")) +
    geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(x = "log2(Fold Change)", y = "-log10(Adjusted P Value)",
         title = "Macrophage DEG: DM vs Control") +
    theme_bw()
  print(p_volcano)
  ggsave("Macrophage_Volcano.png", p_volcano, width=8, height=5, dpi=300)
}

# ============================================================================
# 步骤9：巨噬细胞差异基因 功能富集分析（最终修复版）
# ============================================================================
library(clusterProfiler)
library(org.Mm.eg.db)
library(enrichplot)
library(tidyverse)
library(forcats)


#GO美化：

target_symbol <- rownames(mac_deg_sig)

# ID转换
gene_entrez <- bitr(
  geneID = target_symbol,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Mm.eg.db
)
entrez_list <- gene_entrez$ENTREZID

# GO 富集
# ======================
go_bp <- enrichGO(
  gene = entrez_list,
  OrgDb = org.Mm.eg.db, 
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

go_cc <- enrichGO(
  gene = entrez_list,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "CC",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

go_mf <- enrichGO(
  gene = entrez_list,
  OrgDb = org.Mm.eg.db,
  keyType = "ENTREZID",
  ont = "MF",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# KEGG 富集
# ======================
kegg <- enrichKEGG(
  gene = entrez_list,
  organism = "mmu",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

#  筛选BP：转表格 → 按基因数降序（COUNT越大越排在前面） → 取前5条 → 标记BP类型）
go_bp_df <- as.data.frame(go_bp) %>% arrange(desc(Count)) %>% head(5) %>% mutate(ONTOLOGY = "BP")
go_cc_df <- as.data.frame(go_cc) %>% arrange(desc(Count)) %>% head(5) %>% mutate(ONTOLOGY = "CC")
go_mf_df <- as.data.frame(go_mf) %>% arrange(desc(Count)) %>% head(5) %>% mutate(ONTOLOGY = "MF")

# 合并GO数据，拼接「term名+GO号」（匹配示例x轴标签格式）
go_all <- bind_rows(go_bp_df, go_cc_df, go_mf_df) %>%
  mutate(GO_term = paste(Description, ID, sep = "\n"))

# 示例同款配色：BP蓝、CC绿、MF红
go_colors <- c("BP" = "#6A5ACD", "CC" = "#32CD32", "MF" = "#FF6347")

# 【仅修改字体：加大加粗，其余代码100%保留】
# 单ontology条形图绘制函数
plot_go_bar <- function(df, ont, title) {
  df %>% filter(ONTOLOGY == ont) %>%
    ggplot(aes(x = reorder(GO_term, Count), y = Count, fill = ONTOLOGY)) +
    geom_col(width = 0.8) +
    scale_fill_manual(values = go_colors) +
    theme_bw() +
    # 👇 核心修改：统一字体加粗+加大，和你最初代码一致
    theme(
      text = element_text(face = "bold", size = 20),  # 全局字体加粗加大
      plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),  # 标题加大加粗
      axis.text.x = element_text(angle = 70, hjust = 1, size = 20, face = "bold"),  # X轴文字加粗加大
      axis.text.y = element_text(size = 20, face = "bold"),  # Y轴文字加粗加大
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 20, face = "bold"),  # Y轴标题加粗加大
      legend.text = element_text(face = "bold", size = 20),  # 图例文字加粗加大
      legend.title = element_text(face = "bold", size = 20), # 图例标题加粗加大
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank(),
      legend.position = "right"
    ) +
    labs(title = title, y = "Gene Number", fill = "ONTOLOGY") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15)))
}

# 生成三个子图（完全保留你的边距设置）
p_bp_bar <- plot_go_bar(go_all, "BP", "BP")
p_bp_bar <- p_bp_bar + theme(plot.margin = unit(c(1, 1, 4, 3), "lines")) # 保留原边距

p_cc_bar <- plot_go_bar(go_all, "CC", "CC")
p_mf_bar <- plot_go_bar(go_all, "MF", "MF")

# 拼图代码完全不变
go_combined_bar <- p_bp_bar + p_cc_bar + p_mf_bar +
  plot_layout(ncol = 3, guides = "collect") +
  plot_annotation(
    theme = theme(plot.title = element_text(hjust = 0.5, size = 20, face = "bold"))
  )

# 打印GO图
print(go_combined_bar)

ggsave(
  "GO_Terms_Enrich_Final.png",
  go_combined_bar,
  width = 14, height =10, dpi = 300
)
ggsave(
  "GO_Terms_Enrich_Final.pdf",
  go_combined_bar,
  width = 14, height =10, dpi = 300
)
# ======================
# ======================
# KEGG 桑基+散点组合图（完全对齐版）
# ======================

# 提取原始 KEGG 结果
kegg_df <- as.data.frame(kegg)

plot_kegg_bubble <- function(kegg_df, top_n = 10) {
  if (nrow(kegg_df) == 0) {
    return(ggplot() +
             annotate("text", x = 0.5, y = 0.5, label = "无显著KEGG通路 (p.adjust<0.05)", size = 5) +
             theme_void())
  }
  
  kegg_df <- kegg_df %>%
    mutate(
      GeneRatio_num = sapply(strsplit(as.character(GeneRatio), "/"),
                             function(x) as.numeric(x[1]) / as.numeric(x[2])),
      Description = as.character(Description),
      # 🔥 关键：去掉小鼠后缀尾巴
      Description = gsub(" - Mus musculus \\(house mouse\\)", "", Description),
      log10_adjp = -log10(p.adjust)
    )
  
  kegg_df <- kegg_df %>%
    arrange(p.adjust) %>%
    head(top_n) %>%
    mutate(Description = factor(Description, levels = rev(Description)))
  
  p <- ggplot(kegg_df, aes(
    x = GeneRatio_num,
    y = Description,
    size = Count,
    color = log10_adjp
  )) +
    geom_point(alpha = 0.8) +
    scale_color_gradientn(
      colors = c("blue", "cyan", "green", "yellow", "orange", "red"),
      name = "-log10(adjust p-value)"  # 恢复颜色图例标题
    ) +
    scale_size(name = "Gene Count", range = c(3, 10)) +  # 恢复大小图例标题
    labs(x = "Gene Ratio", y = "KEGG Pathway") +  # 恢复坐标轴标签
    theme_bw() +
    theme(
      # 统一加粗+大字号，不指定字体（完全保持原样）
      text = element_text(face = "bold", size = 22),
      axis.text.x = element_text(face = "bold", size = 22),
      axis.text.y = element_text(face = "bold", size = 22, color = "black"),
      legend.text = element_text(face = "bold", size = 22),
      axis.title.x = element_text(face = "bold", size = 22), # 轴标题加粗加大
      axis.title.y = element_text(face = "bold", size = 22),
      
      legend.title = element_text(
        face = "bold", 
        size = 18,
        margin = margin(b = 12, unit = "pt")  # 标题底部加12pt空白，避免和颜色条重合
      ),
      
      # 透明背景（全图统一，保持不变）
      # plot.background = element_rect(fill = "transparent", color = NA),
      # panel.background = element_rect(fill = "transparent", color = NA),
      # legend.background = element_rect(fill = "transparent", color = NA),
      
      # 统一网格线（保持不变）
      panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      
      # 原始布局（保持不变）
      legend.position = "right",
      plot.margin = unit(c(1, 4, 1, 1), "cm")
    )
  
  return(p)
}

# 调用：取前10条最显著通路
plot_kegg_combined <- plot_kegg_bubble(kegg_df, top_n = 10)
print(plot_kegg_combined)

# 保存高清图
ggsave(
  "KEGG_Enrichment_BubblePlot_No_InternalData(ALL).png",
  plot_kegg_combined,
  width = 17, height = 10, dpi = 300
)
ggsave(
  "KEGG_Enrichment_BubblePlot_No_InternalData(ALL).pdf",
  plot_kegg_combined,
  width = 17, height = 10, dpi = 300
)

# ============================================================================
# 🔥 唯一正确版：全基因GSEA + Hallmark通路（解决ORA富集不到的问题）
# ============================================================================
library(fgsea)
library(msigdbr)
library(tidyverse)
library(BiocParallel)

# ===================== 1. 输入：全部基因（不筛选！不看p值！所有基因都用！） =====================
# 直接用你的 mac_deg（所有基因，不是mac_deg_sig！！！）
mac_deg_all <- FindMarkers(macrophage, ident.1 = "DM", ident.2 = "Control",
                           test.use = "wilcox", 
                           logfc.threshold = -Inf, 
                           min.pct = 0)

  
gene_list_all <- mac_deg_all$avg_log2FC

names(gene_list_all) <- rownames(mac_deg_all)

gene_list_all <- sort(gene_list_all, decreasing = TRUE)

# ===================== 2. 读取 Hallmark 基因集 =====================
hallmark_df <- msigdbr(
  species = "Mus musculus",
  category = "H"
)

# 筛选通路（你之前成功的代码！）
pathways <- split(
  x = hallmark_df$gene_symbol,
  f = hallmark_df$gs_name
)

# ===================== 3. 运行纯GSEA（全基因，无筛选！！！） =====================
# 直接从hallmark_df中提取所需两列，不用改变任何已有变量
TERM2GENE <- hallmark_df %>% dplyr::select(gs_name, gene_symbol)

set.seed(123)
gsea_result <- GSEA(
  geneList = gene_list_all,      # 你用fgsea时构建的排序基因列表，已排序
  TERM2GENE = TERM2GENE,
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 0.05,           # 可根据需要放宽，如0.2
  pAdjustMethod = "fdr",
  by = "fgsea",                  # 使用fgsea引擎，与你前面分析一致
  verbose = FALSE
)

# 查看显著通路
gsea_df <- as.data.frame(gsea_result)
cat("显著通路数：", nrow(gsea_df), "\n")
head(gsea_df[, c("ID", "Description", "NES", "p.adjust")])

# 保存结果
write.csv(gsea_df, "巨噬细胞_Hallmark_GSEA_全部结果.csv", row.names = FALSE)

library(clusterProfiler)
library(ggplot2)

# ===================== 核心循环代码 =====================
# 1. 获取你GSEA结果里的**所有通路名称**
all_pathways <- gsea_df$ID

# 2. 批量循环绘图 + 自动保存（PDF高清格式，每个通路一张图）
for (plot_id in all_pathways) {
  
  # ========== 你的原始代码 一字不改！ ==========
  p <- gseaplot2(
    gsea_result,
    geneSetID = plot_id,
    title = plot_id,                
    color = "#00CD00",              
    base_size = 14,
    pvalue_table = TRUE,            
    subplots = 1:3                 
  )
  
  # 3. 自动保存：文件名 = 通路名称，避免覆盖
  ggsave(
    filename = paste0("GSEA_", gsub("/|_", "-", plot_id), ".png"),
    plot = p,
    width = 10, 
    height = 7,
    dpi = 300
  )
  
  # 控制台提示进度
  message("已完成：", plot_id)
}

# # ============================================================================
# # 🔥 发现库中没有焦亡相关通路，所以手动构建通路
# # ============================================================================
# 
# # 1. 【小鼠完整版焦亡基因集】权威、全面、论文通用
# pyroptosis_genes <- c(
#   # 执行蛋白
#   "Gsdmd", "Gsdme",
#   # 炎症小体
#   "Nlrp3", "Nlrc4", "Aim2", "Pycard",
#   # Caspase
#   "Casp1", "Casp11", "Casp4", "Casp8",
#   # 细胞因子
#   "Il1b", "Il18", "Il1a", "Tnf",
#   # 膜修复（可选，保留几个关键）
#   "Chmp4a", "Chmp4b", "Chmp4c", "Chmp6", "Chmp7",
#   # NF-κB 核心（谨慎）
#   "Nfkbia", "Nfkb1"
#   # 其他死亡相关（可选）
#   "Ripk1", "Zbp1"
# )
# 
# 个人精修图：
# pyroptosis_genes <- c(
#   # 执行蛋白
#   "Gsdme",
#   # 炎症小体
#   "Pycard",
#   # Caspase
#   "Casp1", 
#   # 细胞因子
#   "Il1b", "Il1a", "Tnf",
#   # 膜修复（可选，保留几个关键）
#   "Chmp6"
# )
# 
# 
# 
# # 2. 构建自定义焦亡通路
# pyro_pathway <- list(Pyroptosis = pyroptosis_genes)
# 
# # 3. 运行GSEA（核心：用你的【整体巨噬细胞基因列表】gene_list）
# set.seed(123)
# gsea_pyro_total <- fgsea(
#   pathways = pyro_pathway,
#   stats = gene_list_all,    # 🔥 这是你整体巨噬细胞的全基因，不是M1！
#   minSize = 5,
#   maxSize = 100,
#   BPPARAM = SerialParam()
# )
# 
# 
# # 4. 查看结果（最重要！）
# cat("===== 整体巨噬细胞 焦亡通路 GSEA 结果 =====\n")
# print(gsea_pyro_total)
# 
# # 5. 绘制论文级GSEA富集曲线图（核心图）
# p_pyro <- plotEnrichment(
#   pathway = pyro_pathway[[1]],
#   stats = gene_list_all
# ) + 
#   labs(
#     title = "Macrophage Pyroptosis Pathway (DM vs Control)",
#     x = "Rank in Ordered Dataset",
#     y = "Enrichment Score (ES)"
#   ) +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5, size=14, face="bold"))
# print(p_pyro)
# 
# 
# # 6. 保存结果
# pyro_df <- as.data.frame(gsea_pyro_total)
# if (is.list(pyro_df$leadingEdge)) {
#   pyro_df$leadingEdge <- unlist(lapply(pyro_df$leadingEdge, function(x) paste(x, collapse = ", ")))
# }
# write.csv(pyro_df, "巨噬细胞_整体_焦亡通路_GSEA结果.csv", row.names = FALSE)
# 
# cat("✅ 整体巨噬细胞焦亡通路分析完成！\n")
# 
# # 过滤掉在你的数据中不存在的焦亡基因（避免报错）
# pyro_genes_use <- intersect(pyroptosis_genes, rownames(macrophage))
# 
# cat("✅ 数据中检测到的焦亡基因：", length(pyro_genes_use), "\n")
# 
# # ===================== 【1】导出焦亡基因的表达差异表格 =====================
# # 提取焦亡基因在巨噬细胞中的差异结果（DM vs Control）
# pyro_deg <- mac_deg_all[pyro_genes_use, ] %>% 
#   tibble::rownames_to_column("gene") %>%
#   dplyr::select(gene, avg_log2FC, p_val, p_val_adj) %>%
#   arrange(desc(avg_log2FC))
# 
# # 保存焦亡基因差异表（核心数据！）
# write.csv(pyro_deg, "巨噬细胞_焦亡基因_表达差异.csv", row.names = F)
# print("==================== 焦亡基因差异结果 ====================")
# print(pyro_deg)
# 
# # ===================== 方案1：DotPlot 点图（★★★ 最推荐！首选图！）
# # 展示：基因表达量 + 表达细胞比例 + 分组差异，单细胞最标准图
# p_dot <- DotPlot(
#   object = macrophage,
#   features = pyro_genes_use,
#   group.by = "group",
#   cols = c("lightblue", "red")
# ) +
#   RotatedAxis() +
#   labs(
#     x = "Pyroptosis Genes", y = "") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5, size=12, face="bold"))
# print(p_dot)
# ggsave("焦亡基因_DotPlot.png", p_dot, width=18, height=6, dpi=300)
# 
# 
# # ===================== 方案2：分组平均表达柱状图（直观展示DM/Control差异）
# # 计算平均表达
# avg_exp <- AverageExpression(macrophage, features = pyro_genes_use, group.by = "group")$RNA
# avg_exp_df <- as.data.frame(avg_exp) %>%
#   tibble::rownames_to_column("gene") %>%
#   tidyr::pivot_longer(cols = -gene, names_to = "group", values_to = "expression")
# 
# p_bar <- ggplot(avg_exp_df, aes(x=gene, y=expression, fill=group)) +
#   geom_col(position = position_dodge(), width=0.7) +
#   RotatedAxis() +
#   scale_fill_manual(values = c("Control"="#3C5488", "DM"="#E64B35")) +
#   labs(title="Average Expression of Pyroptosis Genes", x="", y="Average Expression") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust=0.5, face="bold"))
# print(p_bar)
# ggsave("焦亡基因_柱状图.png", p_bar, width=18, height=10, dpi=300)
# 

#细胞通讯分析：
# ====================== 细胞通讯分析 CellChat 完整版 ======================
# 适配：小鼠 scRNA-seq | 3种核心细胞 | Control + DM 分组 | 全面输出结果
# ========================================================================
# ====================== CellChat 官方标准分组分析 · 终极无错版 ======================
library(Seurat)
library(CellChat)
library(patchwork)
library(tidyverse)
library(ggplot2)

# ====================== 1. 数据预处理 ======================
comm_obj <- subset(sc_obj, cell_type %in% c("Cardiomyocyte", "Fibroblast", "Macrophage"))
comm_obj$cell_type <- droplevels(comm_obj$cell_type)
comm_obj$group <- factor(comm_obj$group, levels = c("Control", "DM"))
DefaultAssay(comm_obj) <- "RNA"

# 【核心】拆分为两个独立Seurat对象（官方唯一正确方式）
ctrl_obj <- subset(comm_obj, group == "Control")
dm_obj <- subset(comm_obj, group == "DM")

# ====================== 2. 分别创建CellChat并分析 ======================
cellchat_analysis <- function(seurat_obj, group_name){
  cellchat <- createCellChat(object = seurat_obj, group.by = "cell_type", assay = "RNA")
  cellchat@DB <- CellChatDB.mouse
  
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(cellchat, seed.use=123, population.size=TRUE)
  cellchat <- filterCommunication(cellchat, min.cells=2)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  return(cellchat)
}

# 运行分析
cellchat.Control <- cellchat_analysis(ctrl_obj, "Control")
cellchat.DM <- cellchat_analysis(dm_obj, "DM")

# 合并对象用于组间对比
object.list <- list(Control = cellchat.Control, DM = cellchat.DM)
cellchat.merge <- mergeCellChat(object.list, add.names = names(object.list))

# ====================== 🔥 全套完整绘图（一张不删！论文级全图） ======================

# 提取绘图数据（不画图）
dat <- netVisual_bubble(
  cellchat.merge,
  sources.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  targets.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  comparison = c(1, 2),
  return.data = TRUE
)
all_LR <- subsetCommunication(cellchat.merge)
all_LR <- dplyr::bind_rows(all_LR)                    # 合并为单个数据框
top_20_LR <- all_LR %>%
  arrange(desc(prob)) %>%
  pull(interaction_name) %>%
  unique() %>%
  head(20)
pairLR_use <- data.frame(interaction_name = top_20_LR, stringsAsFactors = FALSE)
netVisual_bubble(
  cellchat.merge,
  sources.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  targets.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  pairLR.use = pairLR_use,
  comparison = c(1, 2),
  angle.x = 45
)

# 完整版：你要的 subsetCommunication 结果 → 完美存CSV
final_data <- subsetCommunication(cellchat.merge)
core_result <- final_data$pairInfo
write.csv(core_result, "CellChat_最终结果.csv", row.names = FALSE)


# ======================================================================
# 🔥 续写1：分别绘制【Control组】和【DM组】各自的Top15核心信号（官方标准图）
# 用途：展示两组自身最强的生理/病理通讯 | 修复：去重+均值排序，避免单一信号霸榜
# ======================================================================
# 1.1 提取Control组Top15（按均值排序，更稳健）
top15_ctrl <- subsetCommunication(cellchat.Control) %>%
  group_by(interaction_name) %>%
  summarise(prob = mean(prob), .groups = "drop") %>%
  arrange(desc(prob)) %>%
  pull(interaction_name) %>% head(15)
pairLR_ctrl <- data.frame(interaction_name = top15_ctrl)

# 1.2 提取DM组Top15（按均值排序，更稳健）
top15_dm <- subsetCommunication(cellchat.DM) %>%
  group_by(interaction_name) %>%
  summarise(prob = mean(prob), .groups = "drop") %>%
  arrange(desc(prob)) %>%
  pull(interaction_name) %>% head(15)
pairLR_dm <- data.frame(interaction_name = top15_dm)

# 1.3 绘制Control组独立气泡图
p1 <- netVisual_bubble(
  cellchat.Control,
  sources.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  targets.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  pairLR.use = pairLR_ctrl,
  #title = "Control - Top15 Core Communication",
  angle.x = 45
)

# 1.4 绘制DM组独立气泡图
p2 <- netVisual_bubble(
  cellchat.DM,
  sources.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  targets.use = c("Macrophage", "Fibroblast", "Cardiomyocyte"),
  pairLR.use = pairLR_dm,
  #title = "DM - Top15 Pathological Communication",
  angle.x = 45
)

# 拼接并保存
library(patchwork)
(p1 | p2) + plot_layout(guides = "collect")
ggsave("CellChat_Top15_两组各自信号.png", width = 16, height = 10, dpi = 300)

# ======================================================================
# 🔥 续写2：DM显著上调病理性信号（核心图 | 修复所有隐藏BUG）
# 1. 缺失值自动补0  2. 增加差异阈值  3. 保证细胞类型多样性
# ======================================================================
# 2.1 提取合并数据
df_all <- subsetCommunication(cellchat.merge) %>%
  dplyr::bind_rows(.id = "dataset")   # ✅ .id 会创建 dataset 列，值为列表名（Control / DM）

df_diff <- df_all %>%
  group_by(interaction_name, source, target) %>%
  summarise(
    prob_DM   = ifelse(any(dataset == "DM"), prob[dataset == "DM"], 0),
    prob_CTRL = ifelse(any(dataset == "Control"), prob[dataset == "Control"], 0),
    diff = prob_DM - prob_CTRL,
    .groups = "drop"
  ) %>%
  filter(diff > 0) %>%
  group_by(source, target) %>%
  slice_max(diff, n = 3) %>%
  ungroup() %>%
  arrange(desc(diff)) %>%
  head(20)

pairLR_up <- data.frame(interaction_name = unique(df_diff$interaction_name))  # 去重
# 不进行 unique 去重（但不推荐，可能导致绘图错误或警告）
#pairLR_up_no_dedup <- data.frame(interaction_name = df_diff$interaction_name)

p3 <- netVisual_bubble(cellchat.merge,
                       sources.use = c("Macrophage","Fibroblast","Cardiomyocyte"),
                       targets.use = c("Macrophage","Fibroblast","Cardiomyocyte"),
                       pairLR.use = pairLR_up, comparison = c(1,2),
                       angle.x = 45)
#title = "DM - Enriched Pathological Communication", )

ggsave("CellChat_DM上调病理信号（top20）.png", width=14, height=9, dpi=300)

# 保存表格（这里保存的是top15时期的数据，top20我没有保存）
write.csv(pairLR_ctrl, "Control_Top15_LR.csv", row.names=F)
write.csv(pairLR_dm, "DM_Top15_LR.csv", row.names=F)
write.csv(pairLR_up, "DM_上调差异LR信号.csv", row.names=F)



#补充全部类型细胞的环形图：

# ====================== 细胞通讯分析 CellChat 完整版 ======================
# 适配：小鼠 scRNA-seq | **全部细胞类型** | Control + DM 分组 | 分组环形网络图
# ========================================================================


# ====================== 1. 数据预处理 ======================
# 🔥🔥🔥 核心修改：删除了「只保留3种细胞」的代码！！！现在是【全部细胞】
comm_obj <- sc_obj  # 直接使用所有细胞，不做筛选
comm_obj$cell_type <- droplevels(comm_obj$cell_type)
comm_obj$group <- factor(comm_obj$group, levels = c("Control", "DM"))
DefaultAssay(comm_obj) <- "RNA"
table(comm_obj$group,comm_obj$cell_type)
# 拆分为两个独立Seurat对象（分组不变）
ctrl_obj <- subset(comm_obj, group == "Control")
dm_obj <- subset(comm_obj, group == "DM")

# ====================== 2. 分别创建CellChat并分析（全部细胞） ======================
cellchat_analysis <- function(seurat_obj, group_name){
  cellchat <- createCellChat(object = seurat_obj, group.by = "cell_type", assay = "RNA")
  cellchat@DB <- CellChatDB.mouse
  
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- computeCommunProb(cellchat, seed.use=123, population.size=TRUE)
  cellchat <- filterCommunication(cellchat, min.cells=2)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
  return(cellchat)
}

# 运行分析（全部细胞）
cellchat.Control <- cellchat_analysis(ctrl_obj, "Control")
cellchat.DM <- cellchat_analysis(dm_obj, "DM")

# 合并对象
object.list <- list(Control = cellchat.Control, DM = cellchat.DM)
cellchat.merge <- mergeCellChat(object.list, add.names = names(object.list))

# ====================== 🔥 绘图：分组+全部细胞 环形网络图 ======================
# 图1：Control组 → 【全部细胞】通讯环形图
# 图2：DM组 → 【全部细胞】通讯环形图
# 统一最大 count，保证 Control 和 DM 两张图线宽可比
max_count <- max(
  cellchat.Control@net$count,
  cellchat.DM@net$count
)

par(mfrow = c(1, 2), xpd = TRUE, mar = c(1, 1, 3, 1))

netVisual_circle(
  cellchat.Control@net$count,
  weight.scale = TRUE,
  edge.weight.max = max_count,
  label.edge = TRUE,
  edge.label.cex = 0.7,
  vertex.label.cex = 0.8,
  title.name = "Number of interactions - Ctrl"
)

netVisual_circle(
  cellchat.DM@net$count,
  weight.scale = TRUE,
  edge.weight.max = max_count,
  label.edge = TRUE,
  edge.label.cex = 0.7,
  vertex.label.cex = 0.8,
  title.name = "Number of interactions - DM"
)


# 🚦 图4：信号通路差异排名（核心！找到DM中激活的纤维化/炎症通路）
p_rank <- rankNet(
  cellchat.merge,
  mode = "comparison",
  stacked = FALSE,
  do.stat = TRUE
)

p_rank <- p_rank +
  theme_classic(base_size = 12) +
  theme(
    # 保留 CellChat 自动生成的通路名称颜色
    axis.text.y = element_text(size = 8),
    
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 12, color = "black", margin = margin(t = 10)),
    axis.title.y = element_blank(),
    
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.position = "right",
    
    plot.title = element_blank(),
    plot.margin = margin(t = 5, r = 20, b = 30, l = 5)
  ) +
  xlab("Information flow") +
  ylab(NULL)

p_rank <- p_rank +
  labs(x = NULL, y = "Information flow") +
  theme(
    axis.title.y = element_text(size = 12, color = "black", margin = margin(r = 10))
  )

p_rank

ggsave(
  filename = "CellChat_rankNet_comparison_unstacked.png",
  plot = p_rank,
  width = 5,
  height = 9,
  dpi = 300
)

#补充：

# ============================================================================
# 步骤 1：提取 DM 组巨噬细胞并根据 Cdc42 表达量分组
# ============================================================================
# 1. 仅提取 DM 组的巨噬细胞
macrophage_dm <- subset(sc_obj, cell_type == "Macrophage" & group == "DM")
macrophage_dm <- JoinLayers(macrophage_dm) # 确保数据层合并

# 2. 获取 Cdc42 在每个细胞中的表达量
# 提取 Cdc42 的标准化表达量（log-normalized）
cdc42_expr <- FetchData(macrophage_dm, vars = "Cdc42")[, "Cdc42"]
names(cdc42_expr) <- colnames(macrophage_dm)

# 3. 计算表达量均值，根据均值分组
# 这里使用“均值”作为分组阈值，你也可以根据需要改为“中位数”
cdc42_median <- median(cdc42_expr)

# 将分组信息添加到 metadata 中
macrophage_dm$Cdc42_group <- ifelse(
  cdc42_expr > cdc42_median, 
  "Cdc42_high", 
  "Cdc42_low"
)

# 查看分组情况
table(macrophage_dm$Cdc42_group)

# ============================================================================
# 步骤 2：在 Cdc42_high vs Cdc42_low 之间做差异分析，为 GSEA 准备基因列表
# ============================================================================
Idents(macrophage_dm) <- "Cdc42_group"

# 做差异分析（不筛选阈值，保留所有基因用于 GSEA）
#其实这个做法不严谨，下次不能这么做了：
deg_cdc42 <- FindMarkers(
  macrophage_dm,
  ident.1 = "Cdc42_high",
  ident.2 = "Cdc42_low",
  test.use = "wilcox",
  logfc.threshold = -Inf,
  min.pct = 0
)

#这才是严谨的做法：

# 1.注意：在单细胞 GSEA 前期准备中，设置 min.pct = 0.1（或者 0.05）是完全合法且被强烈推荐的。

# 2.仅仅过滤低表达基因是不够的。理论上，解决低表达导致 Log2FC 膨胀的最佳方式，不是硬性删除它们，而是用统计学显著性去“惩罚”它们。
# 由于低表达基因方差极大，即使 Log2FC 很高，它的 P 值通常也极不显著（甚至接近 1）。
# 因此，高阶标准流程推荐使用 Log2FC 的符号结合 P 值的排序指标（Signal-to-Noise Ratio 变体）：$$Metric = \text{sign}(Log2FC) \times (-\log_{10}(P_{value}))$$
#   # 1. 提取所有基因（适度过滤极低表达）
  deg_cdc42 <- FindMarkers(
    macrophage_dm,
    ident.1 = "Cdc42_high",
    ident.2 = "Cdc42_low",
    test.use = "wilcox",
    logfc.threshold = -Inf,
    min.pct = 0.05  # 保留5%以上的基因，防止过大噪音
  )

# 2. 计算排序指标 (加 1e-300 防止 p_val 为 0 导致 log 计算出无穷大)
deg_cdc42$metric <- sign(deg_cdc42$avg_log2FC) * (-log10(deg_cdc42$p_val + 1e-300))

# 3. 生成 GSEA 排序列表
gene_list <- deg_cdc42$metric
names(gene_list) <- rownames(deg_cdc42)
gene_list <- sort(gene_list, decreasing = TRUE)
#这样才算正在正确的。（但是刘丽欣博士数据我并未如此做，下次要注意）


# 准备 GSEA 所需的排序基因列表（按 log2FC 降序排列）
gene_list <- deg_cdc42$avg_log2FC
names(gene_list) <- rownames(deg_cdc42)
gene_list <- sort(gene_list, decreasing = TRUE)

# ============================================================================
# 步骤 3：运行 GSEA 分析（Hallmark 基因集 + 自定义焦亡基因集）
# ============================================================================

# 3.1 读取小鼠 Hallmark 基因集
#hallmark_df <- msigdbr(species = "Mus musculus", category = "H")
pathways_hallmark <- split(x = hallmark_df$gene_symbol, f = hallmark_df$gs_name)
TERM2GENE_hallmark <- hallmark_df %>% dplyr::select(gs_name, gene_symbol)

# 3.2 运行 Hallmark 通路 GSEA
set.seed(123)
gsea_result_cdc42 <- GSEA(
  geneList = gene_list,
  TERM2GENE = TERM2GENE_hallmark,
  minGSSize = 5,
  maxGSSize = 500,
  pvalueCutoff = 0.05, # 可以适当放宽阈值以查看更多趋势
  pAdjustMethod = "fdr",
  by = "fgsea",
  verbose = FALSE
)

# 查看结果
gsea_df_cdc42 <- as.data.frame(gsea_result_cdc42)
print("显著 Hallmark 通路数：")
print(nrow(gsea_df_cdc42))
head(gsea_df_cdc42[, c("ID", "Description", "NES", "p.adjust")])

# 保存结果
write.csv(gsea_df_cdc42, "DM巨噬细胞_Cdc42_high_vs_low_Hallmark_GSEA.csv", row.names = FALSE)

# 3.3 绘制显著通路的 GSEA 富集图（批量保存）
# ============================================================================
# 【极简修改版】只改这一段，通过调整画布尺寸解决
# ============================================================================
if (nrow(gsea_df_cdc42) > 0) {
  all_pathways_cdc42 <- gsea_df_cdc42$ID

  for (plot_id in all_pathways_cdc42) {
    p <- gseaplot2(
      gsea_result_cdc42,
      geneSetID = plot_id,
      title = plot_id,
      color = "#E64B35",
      base_size = 22,          # 🔥 改1：稍微把字调小一点
      pvalue_table = TRUE,
      subplots = 1:3            # 🔥 改2：如果不看第4个图（排序分布图），可以只保留1:3，给表格腾空间
    )

    ggsave(
      filename = paste0("GSEA_Cdc42_", gsub("/|_", "-", plot_id), ".png"),
      plot = p,
      width = 14,               # 🔥 改3：把图加宽！给右边表格留位置
      height = 8,               # 🔥 改4：把图加高！防止上下挤压
      dpi = 300
    )
    message("已完成：", plot_id)
  }
}


# 您发现的问题非常关键：使用平均数分组导致两组细胞数量差别很大。这种情况下继续做差异分析和GSEA，结果完全不可靠。下面我直接指出问题根源，并给出正确的处理方式。

# 一、为什么平均数分组会导致数量不均？
# 平均数对离群值极度敏感：簇3仅35个细胞，如果少数几个细胞Cdc42表达量极高（例如是其他细胞的10倍），平均值会被拉高，导致大多数细胞（比如30个）低于平均值，被分到 Cdc42_low 组；只有少数几个异常高表达的细胞进入 Cdc42_high 组。

# 后果：高表达组可能只有 5~8 个细胞，低表达组有 27~30 个细胞。FindMarkers 要求每组至少 10~15 个细胞才能有稳定的统计检验，细胞数太少会导致：

# 差异基因的 log₂FC 估计极不稳定

# p 值几乎不可能显著（即使有真实差异）

# GSEA 的排序列表完全由极少数细胞的表达驱动，结果不可重复

# 二、您“依然去这样分析”会有什么后果？
# 审稿人直接质疑：看到分组后两组细胞数差异巨大（例如 5 vs 30），会直接判定分析无效。

# 结果误导：可能会错误地认为“Cdc42高表达组中焦亡通路富集”，但实际上那只是由于高表达组细胞太少产生的假象。

# 论文修改困难：如果投稿后被指出，可能需要重新分析甚至补实验。

# 三、正确的处理方案
# （强烈推荐）：改用中位数分组
# 中位数不受离群值影响，保证两组细胞数大致相等。即使总数只有35，每组17~18个细胞勉强可以进行探索性分析。


# ============================================================================
# 补充：特定基因 (Cdc42) 在各细胞类型及不同分组 (Control vs DM) 的表达分析
# ============================================================================
library(dplyr)

# 确保默认的分组是细胞类型
Idents(sc_obj) <- "cell_type"
target_gene <- "Cdc42"  # 小鼠基因首字母大写

# 检查基因是否存在于你的数据集中
if(!target_gene %in% rownames(sc_obj)) {
  stop("你的数据集中没有找到基因: ", target_gene, "，请检查基因名是否拼写正确！")
}

# ===================== 1. 提取具体的表达量统计数据 =====================
# 获取 Cdc42 在每个细胞中的表达量，以及对应的细胞类型和分组
exp_data <- FetchData(sc_obj, vars = c(target_gene, "cell_type", "group"))

# 使用 dplyr 计算均值和表达比例
cdc42_summary <- exp_data %>%
  group_by(cell_type, group) %>%
  summarise(
    Mean_Expression = mean(.data[[target_gene]]),             # 平均表达量
    Median_Expression = median(.data[[target_gene]]),         # 中位数
    Pct_Expressed = sum(.data[[target_gene]] > 0) / n() * 100, # 表达该基因的细胞百分比(%)
    .groups = "drop"
  )

# 保存统计表格，写文章或者补充材料时可以直接用
write.csv(cdc42_summary, paste0(target_gene, "_各细胞亚群及分组表达量统计.csv"), row.names = FALSE)
print(cdc42_summary)

# ===================== 2. 可视化一：分组小提琴图 (Split Violin Plot) =====================
# 👉 核心修复：加入 split.plot = TRUE，恢复经典的分裂小提琴图，完美解决 S4SXP 报错！
# ===================== 修复版：分组小提琴图（绝对不报错） =====================
# ===================== 彻底绕开 Seurat 报错！纯 ggplot2 画图 =====================
library(ggplot2)

# 你已经有 exp_data 了，直接用！
exp_data$group <- factor(exp_data$group, levels = c("Control", "DM"))

# # 开始画图 —— 跟你原来想要的小提琴图完全一样！
# ggplot(exp_data, aes(x = cell_type, y = Cdc42, fill = group)) +
#   geom_violin(position = position_dodge(0.8), scale = "width") +
#   labs(
#     title = "Cdc42 Expression in Cell Types by Group",
#     y = "Expression Level", x = ""
#   ) +
#   theme_bw() +
#   theme(
#     plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
#     axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
#     axis.text.y = element_text(face = "bold", size = 12),
#     legend.position = "top",
#     legend.title = element_blank()
#   )

ggplot(exp_data, aes(x = cell_type, y = .data[[target_gene]], fill = group)) +
  geom_violin(
    position = position_dodge(width = 0.8), 
    scale = "area",        
    adjust = 1.2,          
    trim = FALSE,
    alpha = 0.8
  ) +
  labs(
    title = paste0(target_gene, " Expression in Cell Types by Group"),
    y = "Normalized Expression Level", 
    x = ""
  ) +
  scale_fill_manual(values = c("Control" = "#F8766D", "DM" = "#00BFC4")) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 12),
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

# 保存图片
ggsave("cdc42_summary.png", width=14, height=6, dpi=300)



target_gene <- "Cxcl13"  # 小鼠基因首字母大写

# 检查基因是否存在于你的数据集中
if(!target_gene %in% rownames(sc_obj)) {
  stop("你的数据集中没有找到基因: ", target_gene, "，请检查基因名是否拼写正确！")
}

# ===================== 1. 提取具体的表达量统计数据 =====================
# 获取 Cdc42 在每个细胞中的表达量，以及对应的细胞类型和分组
exp_data <- FetchData(sc_obj, vars = c(target_gene, "cell_type", "group"))

# 使用 dplyr 计算均值和表达比例
Cxcl13_summary <- exp_data %>%
  group_by(cell_type, group) %>%
  summarise(
    Mean_Expression = mean(.data[[target_gene]]),             # 平均表达量
    Median_Expression = median(.data[[target_gene]]),         # 中位数
    Pct_Expressed = sum(.data[[target_gene]] > 0) / n() * 100, # 表达该基因的细胞百分比(%)
    .groups = "drop"
  )

# 保存统计表格，写文章或者补充材料时可以直接用
#write.csv(cdc42_summary, paste0(target_gene, "_各细胞亚群及分组表达量统计.csv"), row.names = FALSE)
print(Cxcl13_summary)

# ===================== 2. 可视化一：分组小提琴图 (Split Violin Plot) =====================
# 👉 核心修复：加入 split.plot = TRUE，恢复经典的分裂小提琴图，完美解决 S4SXP 报错！
# ===================== 修复版：分组小提琴图（绝对不报错） =====================
# ===================== 彻底绕开 Seurat 报错！纯 ggplot2 画图 =====================
library(ggplot2)

exp_data$group <- factor(exp_data$group, levels = c("Control", "DM"))

ggplot(exp_data, aes(x = cell_type, y = .data[[target_gene]], fill = group)) +
  geom_violin(
    position = position_dodge(width = 0.8), 
    scale = "area",        
    adjust = 1.2,          
    trim = FALSE,
    alpha = 0.8
  ) +
  labs(
    title = paste0(target_gene, " Expression in Cell Types by Group"),
    y = "Normalized Expression Level", 
    x = ""
  ) +
  scale_fill_manual(values = c("Control" = "#F8766D", "DM" = "#00BFC4")) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 12),
    axis.text.y = element_text(face = "bold", size = 12),
    legend.position = "top",
    legend.title = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.25),
    panel.grid.minor = element_blank()
  )

ggsave("Hmgn2_summary.png", width=14, height=6, dpi=300)



#save.image("myworkspace.RData")


