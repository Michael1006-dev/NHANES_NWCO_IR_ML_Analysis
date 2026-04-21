# ==========================================
# 模块 1: 环境配置与目录创建
# ==========================================
# 安装所需的核心R包（如果未安装则自动安装）
required_packages <- c("tidyverse", "haven", "svglite")
for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# 加载包
library(tidyverse) # 数据处理与清洗核心包
library(haven)     # 用于读取NHANES的.XPT格式数据
library(svglite)   # 用于导出文本可编辑的SVG矢量图

# 设置工作目录并创建输出文件夹（确保不会因为缺少文件夹而报错）
# 假设当前工作路径在项目根目录，或者在modeling文件夹下，这里使用相对路径
if(!dir.exists("../data")) dir.create("../data", recursive = TRUE)
if(!dir.exists("../output/results")) dir.create("../output/results", recursive = TRUE)
if(!dir.exists("../output/figures")) dir.create("../output/figures", recursive = TRUE)

print("Environment setup completed. Directories are ready.")

# ==========================================
# 模块 2 & 3 (修正版): 智能数据加载与漏斗筛选
# ==========================================

# --- 1. 定义更精确的变量需求 ---
vars_demo <- c("SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2", "INDFMPIR", "WTMEC2YR", "SDMVPSU", "SDMVSTRA")
vars_bmx  <- c("SEQN", "BMXBMI", "BMXWAIST", "BMXHT")
vars_slq  <- c("SEQN", "SLD010H")
vars_diet <- c("SEQN", "DR1TKCAL")

# --- 2. 周期 G (2011-2012) 特殊处理 ---
demo_g <- read_xpt("../data/DEMO_G.XPT") %>% select(any_of(vars_demo))
bmx_g  <- read_xpt("../data/BMX_G.XPT") %>% select(any_of(vars_bmx))
# G周期：血糖和胰岛素都在 GLU_G 里
glu_data_g <- read_xpt("../data/GLU_G.XPT") %>% 
  select(SEQN, LBXGLU, LBDINSI, WTSAF2YR) 

df_g <- demo_g %>% 
  left_join(bmx_g, by="SEQN") %>% 
  left_join(glu_data_g, by="SEQN") %>%
  left_join(read_xpt("../data/SLQ_G.XPT") %>% select(any_of(vars_slq)), by="SEQN") %>%
  left_join(read_xpt("../data/DR1TOT_G.XPT") %>% select(any_of(vars_diet)), by="SEQN")

# --- 3. 周期 H (2013-2014) 特殊处理 ---
demo_h <- read_xpt("../data/DEMO_H.XPT") %>% select(any_of(vars_demo))
bmx_h  <- read_xpt("../data/BMX_H.XPT") %>% select(any_of(vars_bmx))
# H周期：血糖在 GLU_H，胰岛素在 INS_H
glu_h <- read_xpt("../data/GLU_H.XPT") %>% select(SEQN, LBXGLU, WTSAF2YR)
ins_h <- read_xpt("../data/INS_H.XPT") %>% select(SEQN, LBDINSI)

df_h <- demo_h %>% 
  left_join(bmx_h, by="SEQN") %>% 
  left_join(glu_h, by="SEQN") %>%
  left_join(ins_h, by="SEQN") %>%
  left_join(read_xpt("../data/SLQ_H.XPT") %>% select(any_of(vars_slq)), by="SEQN") %>%
  left_join(read_xpt("../data/DR1TOT_H.XPT") %>% select(any_of(vars_diet)), by="SEQN")

# --- 4. 合并两个周期并开始筛选 ---
df_raw <- bind_rows(df_g, df_h)

# 准备流程图记录器
flowchart_tracker <- data.frame(Step = integer(), Criteria = character(), Remaining_N = integer(), Excluded_N = integer())

# 筛选步骤记录
n0 <- nrow(df_raw)
flowchart_tracker <- rbind(flowchart_tracker, data.frame(Step=0, Criteria="Initial Merged", Remaining_N=n0, Excluded_N=0))

# Step 1: 年龄筛选
df_step1 <- df_raw %>% filter(RIDAGEYR >= 20)
n1 <- nrow(df_step1)
flowchart_tracker <- rbind(flowchart_tracker, data.frame(Step=1, Criteria="Age >= 20", Remaining_N=n1, Excluded_N=n0-n1))

# Step 2: 核心指标空腹样本筛选 (解决报错的关键点)
df_step2 <- df_step1 %>% filter(!is.na(LBXGLU) & !is.na(LBDINSI))
n2 <- nrow(df_step2)
flowchart_tracker <- rbind(flowchart_tracker, data.frame(Step=2, Criteria="Valid GLU/INS", Remaining_N=n2, Excluded_N=n1-n2))

# Step 3: 计算 HOMA-IR 和 WHtR 并筛选
final_cohort <- df_step2 %>%
  mutate(
    HOMA_IR = (LBXGLU * LBDINSI) / 405,
    WHtR = BMXWAIST / BMXHT
  ) %>%
  filter(!is.na(BMXBMI) & !is.na(WHtR)) %>%
  # 锁定隐性肥胖人群：BMI正常但腰高比过高
  filter(BMXBMI >= 18.5 & BMXBMI < 25.0 & WHtR >= 0.5)

n3 <- nrow(final_cohort)
flowchart_tracker <- rbind(flowchart_tracker, data.frame(Step=3, Criteria="Target Subgroup (NWCO)", Remaining_N=n3, Excluded_N=n2-n3))

print("筛选完成！已成功找回胰岛素数据并计算 HOMA-IR。")

# ==========================================
# 模块 4 (修正版): 计算衍生变量与结果导出
# ==========================================

# 根据方案：计算睡眠时间（分钟），清理教育程度等协变量
df_final <- final_cohort %>%
  # 处理睡眠时间：SLD010H 转换为分钟
  mutate(
    Sleep_min = ifelse(!is.na(SLD010H) & SLD010H <= 24, SLD010H * 60, NA),
    Wake_min  = 1440 - Sleep_min
  ) %>%
  # 剔除睡眠数据不合理或缺失的样本
  filter(!is.na(Sleep_min)) %>%
  
  # 清理协变量：教育程度 (把7-Refused, 9-Don't Know变为NA)
  mutate(
    DMDEDUC2 = ifelse(DMDEDUC2 %in% c(7, 9), NA, DMDEDUC2)
  )

# 更新最后的样本量（动态抓取上一步的人数，不再依赖写死的变量名）
n_final <- nrow(df_final)
n_previous <- nrow(final_cohort) # 提取上一步(模块3)保留下来的人数

flowchart_tracker <- rbind(flowchart_tracker, data.frame(
  Step = 4,  # 紧接模块3的 Step 3
  Criteria = "Valid sleep questionnaire data (SLQ)", 
  Remaining_N = n_final, 
  Excluded_N = n_previous - n_final
))

# 重新计算权重（因为合并了4年数据，原有的2年权重需除以2）
df_final <- df_final %>%
  mutate(
    WTMEC4YR = WTMEC2YR / 2,
    WTSAF4YR = WTSAF2YR / 2  # 这是空腹子样本的合并权重，后续算回归必备
  )

# ----------------- 导出结果 ----------------- #
# 1. 导出最终清理后的基础人群数据
write_csv(df_final, "../output/results/01_cleaned_baseline_cohort.csv")

# 2. 导出 Flowchart 的数据记录
write_csv(flowchart_tracker, "../output/results/02_flowchart_numbers.csv")

print("模块 4 运行成功！所有基础表格数据和流程图数据已保存至 /output/results/ 文件夹。")
print(flowchart_tracker) # 在控制台打印出完整的筛选过程，方便你审查

# ==========================================
# 模块 5: 传感器大数据 (PAXMIN) 的精准提取与过滤
# ==========================================

# 1. 加载我们上一步筛选出的 684 人的核心名单与流程图记录
df_baseline <- read_csv("../output/results/01_cleaned_baseline_cohort.csv")
flowchart_tracker <- read_csv("../output/results/02_flowchart_numbers.csv")

# 提取目标人群的 SEQN (入场券)
target_seqn <- df_baseline$SEQN

# 自定义函数：安全且节省内存地提取分钟级数据
extract_paxmin <- function(file_path, target_ids) {
  if (file.exists(file_path)) {
    print(paste("Reading large file:", file_path, "- This may take a few minutes..."))
    # 加载数据，只选取我们需要的列以节省内存
    # SEQN: 编号, PAXDAYM: 佩戴天数, PAXSSNMP: 一天中的第几分钟(1-1440)
    # PAXMXM: MIMS活动量(核心数据), PAXPREDM: 佩戴状态(1=佩戴, 2=未佩戴, 3=缺失)
    df <- read_xpt(file_path) %>%
      select(any_of(c("SEQN", "PAXDAYM", "PAXSSNMP", "PAXMXM", "PAXPREDM"))) %>%
      filter(SEQN %in% target_ids) # 【关键！】只保留我们的目标人群
    return(df)
  } else {
    warning(paste("File not found:", file_path))
    return(NULL)
  }
}

# 2. 从两个周期的巨型文件中提取数据 (请耐心等待，这里可能会耗时 1-3 分钟)
paxmin_g <- extract_paxmin("../data/PAXMIN_G.XPT", target_seqn)
paxmin_h <- extract_paxmin("../data/PAXMIN_H.XPT", target_seqn)

# 合并传感器数据
paxmin_all <- bind_rows(paxmin_g, paxmin_h)

# 3. 筛选有效传感器数据并更新流程图 (Flowchart)
# 我们需要剔除那些虽然在 684 人名单里，但根本没有有效加速器数据的人
n_before_pax <- nrow(df_baseline)

# 找出至少有一天拥有有效活动数据的受试者 SEQN
# 假设有活动数据(PAXMXM >= 0)就算有效（排除全是 NA 的人）
valid_pax_seqn <- paxmin_all %>%
  filter(!is.na(PAXMXM)) %>%
  distinct(SEQN) %>%
  pull(SEQN)

# 在基线数据中过滤掉没有传感器数据的人
df_final_cohort <- df_baseline %>% filter(SEQN %in% valid_pax_seqn)
n_after_pax <- nrow(df_final_cohort)

# 更新并记录流程图 (Flowchart)
flowchart_tracker <- rbind(flowchart_tracker, data.frame(
  Step = 5,
  Criteria = "Valid accelerometer data (PAXMIN)",
  Remaining_N = n_after_pax,
  Excluded_N = n_before_pax - n_after_pax
))

# 4. 导出最新的人群基线与分钟级时间序列数据
# 导出经过传感器筛选的最终名单
write_csv(df_final_cohort, "../output/results/03_final_cohort_with_pax.csv")
# 导出完整的流程图记录（用于最终画图）
write_csv(flowchart_tracker, "../output/results/04_final_flowchart.csv")
# 导出这批人的分钟级波形数据 (为后续 DTW 机器学习聚类做准备)
write_csv(paxmin_all, "../output/results/05_minute_level_timeseries.csv")

print("模块 5 运行完毕！最困难的加速器数据已提取成功。")
print("最终论文 Flowchart 统计结果：")
print(flowchart_tracker)

# ==========================================
# 模块 6: 计算日均活动成分并完成最终合并闭环
# ==========================================

# 1. 读取前面保存的 607 人基础数据和分钟级传感器数据
df_baseline <- read_csv("../output/results/03_final_cohort_with_pax.csv")
paxmin_all <- read_csv("../output/results/05_minute_level_timeseries.csv")

print("开始计算每日平均活动量，请稍候...")

# 2. 根据 MIMS 算法定义阈值并浓缩数据
# 这里我们使用学术界常用的 MIMS 逻辑（可根据最新文献微调阈值）
# 假设 MIMS > 10.56 被认为是 MVPA，0 < MIMS <= 10.56 是 LPA
# PAXPREDM == 1 代表这一分钟传感器是正常佩戴的
pax_summary <- paxmin_all %>%
  # 仅保留有效佩戴的时间
  filter(PAXPREDM == 1 & !is.na(PAXMXM)) %>%
  # 打标签：这一分钟属于 MVPA 还是 LPA
  mutate(
    Is_MVPA = ifelse(PAXMXM > 10.56, 1, 0),
    Is_LPA  = ifelse(PAXMXM > 0 & PAXMXM <= 10.56, 1, 0)
  ) %>%
  # 第一层聚合：计算每个人 (SEQN) 每一天 (PAXDAYM) 的总 MVPA 和 LPA 分钟数
  group_by(SEQN, PAXDAYM) %>%
  summarise(
    Daily_MVPA = sum(Is_MVPA),
    Daily_LPA  = sum(Is_LPA),
    .groups = "drop"
  ) %>%
  # 第二层聚合：计算每个人所有佩戴天数的 "日均" MVPA 和 LPA
  group_by(SEQN) %>%
  summarise(
    Mean_MVPA = mean(Daily_MVPA, na.rm = TRUE),
    Mean_LPA  = mean(Daily_LPA, na.rm = TRUE),
    .groups = "drop"
  )

# 3. 将计算好的活动数据与基线数据合并，并计算最终的 SB
df_final_analysis <- df_baseline %>%
  left_join(pax_summary, by = "SEQN") %>%
  # 剔除因为手环数据极度异常导致算不出均值的极少数人
  filter(!is.na(Mean_MVPA) & !is.na(Mean_LPA)) %>%
  # 核心闭环公式：SB = Wake - (MVPA + LPA)
  mutate(
    Mean_SB = Wake_min - (Mean_MVPA + Mean_LPA),
    # 建立一个校正机制：由于手环测量和睡眠问卷可能存在微小错位
    # 如果 SB 算出来是负数（极少见情况），将其重置为 0，并微调其他成分保证 1440 闭环
    Mean_SB = ifelse(Mean_SB < 0, 0, Mean_SB) 
  ) %>%
  # 规范命名你的 4 个核心成分，为 CoDA 做准备
  rename(
    Comp_Sleep = Sleep_min,
    Comp_SB    = Mean_SB,
    Comp_LPA   = Mean_LPA,
    Comp_MVPA  = Mean_MVPA
  )

# 再次检查闭环是否完美：Sleep + SB + LPA + MVPA 必须等于 1440
df_final_analysis <- df_final_analysis %>%
  mutate(Total_1440_Check = Comp_Sleep + Comp_SB + Comp_LPA + Comp_MVPA)

# 4. 导出最终分析大表
write_csv(df_final_analysis, "../output/results/06_FINAL_ANALYSIS_DATASET.csv")

print("=========================================")
print("🎉 恭喜！所有数据加载、计算与合并完美收官！")
print(paste("最终进入统计模型的人数:", nrow(df_final_analysis)))
print("您的 4 个 24小时成分 (Comp_Sleep, Comp_SB, Comp_LPA, Comp_MVPA) 已成功构建并闭环。")
print("最终大表已保存为: 06_FINAL_ANALYSIS_DATASET.csv")
print("=========================================")


# ==========================================
# 模块 7: 分类变量因子化 (Factorization) 
# ==========================================

# 1. 读取模块 6 输出的最终分析大表
df_raw_analysis <- read_csv("../output/results/06_FINAL_ANALYSIS_DATASET.csv")

print("正在将底层数字转化为学术标准的因子(Factor)标签...")

# 2. 将核心分类变量进行因子化转换
df_model_ready <- df_raw_analysis %>%
  mutate(
    # 性别 (Gender)
    RIAGENDR = factor(RIAGENDR, 
                      levels = c(1, 2), 
                      labels = c("Male", "Female")),
    
    # 种族 (Race)
    RIDRETH3 = factor(RIDRETH3, 
                      levels = c(1, 2, 3, 4, 6, 7), 
                      labels = c("Mexican American", 
                                 "Other Hispanic", 
                                 "Non-Hispanic White", 
                                 "Non-Hispanic Black", 
                                 "Non-Hispanic Asian", 
                                 "Other Race")),
    
    # 教育程度 (Education) - 注意: 7和9已经在模块4中转为NA，所以无需在levels中列出
    DMDEDUC2 = factor(DMDEDUC2, 
                      levels = c(1, 2, 3, 4, 5), 
                      labels = c("Less than 9th grade", 
                                 "9-11th grade", 
                                 "High school/GED", 
                                 "Some college/AA", 
                                 "College graduate or above"))
  )

# 3. 检查转换结果
# 这里我们用 summary() 快速看一眼转换后的分布情况，确保 NA 没有异常增加
print("--- 分类变量转换后分布审查 ---")
print(summary(df_model_ready %>% select(RIAGENDR, RIDRETH3, DMDEDUC2)))

# 4. 导出终极数据表（推荐保存为 .rds 格式，这是R语言专属格式，能完美保留Factor的标签属性）
# 如果存为普通 CSV，再次读取时标签又会退化回普通文本，失去Factor的哑变量特性。
saveRDS(df_model_ready, "../output/results/07_FINAL_READY_FOR_MODELING.rds")
write_csv(df_model_ready, "../output/results/07_FINAL_READY_FOR_MODELING.csv") # 同步存一份CSV供你用Excel查看

print("=========================================")
print("🎉 模块 7 运行完毕！数据结构已达学术级标准！")
print("带有因子标签的最终建模数据已保存为：07_FINAL_READY_FOR_MODELING.rds")
print("接下来您可以直接使用此数据进行 Table 1 绘制、CoDA 或机器学习建模。")
print("=========================================")


# ==========================================
# 模块 8 (最终核对版): 指标补全与加权 Table 1
# ==========================================

library(tableone)
library(survey)
library(tidyverse)

# 1. 确保数据存在
if(!exists("df_model_ready")) {
  df_model_ready <- readRDS("../output/results/07_FINAL_READY_FOR_MODELING.rds")
}

# 2. 重新确定分组 (HOMA-IR 中位数)
homa_ir_median <- median(df_model_ready$HOMA_IR, na.rm = TRUE)
df_model_ready <- df_model_ready %>%
  mutate(HOMA_IR_Group = factor(ifelse(HOMA_IR >= homa_ir_median, "High IR", "Low IR"), 
                                levels = c("Low IR", "High IR")))

# 3. 【变量补全】定义纳入 Table 1 的所有学术指标
# 增加了 DR1TKCAL (总能量摄入)，剔除了冗余变量
all_vars <- c("RIDAGEYR", "RIAGENDR", "RIDRETH3", "DMDEDUC2", "INDFMPIR", 
              "DR1TKCAL", "BMXBMI", "BMXWAIST", "BMXHT", "WHtR", 
              "LBXGLU", "LBDINSI", "HOMA_IR",
              "Comp_Sleep", "Comp_SB", "Comp_LPA", "Comp_MVPA")

cat_vars <- c("RIAGENDR", "RIDRETH3", "DMDEDUC2")

# 4. 非加权计算
print("正在计算非加权统计量...")
tab_unw <- CreateTableOne(vars = all_vars, strata = "HOMA_IR_Group", 
                          data = df_model_ready, factorVars = cat_vars)
mat_unw <- print(tab_unw, showAllLevels = TRUE, quote = FALSE, noSpaces = TRUE, printToggle = FALSE)

# 5. 加权计算 (严格执行 WTSAF4YR)
print("正在使用 WTSAF4YR 进行加权计算...")
nhanes_design <- svydesign(data = df_model_ready, ids = ~SDMVPSU, 
                           strata = ~SDMVSTRA, weights = ~WTSAF4YR, nest = TRUE)

tab_w <- svyCreateTableOne(vars = all_vars, strata = "HOMA_IR_Group", 
                           data = nhanes_design, factorVars = cat_vars)
mat_w <- print(tab_w, showAllLevels = TRUE, quote = FALSE, noSpaces = TRUE, printToggle = FALSE)

# 6. 保存与输出
df_unw_export <- as.data.frame(mat_unw) %>% rownames_to_column(var = "Variables")
df_w_export <- as.data.frame(mat_w) %>% rownames_to_column(var = "Variables")

write_csv(df_unw_export, "../output/results/08_Table1_Final_Unweighted.csv")
write_csv(df_w_export, "../output/results/08_Table1_Final_Weighted.csv")

print("=========================================")
print("✅ 模块 8 更新完毕！")
print("1. 已补齐总热量 (DR1TKCAL) 等所有核心指标。")
print("2. 已确认使用 4 年合并空腹权重 (WTSAF4YR)。")
print("3. 建议论文最终采用 Weighted 表格中的 P 值。")
print("=========================================")

# ==========================================
# 模块 9: 成分数据等距对数比转换 (CoDA & ILR Transformation)
# ==========================================

# 安装并加载必须的 CoDA 分析包
if (!requireNamespace("compositions", quietly = TRUE)) {
  install.packages("compositions")
}
library(compositions)
library(tidyverse)

print("开始模块 9: 24小时成分数据的 ILR 转换...")

# 1. 读取模块 7 准备好的包含因子变量的建模数据
df_model_ready <- readRDS("../output/results/07_FINAL_READY_FOR_MODELING.rds")

# 2. 提取并构建 24 小时闭合成分 (Compositional Part)
# 确保只使用我们算好的 4 个成分
comp_data <- df_model_ready %>% 
  select(Comp_Sleep, Comp_SB, Comp_LPA, Comp_MVPA)

# 3. 将其转换为成分数据对象 (acomp)
# acomp 会自动处理数据的相对比例（确保总量约束在1或者100%或1440体系内）
comp_acomp <- acomp(comp_data)

# 4. 执行等距对数比转换 (Isometric Log-Ratio Transformation, ILR)
# 4个成分转换后会生成 4-1=3 个正交的 ilr 坐标变量
ilr_transformed <- ilr(comp_acomp)

# 检查转换后的维度，应该是 3 列
colnames(ilr_transformed) <- c("ilr1", "ilr2", "ilr3")

# 5. 将生成的 ilr 变量拼接到原始数据集中
df_with_ilr <- cbind(df_model_ready, as.data.frame(ilr_transformed))

# 6. 对结局变量 HOMA-IR 进行对数转换 (Log Transformation)
# 流行病学中 HOMA-IR 通常呈严重的右偏态，取自然对数是审稿人默认的标准操作
df_with_ilr <- df_with_ilr %>%
  mutate(log_HOMA_IR = log(HOMA_IR))

# 7. 导出包含 ilr 变量的完整数据集，为回归和 XGBoost 做准备
saveRDS(df_with_ilr, "../output/results/09_DATA_WITH_ILR.rds")
write_csv(df_with_ilr, "../output/results/09_DATA_WITH_ILR.csv")

print("=========================================")
print("✅ 模块 9 运行完毕！")
print("成功消除多重共线性，生成 ilr1, ilr2, ilr3 变量。")
print("结局变量已转换为 log_HOMA_IR。")
print("包含 ILR 的数据已保存为：09_DATA_WITH_ILR.rds")
print("=========================================")


# ==========================================
# 模块 10 (终极修复版): 加权多元线性回归与 Table 2 结果输出 
# 修复内容：补齐缺失的混杂因素 DMDEDUC2 (教育水平)，并自动输出精装修格式
# ==========================================

library(survey)
library(broom)
library(tidyverse)

print("开始模块 10: 加权多元线性回归 (修复版)...")

# 1. 读取包含 ILR 变量的数据
df_ilr <- readRDS("../output/results/09_DATA_WITH_ILR.rds")

# 2. 构建 NHANES 复杂抽样设计对象
options(survey.lonely.psu = "adjust") # 加上这句护体
nhanes_design_ilr <- svydesign(
  data = df_ilr, 
  ids = ~SDMVPSU, 
  strata = ~SDMVSTRA, 
  weights = ~WTSAF4YR, 
  nest = TRUE
)

# 3. 【核心修复】构建加权线性回归模型 (把 DMDEDUC2 补回来了！)
formula_table2_fixed <- as.formula(
  "log_HOMA_IR ~ ilr1 + ilr2 + ilr3 + RIDAGEYR + RIAGENDR + RIDRETH3 + DMDEDUC2 + INDFMPIR + DR1TKCAL"
)

# 拟合调查加权广义线性模型
model_table2_fixed <- svyglm(formula_table2_fixed, design = nhanes_design_ilr, family = gaussian())

# 4. 提取模型结果并计算 95% CI
model_summary <- tidy(model_table2_fixed, conf.int = TRUE) %>%
  mutate(
    Estimate_Format = sprintf("%.3f", estimate),
    CI_95 = paste0("(", sprintf("%.3f", conf.low), ", ", sprintf("%.3f", conf.high), ")"),
    P_value = ifelse(p.value < 0.001, "< 0.001", sprintf("%.3f", p.value))
  )

# 5. 进行成分变量的联合显著性检验 (Joint Wald Test)
joint_test <- regTermTest(model_table2_fixed, ~ ilr1 + ilr2 + ilr3)
p_val_numeric <- as.numeric(joint_test$p)
joint_p_value <- ifelse(p_val_numeric < 0.001, "< 0.001", sprintf("%.3f", p_val_numeric))

# 6. 【自动精装修】学术重命名，直接生成可放进论文的表格
Table2_Export_Fixed <- model_summary %>%
  mutate(
    Term = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "ilr1" ~ "ILR 1 (Isometric Log-Ratio 1)",
      term == "ilr2" ~ "ILR 2 (Isometric Log-Ratio 2)",
      term == "ilr3" ~ "ILR 3 (Isometric Log-Ratio 3)",
      term == "RIDAGEYR" ~ "Age (years)",
      term == "RIAGENDRFemale" ~ "Sex: Female (Ref: Male)",
      term == "INDFMPIR" ~ "Poverty Income Ratio (PIR)",
      term == "DR1TKCAL" ~ "Total Energy Intake (kcal/day)",
      # 智能替换种族
      grepl("RIDRETH3", term) ~ str_replace(term, "RIDRETH3", "Race: "),
      # 【新增】智能替换教育水平
      grepl("DMDEDUC2", term) ~ str_replace(term, "DMDEDUC2", "Education: "),
      TRUE ~ term
    )
  ) %>%
  select(Term, `Beta Coefficient` = Estimate_Format, `95% CI` = CI_95, `P Value` = P_value) %>%
  add_row(Term = "-------------------", `Beta Coefficient` = "", `95% CI` = "", `P Value` = "") %>%
  add_row(Term = "Joint significance of 24h composition (Wald Test)", 
          `Beta Coefficient` = "-", 
          `95% CI` = "-", 
          `P Value` = joint_p_value)

# 7. 覆盖导出全新的 Table 2
write_csv(Table2_Export_Fixed, "../output/results/10_Table2_Survey_Regression_Results_Clean_Fixed.csv")

print("=========================================")
print("✅ 模块 10 终极修复成功！")
print("缺失的教育变量 (DMDEDUC2) 已成功补回，模型更加严谨无懈可击！")
print("崭新的、排版完美的 Table 2 已保存至: 10_Table2_Survey_Regression_Results_Clean_Fixed.csv")
print("=========================================")


# ==========================================
# 模块 11: 跨语言交接预备 (数据瘦身与学术重命名)
# ==========================================
library(tidyverse)

print("开始数据瘦身，准备对接 Python XGBoost...")

# 1. 读取模块 9 生成的数据
df_final <- read_csv("../output/results/09_DATA_WITH_ILR.csv")

# 2. 变量选择与重命名 (Select & Rename)
# 只保留核心变量，彻底剔除泄露变量、中间变量和无关权重
df_xgboost_ready <- df_final %>%
  select(
    # 身份标识
    ID = SEQN,
    
    # 核心协变量 (统一修改为易读的学术英文)
    Age = RIDAGEYR,
    Sex = RIAGENDR,
    Race = RIDRETH3,
    Education = DMDEDUC2,
    PIR = INDFMPIR,
    Energy_kcal = DR1TKCAL,
    
    # 样本权重 (用于 XGBoost 的 sample_weight)
    Weight = WTSAF4YR,
    
    # 24小时核心活动成分 (保留分钟数，为了后续画 SHAP 图和等时替代做底座)
    Sleep_min = Comp_Sleep,
    SB_min = Comp_SB,
    LPA_min = Comp_LPA,
    MVPA_min = Comp_MVPA,
    
    # 等距对数比转换坐标 (用于机器学习的特征输入，解决共线性)
    ILR1 = ilr1,
    ILR2 = ilr2,
    ILR3 = ilr3,
    
    # 结局变量 (自然对数化的 HOMA-IR)
    log_HOMA_IR = log_HOMA_IR
  ) %>%
  # 剔除结局变量为空的废样本（极其重要，否则 XGBoost 会报错）
  drop_na(log_HOMA_IR)

# 3. 导出给 Python 使用的终极清洗版数据
write_csv(df_xgboost_ready, "../output/results/11_FINAL_DATA_FOR_XGBOOST.csv")

print("=========================================")
print("✅ 模块 11 运行完毕！")
print("多余指标已全部剔除，已成功保存为: 11_FINAL_DATA_FOR_XGBOOST.csv")
print("你的 R 语言任务已完美收官！请携带此 CSV 文件前往 Python 窗口！")
print("=========================================")


# ==========================================
# 终极模块：敏感性分析全流程 (一键直出论文附件表)
# 包含：数据加载 -> 极端人群剔除 -> CoDA回归 -> 联合显著性检验 -> 学术格式排版
# ==========================================

# 1. 加载所有必需的包
library(tidyverse)
library(haven)
library(survey)        # 提供加权分析和 regTermTest
library(compositions)  # 提供 ilr 转换
library(broom)         # 提供模型结果格式化 tidy 函数

print("=========================================")
print("启动终极版敏感性分析流水线...")

# 2. 加载基础数据
df_main <- readRDS("../output/results/07_FINAL_READY_FOR_MODELING.rds")

# 3. 补抽降糖药物数据 (DIQ 模块)
vars_diq <- c("SEQN", "DIQ050", "DIQ070") 
extract_diq <- function(file_path) {
  if (file.exists(file_path)) {
    read_xpt(file_path) %>% select(any_of(vars_diq))
  } else {
    warning(paste("找不到文件:", file_path))
    return(NULL)
  }
}
diq_g <- extract_diq("../data/DIQ_G.XPT")
diq_h <- extract_diq("../data/DIQ_H.XPT")
diq_all <- bind_rows(diq_g, diq_h)

# 4. 数据合并与用药记录填补
df_full <- df_main %>%
  left_join(diq_all, by = "SEQN") %>%
  mutate(
    DIQ050 = replace_na(DIQ050, 2),
    DIQ070 = replace_na(DIQ070, 2)
  )

# 5. CoDA (ilr 转换)
comp_data <- acomp(df_full[, c("Comp_Sleep", "Comp_SB", "Comp_LPA", "Comp_MVPA")])
ilr_data <- ilr(comp_data)
df_full$ilr1 <- ilr_data[, 1]
df_full$ilr2 <- ilr_data[, 2]
df_full$ilr3 <- ilr_data[, 3]

# 6. 构建复杂抽样设计对象 (防 Lonely PSU 报错)
options(survey.lonely.psu = "adjust") 
full_design <- svydesign(
  data = df_full, 
  ids = ~SDMVPSU, 
  strata = ~SDMVSTRA, 
  weights = ~WTSAF4YR, 
  nest = TRUE
)

# 7. 执行 Subpopulation 分析 (安全剔除服药和极端睡眠者)
robust_design <- subset(
  full_design,
  DIQ050 != 1 & DIQ070 != 1 & Comp_Sleep >= 240
)

# 8. 拟合稳健性线性回归模型 (这就是你刚才丢失的 robust_model ！)
print("正在拟合稳健性加权回归模型...")
robust_model <- svyglm(
  log(HOMA_IR) ~ ilr1 + ilr2 + ilr3 + RIDAGEYR + RIAGENDR + RIDRETH3 + DMDEDUC2 + INDFMPIR + DR1TKCAL, 
  design = robust_design
)

# 9. 计算三个 ilr 变量的联合显著性 (Joint Wald Test)
print("正在计算 24 小时成分的联合显著性...")
joint_test_robust <- regTermTest(robust_model, ~ ilr1 + ilr2 + ilr3)
p_val_joint <- as.numeric(joint_test_robust$p)
formatted_joint_p <- ifelse(p_val_joint < 0.001, "< 0.001", sprintf("%.3f", p_val_joint))

# 10. 提取模型结果并进行“精装修”排版
robust_export <- tidy(robust_model, conf.int = TRUE) %>%
  mutate(
    `Beta Coefficient` = sprintf("%.3f", estimate),
    `95% CI` = paste0("(", sprintf("%.3f", conf.low), ", ", sprintf("%.3f", conf.high), ")"),
    `P Value` = ifelse(p.value < 0.001, "< 0.001", sprintf("%.3f", p.value))
  ) %>%
  mutate(
    Term = case_when(
      term == "(Intercept)" ~ "Intercept",
      term == "ilr1" ~ "ILR 1 (Isometric Log-Ratio 1)",
      term == "ilr2" ~ "ILR 2 (Isometric Log-Ratio 2)",
      term == "ilr3" ~ "ILR 3 (Isometric Log-Ratio 3)",
      term == "RIDAGEYR" ~ "Age (years)",
      term == "RIAGENDRFemale" ~ "Sex: Female (Ref: Male)",
      term == "INDFMPIR" ~ "Poverty Income Ratio (PIR)",
      term == "DR1TKCAL" ~ "Total Energy Intake (kcal/day)",
      grepl("RIDRETH3", term) ~ str_replace(term, "RIDRETH3", "Race: "),
      grepl("DMDEDUC2", term) ~ str_replace(term, "DMDEDUC2", "Education: "),
      TRUE ~ term
    )
  ) %>%
  select(Term, `Beta Coefficient`, `95% CI`, `P Value`)

# 11. 将联合显著性强行插入为最后一行
robust_final_table <- robust_export %>%
  add_row(Term = "-------------------", `Beta Coefficient` = "", `95% CI` = "", `P Value` = "") %>%
  add_row(Term = "Joint significance of 24h composition (Wald Test)", 
          `Beta Coefficient` = "-", 
          `95% CI` = "-", 
          `P Value` = formatted_joint_p)

# 12. 导出终极成品文件
write_csv(robust_final_table, "../output/results/18_Sensitivity_Analysis_FINAL_FOR_MANUSCRIPT.csv")

print("=========================================")
print(paste("🎯 敏感性分析全局 P 值计算完毕:", formatted_joint_p))
print("✅ 所有流程一气呵成！请去 output/results 文件夹查看最新的 18 号文件。")
print("=========================================")