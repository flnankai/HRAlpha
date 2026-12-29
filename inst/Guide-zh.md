# HRAlpha 1.0.0 使用指南

冯龙　南开大学统计与数据科学学院  
A Robust Random Projection Test for Alpha under Strong Dependence and Heavy Tails

## 1　安装和复现

在 R 或 RStudio 中把工作目录设为安装包所在目录。使用 R 4.1 或更高版本，只需标准 R 组件。用下面四行即可安装并复现论文图表。

~~~r
install.packages("HRAlpha_1.0.0.tar.gz", repos = NULL, type = "source")
library(HRAlpha)
paper <- reproduce_paper("results")
stopifnot(all(paper$checks$passed))
~~~

results 目录生成七个 CSV 文件、四个矢量 PDF 文件。已有同名输出时函数会停止，以免覆盖。确需更新可指定 overwrite = TRUE。仅在内存中查看可用 paper_results()。

| 论文位置 | R 对象 | 单位与用途 |
|---|---|---|
| 表 1 | paper$size | 18 种设计下的经验水平 |
| 图 1 至 4 | paper$power | 两类信号各 10 点的校正及名义功效 |
| 功效差 | paper$differences | HR 减去对比方法及原配对自助法区间 |
| 表 2 | paper$full | 全样本四项 p 值 |
| 表 3 | paper$rolling | 7 个窗长的拒绝比例 |
| 逐窗记录 | paper$windows | 1,897 行的起止日期、维数与检验概率 |
| 数值核验 | paper$checks | 7 组共 11,004 项数值 |

CSV 的概率以 0 到 1 表示。论文中的经验水平、功效图和滚动拒绝率以百分数表示。图中纵坐标是统一实际水平下的功效。R 根据各次模拟的排序和并列关系计算分数拒绝权重。名义功效由逐次决策汇总。432 个功效差的点估计由 R 重新计算，区间取自论文的配对自助法存档。

## 2　检验自己的收益数据

Y 为 T 行 N 列的超额收益矩阵，每行对应同一日期。F 为 T 行 p 列的因子矩阵，保持原始均值，不加入常数列。请先对齐时间、处理缺失值。下面的例子减少了抽样次数，便于快速检查安装。

~~~r
d <- simulate_panel(T = 40, N = 48, design = "CS", law = "t3", seed = 6)
fit <- hr_test(d$Y, d$F, B = 20, k = 16, L = 100, Lstar = 499,
               seed = 41, details = TRUE)
fit
head(fit$projections)
compare_tests(d$Y, d$F, B = 20, k = 16, k_lfl = 16, L = 100,
              Lstar = 499, lfl_draws = 49, lfm_draws = 10, seed = 41)
~~~

正式分析中，hr_test 的投影次数 B 默认为 1,000。默认 k 为 N 与 T 除以 2 后向下取整的较小值，并要求 k 小于 T−p−1。检验统计量是平均二次型减去平均中心后，再除以平均尺度。fit$rho 是平均重叠估计，fit$xi 为截断后的校准相关系数。边际样本数 L 的通用默认值为 1,000，可按所需的尾部精度增大。Lstar 默认 49,999，网格步长 0.01。

单次观测样本内任一投影求解失败，按文中规定记 p 值为 1。fit$failed、fit$index、fit$reason 分别给出失败标志、位置与原因。参考样本中失败的边际得分记为 0。维数等于 N 时直接使用全空间和边际秩。重复使用相同设计时，可以用 hr_reference() 或 lfl_reference() 预先校准，将返回值传给对应检验的 reference 参数。

## 3　模拟和渐近相对效率

~~~r
paper_designs()
simulation_draws(6)$design
plot_power(T = 100, pattern = "sparse")
alpha_are("mixture")
demo <- simulate_study(keep = TRUE)
~~~

模拟覆盖两个样本规模、AR、CS 和 BK 三种协方差结构，以及正态、标准化 t(3) 和混合正态三种分布。混合概率为 0.7 和 0.3，同一时期共用随机尺度。信号从 0 增至 0.04。alpha_are 返回 HR 相对 LFL、PY 和 LFM 的三个效率比，后两者对应文中块内零和方向及等大小块的条件。

simulate_study(paper = TRUE, keep = TRUE) 按完整规模进行新的 R 模拟，耗时较长。每个设计用 2,000 个零假设样本和 1,000 个评价样本。每个样本规模用 100 万个边际得分。原始程序和 R 的随机数发生器不同。需要精确重现原论文图表时直接用 reproduce_paper()。

## 4　实证分析

~~~r
d <- alpha_data()
range(d$dates)
dim(d$Y)
refit_empirical()
paper_results()$rolling
~~~

1996 年 11 月至 2026 年 10 月共 360 个月，采用 75 个美国等权投资组合。原始数据来自 Kenneth R. French Data Library。Y 已扣除一个月无风险利率，F 包括 Mkt-RF 和 SMB，原数据单位为百分点。refit_empirical() 用原始面板、10,000 个全样本 HR 校准值和原始符号重估四种检验。

rolling_alpha(d$Y, d$F, dates = d$dates, seed = 612) 使用新的随机数重估七档滑动窗口，计算量较大。窗长为 60 到 120 个月、每档相差 10 个月，窗起点按月移动。HR 维数为窗长的一半减 2，LFL 为窗长的一半。重叠窗口的拒绝比例仅描述样本内表现。

## 5　完整项目

解压 ZIP 后在 HRAlpha 目录查看 REPLICATION.md。完整项目保留 v22 的逐次统计量、校准数组、原始输入和 Python/C++ 程序。可在项目根目录运行 Rscript tools/run_original.R empirical fresh-window-fit，用原随机数和已存校准重算全部窗口。需要 Linux、Python 及相应编译器。标准 R 安装、四种检验、论文图表复现和全样本重估均无需调用 Python。

各函数的参数和返回值见 help(package = "HRAlpha") 和英文手册。原始数据和第三方材料沿用各自的使用条款。
