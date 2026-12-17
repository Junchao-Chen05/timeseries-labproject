# 时间序列分析 · 实验作业（26-27Autumn）复现代码

本仓库只包含实验作业的 R 代码。实验报告（PDF）单独提交，报告中的全部估计值、检验统计量、表格与图形都由这里的代码一次运行生成。

## 文件

| 文件 | 说明 |
|---|---|
| `run_all.R` | 一键复现：依次运行下面四个脚本，生成报告用到的全部图、表与数值 |
| `R/00_setup.R` | 公共设置：显著性水平、作图风格、输出工具 |
| `R/01_johnson.R` | 第一题：强生公司季度每股收益（趋势–季节回归与预测比较） |
| `R/02_deere.R` | 第二题：Deere 机床加工偏差（AR 模型识别、拟合、诊断与预测） |
| `R/03_ma1_sim.R` | 第三题：两个 MA(1) 模型的自相关与蒙特卡罗模拟（种子 2026） |

## 复现步骤

需要 R（≥ 4.1）及 `ggplot2`、`patchwork`、`scales`、`TSA` 四个包：

```r
install.packages(c("ggplot2", "patchwork", "scales", "TSA"))
```

在仓库根目录下运行：

```
Rscript run_all.R
```

运行后生成 `output/` 目录：

- `output/figures/*.pdf`：报告中的 4 张图（矢量格式）
- `output/tables/*.tex`：7 张表格的主体
- `output/tables/jj_forecasts.csv`、`output/tables/ma1_sim_rho1.csv`：预测明细与 4 000 个模拟值
- `output/values.tex`：报告正文引用的全部数值
- `output/sessionInfo.txt`：R 及各包版本

## 说明

- 只用 `data("deere3", package = "TSA")` 读取数据，不加载 TSA 包，以免其 `acf()`、`arima()` 覆盖 `stats` 中的同名函数。
- 第三题设定 `RNGkind("Mersenne-Twister", "Inversion", "Rejection")` 与 `set.seed(2026)`，结果可逐位复现。
- 报告编写环境：R 4.6.0、ggplot2 4.0.3、patchwork 1.3.2、TSA 1.3.1。
