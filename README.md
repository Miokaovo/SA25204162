# SA25204162

《统计计算》课程期末大作业 R 包。包里的方法来自我目前的研究方向：高维稳健分位数回归。

## 安装

```r
devtools::install_github("Miokaovo/SA25204162")
```

## 函数

- `qr_fista()`：FISTA 求解 L1 惩罚分位数回归（R 实现，支持观测权重）
- `qr_fista_cpp()`：同一算法的 Rcpp 版本
- `qr_bic()`：在 lambda 网格上用 BIC 选惩罚参数
- `qr_simulate()`：按研究设定生成模拟数据（响应污染、杠杆点污染）
- `flag_leverage()`：杠杆点筛查
- `qr_robust()`：两阶段稳健化估计
- `qr_debias()`：一步去偏估计与标准误（需要 glmnet 包）

## 长文档

两个长文档都会随包安装：

```r
vignette("SA25204162", package = "SA25204162")  # 搜索函数用法
vignette("homework", package = "SA25204162")    # 全部 11 次课后作业
```

- `SA25204162`：函数用法，以及和 rq 的对比
- `homework`：课程 11 次课后作业合集

## 说明

- 包中使用 Rcpp，安装时需要 C++ 编译器（Windows 下为 Rtools）
- 作业代码用到的 R 包在 DESCRIPTION 的 Suggests 中声明
