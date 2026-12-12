# 线性方程组接口草案

建议导入名为 `linalg_solve`。以下为讨论用伪签名，未承诺 K ABI。

```text
solve_linear(input, options) -> Result
solve_diagnostic(error) -> Diagnostic
```

| 契约 | 含义 |
| --- | --- |
| 输入 | 矩阵与形状参数，首个夹具使用「为线性方程组构造最小有效矩阵与形状参数，调用 solve_linear。对照组覆盖单位矩阵、非方阵与零矩阵」 |
| 成功 | 返回张量或分解结果，可按[验收用例](ACCEPTANCE.md)复核 |
| 失败 | 保留错误分类和出错上下文。不合法维度返回形状诊断 |
| 生命周期 | 调用方持有输入。跨调用保存的数据须显式复制或转移所有权 |
