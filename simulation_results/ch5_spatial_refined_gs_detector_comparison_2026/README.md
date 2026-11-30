# 图 7(b)：高阶 QAM 的近邻列表 GS

旧版算法 2 每步硬量化并反馈，连续更新跨不过判决门限时就会留在原星座点。本版在参考辅助 GS 的投影中保留连续状态、限制在 QAM 凸包内；最后在原始强度域对小范围的离散候选打分。它是算法 2 的高阶 QAM 扩展，图中标为 **List GS**。

## 复现

在 MATLAB R2023b 中切到本目录：

```matlab
generate_refined_gs_comparison("pilot")
generate_refined_gs_comparison
plot_refined_gs_comparison
```

完整仿真读取同级上一轮的 `ch5_spatial_high_order_detector_comparison_2026/results/high_order_detector_comparison_results.mat`，沿用其信道、空间四相参考、噪声、随机种子和每点 10,000 次双用户试验。每点重算联合 ML 和线性化，逐点核对错误计数是否与归档数据一致，并复用同一观测对应的 Projected WF 及旧版算法 2 的数据。试跑使用独立种子、每点 3,000 次，比较 4 步后硬判决、单独近邻列表、4 步加列表及 8 步加列表；所有配置都保留线性化硬判决作为候选，试跑数据不用于正式曲线。

## 检测与图形口径

- 从同一线性估计起步，先检验其量化判决的距离证书。未通过则执行 4 步不量化的参考辅助 GS 投影，再取各实、虚坐标上最近的两个电平，组合成至多 16 个局部候选；线性化硬判决也保留为候选。
- 使用未截断的原始强度观测，以强度残差最小为最终判决。列表内一旦通过同一距离证书即可返回；证书判决与精确联合 ML 的一致性在仿真中校验。检测不读取 ML 判决或发射真值来构造列表；没有随机重启、WF 精修或全星座回退。
- `Refined_GS_Mean_List_Scores` 是每个数据向量平均额外筛选的候选数，不计最初线性判决的证书残差；`Refined_GS_Mean_Updates` 是平均 GS 投影次数。两项不是耗时测量。候选上限 16 对应本实验双用户，不是任意用户数的上限。
- 正式图 `results/fig7b_refined_gs_ser` 输出 PNG、矢量 EPS 和可编辑 FIG，八条曲线同轴，16/64-QAM 的方法线型放在图内。经验零错误点留在 CSV，不替换为人造 SER 底限。
