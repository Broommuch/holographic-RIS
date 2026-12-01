# Fig. 3 信道估计器对比

从本目录运行 `generate_fig3_channel_baselines`。训练 SNR 从 0 到 24 dB，间隔 3 dB，每点运行 1,000 次配对试验，输出至 `results/`。小样本检查可运行 `generate_fig3_channel_baselines(24, fullfile(tempdir, 'fig3_smoke'))`。

运行 `generate_fig3_channel_baselines(10000, 'results_high_mc')` 可复现每个 SNR 点 10,000 次配对试验的结果。各 SNR 点沿用原随机种子，并以同一规则增加噪声样本。

## 实验设置

沿用原 Fig. 3 的 8×8 半波长 UPA、两位用户的角度和增益、32 个 QPSK 导频。参考波使用与第二阶段检测实验相同的固定空间四相位图，幅值为 1.5。三个估计器在每次试验中接收同一份强度观测，噪声方差按式 (53) 设置。按导频的用户顺序用式 (54) 和 (55) 统计误差。

- **Linearized LS** 用式 (44) 求复信道，从阵列相关峰连续读取 DOA，再用复最小二乘求增益并重构信道。
- **Projected WF** 从 Algorithm 1 的粗网格初值出发，对式 (16) 的强度损失做参数域投影梯度。用初始 Jacobian 的列尺度归一化参数坐标，并使用回溯步长。
- **Joint damped GN** 使用同一粗网格初值和参数约束，按式 (42) 和 (43) 及 Algorithm 1 进行迭代。GN 与 WF 共用 320 次迭代上限及相对步长阈值 `1e-7`。
- **Root CRLB** 用同一参考相位图和噪声方差计算。在 Fisher 信息中消除未知复增益后，对四个角度分量的方差下界取平均并开根。

## 输出

- `fig3_channel_baselines.png` 和 `fig3_channel_baselines.eps` 分别提供预览图和矢量图。交错的标记用于识别重合的 WF 和 GN 曲线。DOA 面板上的误差棒展示联合 GN 的逐点 95% Monte Carlo 置信区间。
- `snr_sweep.csv` 保存信道 NMSE、DOA RMSE、DOA 的 95% 置信区间、根 CRLB，以及迭代次数、强度前向计算次数和满足停止阈值的比例。前向计算次数包括回溯中试算强度的次数。
- `trial_results.mat` 保存实验设置、参考图、导频、真实点 Jacobian 和逐次试验统计量。
