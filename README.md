# 电池等效电路、HPPC 参数辨识与 EKF SOC 估计

[RC1.m](RC1/RC1.m) 用一阶 RC 等效电路模拟电池在放电脉冲下的端电压和荷电状态（SOC）。参数辨识提供 [classic_identity.m](identity/classic_identity.m) 和 [joint_identity.m](identity/joint_identity.m) 两个入口，分别使用断流恢复段拟合和放电段与恢复段联合拟合，辨识 25 °C HPPC 数据中的欧姆内阻 $R_0$、极化电阻 $R_1$ 和极化电容 $C_1$。[OCV_SOC.m](SOC/OCV_SOC.m) 从 Panasonic 18650PF 电芯的 25 °C C/20 放电试验中提取 OCV–SOC 曲线。

HPPC（Hybrid Pulse Power Characterization，混合脉冲功率特性测试）通过短时充放电脉冲测量电池的电压响应。两个辨识脚本都用电流切换时的电压突变估计 $R_0$。经典方法从断流恢复曲线计算极化参数，联合方法以恢复段拟合结果为初值，再优化放电段和恢复段的端电压误差。

[SOC_EKF.m](SOC/SOC_EKF.m) 使用一阶 RC 模型和扩展卡尔曼滤波（EKF）估计 25 °C 行车工况下的 SOC，并与安时积分参考比较。

## 运行方法

在 MATLAB 中将当前文件夹切换到项目根目录（本 README 所在目录），按需运行以下命令。也可以直接在 MATLAB 编辑器中运行各脚本。辨识和 OCV–SOC 脚本会以自身位置为起点查找数据，无需手动填写本机路径。

```matlab
run(fullfile('RC1', 'RC1.m'))
run(fullfile('identity', 'classic_identity.m'))
run(fullfile('identity', 'joint_identity.m'))
run(fullfile('SOC', 'OCV_SOC.m'))
run(fullfile('SOC', 'SOC_EKF.m'))
```

两个辨识脚本在文件中间定义了局部函数 `polarization_voltage`，需要 MATLAB R2024a 或更新版本。[MathWorks 局部函数文档](https://www.mathworks.com/help/matlab/matlab_prog/local-functions-in-scripts.html)

`SOC_EKF.m` 当前默认回放 25 °C US06。运行前按本机数据位置检查脚本开头的 `raw_file`。回放 HWFTb 或 UDDS 时，将它改为对应工况的 MAT 文件。

如需打开一阶 RC 的 Simulink 模型，在项目根目录运行以下命令。

```matlab
open_system(fullfile('RC1', 'RC1_Simulink_Demo.slx'))
```

| 目录 | 内容 |
| --- | --- |
| [`RC1/`](RC1/) | 一阶 RC 仿真脚本、示例曲线和 Simulink 模型 |
| [`identity/`](identity/) | 两种参数辨识脚本、共用的 [25 °C HPPC 数据](identity/HPPC_25C_full.csv) 及结果图 |
| [`SOC/`](SOC/) | OCV–SOC 曲线提取、EKF SOC 估计与三种工况的对比图 |
| [`datasets/`](datasets/) | Panasonic 18650PF 原始试验数据，含 OCV–SOC 脚本读取的 25 °C C/20 放电 MAT 文件 |

## 一阶 RC 模型仿真

等效电路由开路电压源、串联欧姆内阻 $R_0$ 和一个由 $R_1$ 与 $C_1$ 并联组成的极化支路构成。脚本约定放电电流为正，用安时积分更新 SOC，通过 `interp1` 对内置 SOC–OCV 表做线性插值，再扣除欧姆压降和极化电压 $U_p$ 得到端电压 $U_t$。

$$
\begin{aligned}
\mathrm{SOC}_{k+1} &= \mathrm{SOC}_k - \frac{I_k\,\Delta t}{3600Q} \\
U_{p,k+1} &= \alpha U_{p,k}+(1-\alpha)R_1 I_k,\qquad \alpha=e^{-\Delta t/(R_1C_1)} \\
U_{t,k} &= \mathrm{OCV}(\mathrm{SOC}_k)-I_kR_0-U_{p,k}
\end{aligned}
$$

| 项目 | 默认设置 |
| --- | --- |
| 容量 $Q$ | 3 Ah |
| $R_0$、$R_1$、$C_1$ | 0.03 Ω、0.02 Ω、2000 F |
| 初始状态 | SOC 为 80%，极化电压为 0 V |
| 仿真时间与步长 | 0–240 s，步长 1 s |
| 放电脉冲 | 第 20 s 接通 2 A 负载，第 80 s 断开 |

脚本绘制电流、端电压与开路电压、SOC 三张子图。接通负载时，端电压先因欧姆压降突降，再随极化电压建立和 SOC 下降而继续降低。断流时，端电压先回跳，然后逐渐趋近开路电压，SOC 保持在约 78.89%。

![一阶 RC 模型仿真曲线，依次为电流、端电压与开路电压、SOC](RC1/RC1.png)

## OCV–SOC 曲线

`SOC/OCV_SOC.m` 读取 25 °C C/20 放电试验文件中的 `meas.Voltage` 和 `meas.Ah`，截取第 `7:1247` 条记录。脚本以该段的总放电量归一化 SOC，并以低 SOC 到高 SOC 的顺序绘制电压曲线。运行后，`SOC_list` 和 `OCV_list` 保存在 MATLAB 工作区中，并写入 [`OCV_SOC_25C_C20.mat`](SOC/OCV_SOC_25C_C20.mat) 供 EKF 读取。

![25 °C C/20 放电试验提取的 OCV–SOC 曲线](SOC/OCV_SOC.png)

## HPPC 参数辨识

脚本读取 CSV 的 `Time`（s）、`Voltage`（V）和 `Current`（A）三列，并用 `I = -T.Current` 将放电电流转换为正值。以下索引是 MATLAB 数据表的行号，从 1 开始计数，表头除外。

| 数据段 | 行号 |
| --- | --- |
| 放电脉冲接通前后 | `1944 → 1945` |
| 放电脉冲段 | `1945:2045` |
| 放电脉冲断开前后 | `2045 → 2046` |
| 断流后的静置段 | `2046:2345` |
| 经典方法的电压计算与绘图窗口 | `1935:2345` |
| 联合拟合与绘图窗口（去重前） | `1942:2345` |

### 欧姆内阻 $R_0$

分别取脉冲接通和断开前后的相邻采样点，计算两次电压变化量与电流变化量的绝对值之比，再取平均。

$$
R_0=\frac{1}{2}\left(\frac{|\Delta V_{\mathrm{on}}|}{|\Delta I_{\mathrm{on}}|}+\frac{|\Delta V_{\mathrm{off}}|}{|\Delta I_{\mathrm{off}}|}\right)
$$

### 经典恢复段辨识

`classic_identity.m` 将恢复段电压相对末点的偏差换算为 mV，再用 `fminsearch` 拟合单指数恢复曲线。拟合变量为渐近电压偏移量、恢复幅值的对数和时间常数的对数，随后将电压量换算回 V，得到 `V_infinity` 和 `A`。

$$
V_{\mathrm{rest}}(s)=V_\infty-Ae^{-s/\tau}
$$

用平均脉冲电流 $I_p$ 和脉冲持续时间 $T_p$ 计算 $R_1$，再计算 $C_1$。代码用 `-expm1(-Tp / tau)` 计算 $1-e^{-T_p/\tau}$。

$$
R_1=\frac{A}{I_p(1-e^{-T_p/\tau})},\qquad C_1=\frac{\tau}{R_1}
$$

脚本通过 `tau = exp(params(3))` 将对数参数还原为时间常数。辨识得到的 $R_1$ 和 $\tau$ 随后用于实测电流驱动的极化电压递推。

端电压计算窗口为 `1935:2345`，保留其中的重复记录，首点极化电压设为零。脚本使用实际采样间隔递推极化电压，再计算 $U_{\mathrm{sim}}=V_\infty-R_0I-U_p$。横坐标采用 CSV 的原始 `Time`，红线为仿真值，蓝线为实测值。

目录内保存的经典方法示例图如下，红线为仿真值，蓝线为实测值。该图片尚未反映当前时间常数还原后的计算结果，最新数值见参考结果表。

![经典方法保存的端电压示例图](identity/U_sim_classic.png)

### 联合辨识

#### 初值估算

将断流后第一个采样时刻记为 $t_{\mathrm{off}}$，以 $s=t-t_{\mathrm{off}}$ 作为静置段的相对时间。用 `fminsearch` 最小化静置电压的残差平方和，拟合恢复曲线。

$$
V_{\mathrm{rest}}(s)=B-Ae^{-s/\tau_{\mathrm{init}}}
$$

$B$ 为拟合曲线趋近的电压，$A$ 为电压恢复幅值，$\tau_{\mathrm{init}}$ 为时间常数初值。脚本以 $\log(\tau_{\mathrm{init}})$ 作为拟合变量，通过取指数保证时间常数为正。

初值估算将脉冲近似为恒流，并取脉冲前极化电压为零。用脉冲段的平均电流 $I_p$ 和脉冲首个采样点到静置首个采样点的时间差 $T_p$ 计算极化电阻初值。

$$
R_{1,\mathrm{init}}=\frac{A}{I_p\left(1-e^{-T_p/\tau_{\mathrm{init}}}\right)}
$$

#### 放电段与恢复段联合拟合

从放电开始前 3 条数据到静置段末尾截取计算窗口。若相邻记录的时间、电流和电压均相同，只保留第一条。局部函数 `polarization_voltage` 将窗口首点的极化电压置为零，再用实际采样间隔 $\Delta t_k=t_{k+1}-t_k$ 与区间起点的实测电流 $I_k$ 递推极化电压。

$$
\begin{aligned}
\alpha_k &= e^{-\Delta t_k/\tau} \\
U_{p,k+1} &= \alpha_k U_{p,k}+(1-\alpha_k)R_1 I_k \\
U_{\mathrm{sim},k} &= B-I_kR_0-U_{p,k}
\end{aligned}
$$

联合拟合固定 $B$ 和 $R_0$，以初值估算得到的 $R_{1,\mathrm{init}}$、$\tau_{\mathrm{init}}$ 启动 `fminsearch`，在对数空间优化 $R_1$ 和 $\tau$。目标函数是放电段与恢复段的端电压均方误差之和，两段权重相同。放电前的静置点用于初始化和绘图，拟合权重为零。优化完成后，用 $C_1=\tau/R_1$ 计算极化电容。

## 参考结果与端电压对比

使用仓库内 CSV，按两个脚本当前的公式用 Python/SciPy 独立复算，得到以下参考值。

| 参数 | 经典恢复段辨识 | 联合辨识 |
| --- | --- | --- |
| $R_0$ | 0.0236 Ω | 0.0236 Ω |
| 渐近电压（`V_infinity` / `B`） | 4.157819 V | 4.157819 V |
| 恢复段拟合幅值 $A$ | 21.065 mV | 21.065 mV |
| 时间常数 $\tau$ | 5.244 s | 1.018 s |
| $R_1$ | 8.533 mΩ | 17.086 mΩ |
| $C_1$ | 614.6 F | 59.6 F |
| 全窗口端电压 RMSE | 16.047 mV | 4.73 mV |

两种方法的 RMSE 分别覆盖各自的计算窗口。经典方法采用 `1935:2345` 的全部记录，联合方法采用 `1942:2345` 去重后的记录，均包含放电前的静置点。

联合脚本以放电脉冲首个采样点为绘图时间零点，蓝线为仿真端电压，红线为实测端电压。命令窗口输出 `B`、`A`、`R1`、`tau`、`C1` 和全窗口端电压 RMSE，其中 `A` 的输出数值单位为 V。

![联合拟合的端电压对比，蓝色为仿真电压，红色为实测电压](identity/U_sim_joint.png)

联合脚本还用同一 CSV 中的另一段放电脉冲验证辨识参数。脚本以第 `99:101` 行的平均电压作为初始开路电压，回放第 `102:502` 行并单独输出测试段 RMSE。

![联合辨识参数在另一段放电脉冲上的端电压对比](identity/U_sim_joint_validation_25C_1p45A.png)

## 25 °C 工况下的 EKF SOC 估计

[SOC_EKF.m](SOC/SOC_EKF.m) 读取工况的时间、电流、端电压和累计安时量。[EKF.m](SOC/EKF.m) 以 SOC 和极化电压 $U_p$ 为状态，用实际采样间隔递推，并用实测端电压与预测端电压之差修正状态。当前初始 SOC 为 100%，初始极化电压为 0 V。三种工况统一使用单段 HPPC 联合辨识得到的固定参数 $R_0=23.6\,\mathrm{m\Omega}$、$R_1=17.086\,\mathrm{m\Omega}$、$C_1=59.6\,\mathrm{F}$，时间常数 $\tau_1=R_1C_1\approx1.02\,\mathrm{s}$。SOC 递推和 Ah 参考均采用 $2.9\,\mathrm{Ah}$。

### 三种工况的基线结果

以下数值使用原始 MAT 数据和当前 EKF 公式在 Python 中独立复算，覆盖各工况的全部记录，包含末尾静置段。SOC 误差以 Ah 参考为基准。开环端电压 RMSE 以 Ah 参考 SOC 查 OCV、用实测电流递推极化电压，再与实测端电压比较。

| 25 °C 工况 | SOC 平均偏差（百分点） | SOC RMSE（百分点） | SOC 最大绝对误差（百分点） | 开环端电压 RMSE（mV） |
| --- | ---: | ---: | ---: | ---: |
| [HWFTb](SOC/SOC_EKF_HWFTb_25C.png) | −4.29 | 4.71 | 9.43 | 72.1 |
| [UDDS](SOC/SOC_EKF_UDDS_25C.png) | −0.94 | 1.37 | 7.27 | 18.9 |
| [US06](SOC/SOC_EKF_US06_25C.png) | −4.37 | 5.05 | 11.82 | 58.4 |

纯电流积分与 Ah 参考的最大差异小于 0.15 个百分点。加入电压更新后，HWFTb 和 US06 的 SOC 持续偏低，UDDS 在低 SOC 段的误差也明显增大。即使用 Ah 参考 SOC 做开环回放，HWFTb 和 US06 的预测端电压仍平均偏高约 47 mV 和 42 mV。偏高的预测电压会在 EKF 更新中把 SOC 往下拉。HWFTb 断流后第 5 到第 120 秒，实测电压仍回升约 237 mV，说明现有约 1 s 的极化支路难以覆盖慢恢复过程。

### 下一步按 SOC 辨识一阶 RC 参数

1. 确认适用于工况数据的参考容量和 SOC 端点。当前 C/20 曲线按截取段的约 2.995 Ah 归一化，EKF 与 Ah 参考则使用 2.9 Ah。标定前统一三个环节的 SOC 定义。
2. 用完整的 25 °C HPPC 数据按 SOC 标定点辨识 $R_0$、$R_1$ 和 $\tau_1$。从电流阶跃前后的电压变化估计 $R_0$，用多个倍率的放电脉冲和断流恢复段拟合 $R_1$ 和 $\tau_1$，重点覆盖 5%～20% SOC。
3. 保留一阶 RC 和 EKF，在线按估计 SOC 在相邻标定点间插值。三种工况共用同一套参数表，并与上表的固定参数基线比较开环端电压 RMSE、SOC RMSE 和低于 15% SOC 的最大绝对误差。
4. 如果分 SOC 的一阶 RC 模型仍无法同时拟合快压降和慢恢复，再增加第二个极化支路。模型验证后再根据电压创新调整 EKF 噪声协方差。

## 使用其他数据

更换数据时，按新脉冲更新 `R0_id`、`pulse_rows` 和 `rest_rows`。将辨识结果用于 `RC1/RC1.m` 仿真时，可手动替换脚本开头的 `R0`、`R1`、`C1`，电阻按 Ω 填写，例如将 17.086 mΩ 填为 `0.017086`。
