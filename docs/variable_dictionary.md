# 变量字典

| 符号或字段 | 尺寸 | 含义 | 可访问范围 |
| --- | ---: | --- | --- |
| `Nx, Ny` | 标量 | UPA沿阵列坐标系x、y方向的阵元数 | 配置参数 |
| `array.ulaDirectionConvention` | 字符串 | 新配置为`azimuth_broadside`：ULA第一列为0度朝+y的方位角，忽略高度角；UPA不使用 | 配置约定 |
| `spectrum.gridSize` | 正奇数 | 基础谱网格，UPA为每轴点数；ULA的temporal仍用此一维点数 | 配置参数 |
| `spectrum.ulaGridSize` | 正奇数 | ULA两种积分及两种CovFit共用的独立点数，默认2001；temporal不变 | 配置参数 |
| `derived.ulaIntegrationGrid` | 结构体 | ULA四种静态重构共用流形、角节点及弧度权重；仅显式配置时创建 | 配置缓存 |
| `ulaAzimuthRad` | 场景为`(J+1)×K`，周期真值为`(J+1)×1` | 旋转后ULA实际方位`asin(u_x)`，不是标准笛卡尔`azElRad` | 真值或诊断量 |
| `M` | 标量 | 阵元总数 `Nx*Ny` | 派生配置 |
| `J` | 标量 | 根据干扰方向和INR数组推导的干扰数 | 派生配置 |
| `K, L` | 标量 | 处理周期数和每周期快拍数 | 配置参数或扫描参数 |
| `eta, DeltaEta` | `3×K` | `[横滚角;俯仰角;偏航角]`姿态及其偏差，单位为弧度 | 场景真值 |
| `R_k` | `3×3` | 从阵列坐标系到世界坐标系的 `Rz Ry Rx` 旋转矩阵 | 场景真值 |
| `uWorld` | `3×(J+1)` | 世界坐标系中的固定单位方向 | 配置先验 |
| `uArray_k` | `3×(J+1)` | 当前周期在阵列坐标系中表示的方向 | 真值或诊断量 |
| `xi_k` | `2×(J+1)` | 阵列坐标系x、y方向余弦 | 真值或诊断量 |
| `A_k` | `M×(J+1)` | 真实导向矢量矩阵，第一列为期望信号 | Oracle或指标模块 |
| `aRef` | `M×1` | 名义期望导向矢量参考 | 算法先验 |
| `X_k` | `M×L` | 复数阵列接收快拍 | 算法观测 |
| `Rx_k` | `M×M` | 样本协方差矩阵 `X X^H/L` | 算法观测 |
| `Rin_k` | `M×M` | 理论干扰加噪声协方差矩阵 | Oracle或指标模块 |
| `RinHat_k` | `M×M` | 重构得到的INCM | 算法估计量 |
| `incm.localCovfit.loadingRatio` | 标量 | 两种CovFit共用的Capon相对加载系数，保留原细化版默认0.001 | 配置参数 |
| `incm.localCovfit.fitRegularization` | 标量 | 两种CovFit共用的NNLS正则项，保留原细化版默认0 | 配置参数 |
| `incm.localCovfit.peakThresholdRatio` | 标量 | 共用局部峰相对门限，默认0.15 | 配置参数 |
| `incm.localCovfit.peakNmsRadiusBins` | 非负整数 | 共用非极大值抑制半径，默认0 | 配置参数 |
| `incm.localCovfit.maximumCandidateCount` | 正整数 | 共用干扰候选上限，另受`M-1`限制，默认7 | 配置参数 |
| `incm.localCovfit` | 结构体 | 两种CovFit唯一参数入口；只有radiusBins/solver供连续细化分支使用 | 配置参数 |
| `incm.staticCovfit` | 结构体 | 历史兼容镜像，校验时由localCovfit共用字段同步，不再独立调参 | 兼容字段 |
| `initialCandidateNodes` | `N×2` | 两种CovFit在细化分支之前的相同候选，前D行为期望字典 | 方法诊断 |
| `refinementApplied` | 逻辑标量 | 是否执行连续干扰方向优化，普通版false、细化版true | 方法诊断 |
| `incm.localCovfit.radiusBins` | 正标量 | 连续干扰峰搜索半径，UPA按方向余弦间隔，ULA按共用角网格步长；默认2不是2°，2001点ULA约0.180° | 配置参数 |
| `incm.localCovfit.solver` | 结构体 | 局部细化的迭代上限、最优性/约束/步长及接受容差 | 配置参数 |
| `relativeKktResidual` | 非负标量 | 非负功率拟合的相对KKT违反程度，局部方法超过阈值时报错 | 数值诊断 |
| `p_k, c_k` | 网格矩阵 | 残余Capon谱和时序增强谱 | 估计量或状态量 |
| `G_k` | 平移诊断量 | 从上一周期空间谱到当前周期空间谱的对齐关系 | 估计量或状态量 |
| `w` | `M×1` | 复波束形成权值 | 算法输出 |
| `sinrLinear` | 标量或数组 | 期望输出功率与干扰加噪声输出功率之比 | 主要原始指标 |
| `sinrDb` | 标量或数组 | 在线性域汇总后执行 `10*log10` 得到的指标 | 报告指标 |
| `desiredGain` | 标量或数组 | 实际权值下的期望方向增益，即期望导向响应模平方 | 依赖权值尺度 |
| `interferenceLeakage` | 标量或数组 | 实际权值下的总干扰输出功率，不含接收机噪声 | 依赖权值尺度 |
| `unitNormDesiredGain` | 标量或数组 | `desiredGain` 除以 `norm(w)^2`，反映等权值范数下的期望增益 | 跨方法诊断指标 |
| `unitNormInterferenceLeakage` | 标量或数组 | `interferenceLeakage` 除以 `norm(w)^2`，反映等权值范数下的干扰残留 | 跨方法诊断指标 |
| `desiredSteeringMismatchNormalized` | 标量或数组 | 式（3-10）定义的期望信号归一化导向矢量失配 | 场景评价指标 |
| `incmNmse` | 标量或数组 | 相对Frobenius误差的平方 | 指标 |
| `exp02MethodNames` | `1×N_method`字符串 | 实验2实际计算、绘图和导出的方法子集及顺序 | 配置参数 |
| `classicJitterMethodNames` | `1×N_method`字符串 | 独立经典方法抖动实验实际执行的方法及绘图顺序 | 配置参数 |
| `classicTuning.snapshotCounts` | 正整数向量 | 经典参数研究分别评价的每周期快拍数，当前为8和64 | 配置参数 |
| `classicTuning.scoreRule` | 字符串 | 参数筛选评分规则，固定为各抖动点中位SINR的最小值 | 配置参数 |
| `minimumPointMedianSinrDb` | 标量 | 一条抖动扫描曲线中最低的逐点中位SINR | 参数筛选指标 |
| `validCandidate` | 逻辑标量 | 参数候选是否满足标定和求解可行性 | 参数筛选诊断 |
| `selection` | 结构体 | 替换前参数研究对DL、ESP、WCO和旧静态Capon积分INCM锁定的参数；其中旧静态INCM字段不适用于当前CovFit | 历史smoke输出/验证输入 |
| `nlmsState` | 结构体 | NLMS上一周期权值 | 算法状态 |
| `rlsState` | 结构体 | RLS上一周期权值和逆相关矩阵 | 算法状态 |
| `epsilonS` | 标量 | WCO或鲁棒权值使用的球形导向不确定集半径 | 离线标定配置 |

实验 6–8 在每条观测上先除以该方法的权值范数平方，再统计并导出等范数指标。
将权值整体乘以非零复标量，实际增益和泄漏会同比缩放，等范数指标与 SINR 保持不变。
对白噪声，等范数噪声功率等于单阵元噪声功率。因此逐样本的 SINR 等于期望源功率乘以等范数
期望增益，再除以等范数干扰泄漏与单阵元噪声功率之和。分别计算的增益与泄漏中位数无法直接重建 SINR 中位数。

信号源列顺序固定为期望信号在前，随后按配置顺序排列各干扰信号。传感器顺序为 `vx kron vy`。实验原始数组的前两维固定为 `试次×周期`，若存在扫描点和方法或消融变体，则依次放在后续维度。同一观测对应的快拍签名会复制到所有比较方法或变体，用于证明配对实验确实使用相同数据。只有不适用于某种方法的INCM指标允许使用NaN；主要SINR、期望增益和干扰泄漏必须为有限值。
