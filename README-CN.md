# mini-rf-circuit-debugging

从零实现、零依赖的 C 语言射频电路调试技术：驻波比与回波损耗测量、滤波器插损表征、阻抗匹配网络调谐、振荡器相位噪声分析、放大器偏置稳定性评估、SMA 连接器板载引出设计、屏蔽腔体隔离度评估及软件定义无线电信号处理。

## 子模块

| 子模块 | 主题 | 核心课程 |
|---|---|---|
| [mini-antenna-vswr-return-loss-test](mini-antenna-vswr-return-loss-test/) | 驻波比、回波损耗、反射系数、史密斯圆图、矢网校准（SOLT/TRL）、阻抗匹配、S 参数 | MIT 6.630, Stanford EE359, Berkeley EE117 |
| [mini-filter-insertion-loss-measurement](mini-filter-insertion-loss-measurement/) | 插损测量、滤波器理论、矢网误差修正、校准、S 参数去嵌入 | MIT 6.630, Stanford EE359, Michigan EECS 411 |
| [mini-matching-network-lc-stub-tuning](mini-matching-network-lc-stub-tuning/) | L 型网络设计、T/Pi 型网络合成、单/双枝节调谐、四分之一波长变换器、Q 值控制 | MIT 6.630, Stanford EE359, Georgia Tech ECE 6350 |
| [mini-phase-noise-oscillator-measure](mini-phase-noise-oscillator-measure/) | 相位噪声测量、Leeson 模型、Hajimiri-Lee 模型、艾伦方差、抖动分析、PLL 噪声预算 | MIT 6.776, Stanford EE314, UCLA EE215A |
| [mini-rf-amplifier-bias-stability-measure](mini-rf-amplifier-bias-stability-measure/) | 偏置网络设计、Rollett K 因子、稳定性圆、热分析、放大器表征电路 | MIT 6.776, Stanford EE314, Berkeley EE242 |
| [mini-rf-connector-sma-board-launch](mini-rf-connector-sma-board-launch/) | SMA 连接器几何、板载引出设计、传输线建模、去嵌入、矢网校准 | MIT 6.630, Georgia Tech ECE 6350, ETH 227-0455 |
| [mini-rf-shielding-cavity-isolation](mini-rf-shielding-cavity-isolation/) | 射频屏蔽理论、腔体谐振模式、孔径泄漏、缝隙转移阻抗、屏蔽效能 | MIT 6.630, Stanford EE359, Missouri S&T EE 360 |
| [mini-software-defined-radio-sdr-lab](mini-software-defined-radio-sdr-lab/) | 数字下变频（DDC）、NCO/CORDIC、AM/FM 解调、FIR 滤波器设计、IQ 信号处理 | Stanford EE359, Berkeley EE123, MIT 6.02 |

## 设计理念

- **零依赖** — 仅使用 ISO C 标准库（C99/C11）；不依赖任何外部数学库或射频库。
- **从零构建** — 每个算法均基于第一性原理实现：史密斯圆图计算、S 参数代数、Leeson 方程、Rollett 稳定性判据、CORDIC 旋转。
- **面向测量** — 代码围绕真实射频台架测量构建：矢网扫频、频谱仪迹线、示波器时域采集。
- **分层知识体系** — 头文件标注知识层级（L1 定义至 L6 实验），并附有教材参考（Pozar、Gonzalez、Ludwig & Bogdanov）。

## 构建

每个子模块可使用任意 C99 兼容编译器独立编译。示例：

```bash
cd mini-antenna-vswr-return-loss-test
gcc -std=c99 -O2 -Wall -Wextra -o build/antenna_vswr_test \
    src/*.c -Iinclude -lm
./build/antenna_vswr_test
```

构建所有子模块：

```bash
for sm in mini-*/; do
    echo "正在构建 $sm..."
    (cd "$sm" && mkdir -p build && gcc -std=c99 -O2 -Wall -Wextra -o build/main src/*.c -Iinclude -lm)
done
```

## 项目结构

```
mini-rf-circuit-debugging/
├── mini-antenna-vswr-return-loss-test/      # 驻波比、回波损耗、史密斯圆图、矢网 SOLT/TRL 校准
├── mini-filter-insertion-loss-measurement/   # 滤波器插损、误差修正、去嵌入
├── mini-matching-network-lc-stub-tuning/     # L 型网络、T/Pi 型合成、单/双枝节调谐
├── mini-phase-noise-oscillator-measure/      # Leeson/Hajimiri-Lee 模型、艾伦方差、PLL 噪声
├── mini-rf-amplifier-bias-stability-measure/ # 偏置网络、Rollett K 因子、热稳定性
├── mini-rf-connector-sma-board-launch/       # SMA 几何、板载引出、去嵌入、矢网校准
├── mini-rf-shielding-cavity-isolation/       # 腔体谐振器、孔径泄漏、屏蔽效能
├── mini-software-defined-radio-sdr-lab/      # DDC、NCO/CORDIC、AM/FM 解调、FIR 滤波器设计
├── .gitignore                                # 构建产物、IDE 文件、操作系统文件
├── README.md                                 # 英文版
└── README-CN.md                              # 中文版（本文件）
```

## 许可证

MIT 许可证 — 详见各子模块目录。
