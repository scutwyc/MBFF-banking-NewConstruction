# MBFF-banking-NewConstruction

**new-construction** 基于 [Lin-HKUST-Guangzhou/mbff-banking](https://github.com/Lin-HKUST-Guangzhou/mbff-banking) 的源码进一步开发，面向 ICCAD 2024 Problem B 的多位触发器（MBFF）合并与布局优化。项目保留上游的紧凑布局和迭代匹配流程，增加多分支构造、局部时序优化与布局重组，沿用上游的 [MIT 许可证](LICENSE)。

## 与上游源码的对比

唯一基线为上游 [mbff-banking 的原始源码提交 `b27a8a3`](https://github.com/Lin-HKUST-Guangzhou/mbff-banking/tree/b27a8a3c1dc8d2cb03b3d7affd50a15ce18d61ac)，直接从该提交构建。下表比较两个求解器在相同输入上的最终布局，加权得分越低越好。

**本版在七个算例上都降低了加权得分，但总用时增加了 29.868 秒（63.32%）。** 降分幅度最大的算例是 `hiddencase02`，降幅为 13.5262%。

| 算例 | 上游得分 | 本版得分 | 降分率 | 上游用时（秒） | 本版用时（秒） |
| :--- | ---: | ---: | ---: | ---: | ---: |
| testcase1_0812 | 739,368,290 | 738,932,534 | 0.0589% | 2.774 | 6.749 |
| testcase2_0812 | 801,657 | 739,947 | 7.6978% | 11.107 | 11.795 |
| testcase3 | 727,552,314 | 727,215,554 | 0.0463% | 7.996 | 14.115 |
| hiddencase01 | 32,163,127 | 31,996,602 | 0.5178% | 1.572 | 6.370 |
| hiddencase02 | 11,887,014 | 10,279,154 | 13.5262% | 11.458 | 13.516 |
| hiddencase03 | 56,048,239 | 55,907,250 | 0.2515% | 4.256 | 10.320 |
| hiddencase04 | 727,626,524 | 727,281,754 | 0.0474% | 8.006 | 14.174 |
| **汇总** | **68,001,180.61** | **65,759,307.46** | **0.4039%** | **47.171** | **77.039** |

### 实验口径

- 两个版本均在 Ubuntu / WSL 2 下使用 GCC 15.2.0、C++17 和 CMake Release（`-O3`）构建。每个算例各跑三轮，轮换两个版本的先后顺序。计时从启动求解命令到进程结束，包含本版的 Python 调度和布局写出，不含编译和官方评估。
- 得分沿用上游 [run.py](https://github.com/Lin-HKUST-Guangzhou/mbff-banking/blob/b27a8a3c1dc8d2cb03b3d7affd50a15ce18d61ac/run.py) 的算法。将评估器打印的 TNS、功耗、面积和超限网格数分别乘以算例权重，逐项取整后求和，记为 `score`。评估器直接输出的浮点数 `Final score` 单独记为 `official`，两者受输出精度和取整影响，可能略有差异。
- 汇总行的得分为七例得分的几何平均，降分率为七个单例降分率的几何平均。每例降分率为 `1 − 本版得分 / 上游得分`。用时先取各算例的三轮中位数，再将七个中位数相加。汇总按未舍入值计算，结果仅适用于本次环境和这七个算例。
- [benchmark.json](benchmark.json) 保存同批对照的 42 条记录，`mbff-banking` 代表上游原版，`new-construction` 代表本版。每种不同的输出布局均通过上游评估器检查，同一算例中 SHA-256 相同的输出复用评估结果。[verification.json](verification.json) 另存本版的单轮验证与求解日志，不参与上表计时。

## 相对上游的主要改动

1. **扩展构造方式**。在标准构造外增加镜像扫描和逐 bit 匹配。镜像分支改变候选位置的扫描方向，逐 bit 分支按 D/Q 引脚距离为逻辑位寻找候选位置，再用最小代价匹配确定槽位。实现见 [algorithm_core.cpp](src/algorithm_core.cpp)。
2. **细化与重组布局**。对时序关键的触发器尝试型号替换、引脚重排和局部移动。将共享逻辑位或争用物理位置的改动分为连通分量，逐个评估时序、功耗、面积和密度代价，保留能降低代价的组合。实现见 [refinement.cpp](src/refinement.cpp)。
3. **减少重复计算**。在 Ubuntu / WSL 的默认流程中，三个分支共用输入解析结果和按需建立的初始时序路径，各自独立更新布局。联合搜索先在相同尺寸和位数的候选中排除被支配的型号，再枚举槽位排列。日志中的 `shared initialization`、`pruned_models` 和 `skipped_trials` 可用于核对执行情况。原生 Windows 使用独立进程构造。

## 构建与复现

建议使用 Ubuntu 或 WSL、CMake 3.14 及以上、支持 C++17 的 GCC 和 Python 3.7 及以上版本。Python 入口只依赖标准库。从本仓库根目录执行以下命令，将上游源码、测试数据和官方评估器放到独立目录。

```sh
UPSTREAM=$(mktemp -d)
git clone https://github.com/Lin-HKUST-Guangzhou/mbff-banking.git "$UPSTREAM"
git -C "$UPSTREAM" checkout --detach b27a8a3c1dc8d2cb03b3d7affd50a15ce18d61ac

cmake -S "$UPSTREAM" -B "$UPSTREAM/build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$UPSTREAM/build" -j4
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
```

以下以 `testcase2_0812` 为例。上游直接调用二进制程序，本版通过 [solve.py](solve.py) 使用默认的 `blend` 流程。

```sh
INPUT="$UPSTREAM/testcases/testcase2_0812.txt"
"$UPSTREAM/build/mbff" "$INPUT" upstream.out
python3 solve.py "$INPUT" new-construction.out

"$UPSTREAM/official_evaluator" "$INPUT" upstream.out
"$UPSTREAM/official_evaluator" "$INPUT" new-construction.out
sha256sum upstream.out new-construction.out
```

可在 [benchmark.json](benchmark.json) 中按算例名和版本名查找对应的 `official` 和 `sha256`。若本版使用其他构建目录，在求解命令末尾添加 `--binary /path/to/mbff`。
