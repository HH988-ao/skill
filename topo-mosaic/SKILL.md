---
name: topo-mosaic
display_name: 分幅地形图拼接
display_name_en: Sheet Topographic Map Mosaic
description: "把「文件名即图幅号」的标准分幅扫描地形图（1:1万 为主，GB/T 13989 老分幅），自动纠偏、裁内图廓、按图幅号赋真实经纬度，拼成一张带坐标的正射底图（CGCS2000 经纬度 EPSG:4490）。核心能力：图幅号解析与四至反算、暗度投影+方差法自动纠偏（修正扫描倾斜 -0.3°~-0.6°）、内图廓自动检测（双线+尺寸约束选内线）、GDAL 流式拼接（空区透明）。当用户提到地形图拼接/拼地形图/分幅图拼图/扫描地形图配准/图幅号摆位/1:1万图幅/地形图镶嵌/正射底图拼接，或手头有一批 F49Gxxxxxx 之类按图幅号命名的扫描 tif 想拼成整张带坐标的图时使用。"
description_zh: "标准分幅扫描地形图自动纠偏+裁图廓+赋经纬度+拼接，输出 EPSG:4490 带坐标正射底图"
description_en: "Auto deskew, crop map frame, georeference by sheet number, and mosaic standard sheet topo maps into a georeferenced EPSG:4490 basemap"
examples_zh:
- "帮我把 G 盘这批 F49G 开头的地形图拼成一张带坐标的图"
- "这些 1:1万 分幅扫描图，按图幅号拼成某县整县地形图"
- "地形图拼完以后接缝有色差，帮我匀一下"
examples_en:
- "Mosaic these F49G* sheet scans into one georeferenced image"
- "Assemble the 1:10000 sheets into a county-wide basemap by sheet number"
version: 1.0.0
author: HH988
agent_created: true
---

# 分幅地形图拼接（topo-mosaic）

把一批「文件名就是图幅号」的标准分幅扫描地形图，自动拼成一张**带真实经纬度**的正射底图，可直接拖进 ArcGIS Pro 叠加矢量、量距、出图。

## 一、适用场景与前提

**适用**：标准分幅扫描图（1:1万 最常见，也含 1:5千/1:2.5万 的同类），文件名含图幅号，如：
```
(簕竹圩)F49G034021.tif
F49G035014（那透）.tif
```

**前提**：
1. 文件名里能提取出图幅号（`F49G034021` 这种）
2. 扫描图是**标准分幅**，图廓线、方里网齐全（哪怕有轻微倾斜、有图廓外注记都行）
3. 机器上装好 ArcGIS Pro（用它的 Python）或任意带 `numpy + Pillow + scipy + GDAL` 的 Python

**不适用**：任意无图幅号的照片、非标准分幅的示意图、已经带坐标的 DOM/DEM（那种直接 Mosaic 就行，不需要本 skill）。

## 二、图幅号 → 经纬度 的规则（核心）

中国 1:1万 标准分幅（GB/T 13989-1992 老分幅，也是这批图用的）：

- **1:100万 图幅**：经差 6° × 纬差 4°，按行列编号。如 `F49` = 纬度 20~24°N、经度 108~114°E（F 行第 49 列）
- **1:1万 分幅**：把 1:100万 图幅纵、横各分 96 份 → 每幅**纬差 2.5′（2′30″）、经差 3.75′（3′45″）**
- 图幅号后 6 位：前 3 位 = 行号（**从北向南**，1 最北），后 3 位 = 列号（**从西向东**，1 最西）

例如 `F49G037021`：
- 行 37 → 北纬 = 24° − (37−1)×2.5′ = 24° − 1°30′ = **22°30′N**，南纬 22°27′30″
- 列 21 → 东经 = 108° + (21−1)×3.75′ = 108° + 1°15′ = **109°15′E**，东至 109°18′45″

> 图幅号里的 `G` 是比例尺代码（G=1:1万，E=1:5万，D=1:10万…）。只认 `G` 的情况见代码里的 `parse_sheet_no`。

## 三、怎么用

### 方式 A：直接跑脚本（推荐）

在 ArcGIS Pro 自带 Python 下：

```bash
python scripts/topo_mosaic.py \
  --in "G:\...\01 地形图已编名" \
  --out "G:\...\拼接成果" \
  --res 1.0 \
  --name "某县_1m_拼接" \
  --keep-single \
  --remove-black
```

参数：
| 参数 | 含义 | 默认 |
|---|---|---|
| `--in` | 图幅目录（必填） | — |
| `--out` | 输出目录（必填） | — |
| `--res` | 输出分辨率 米/像素 | 1.0 |
| `--name` | 拼接结果文件名（不含扩展名） | 拼接结果 |
| `--base-lat` / `--base-lon` | 1:100万 图幅西北角（F49=24/108） | 24.0 / 108.0 |
| `--keep-single` | 同时保留各单幅带坐标 tif | 不保留 |
| `--skip-frame` | 跳过图廓检测（图已裁好时） | 不跳过 |
| `--remove-black` | 拼接完自动出「去黑边透明版」（黑边设为 NoData） | 不生成 |
| `--black-threshold` | 去黑边阈值：值 ≤ 该值的像素设为 NoData | 0（纯黑） |

### 方式 B：分步 / 定制

`scripts/topo_frame.py` 是纯检测模块，可单独 import 做单幅检测、预览、调参：
```python
from topo_frame import detect_frame, parse_sheet_no
d = detect_frame("某幅.tif", row=37, col=21)
# d: ang(倾斜角), L/R/T/B(内图廓四边), werr/herr(检测误差)
```

## 四、输出

- `<out>/<name>.tif`：拼接成果，**EPSG:4490（CGCS2000 地理坐标）**，LZW 压缩，内置金字塔，缺幅处透明（dataset mask）
- `<out>/<name>_去黑边.tif`：去黑边透明版（`--remove-black` 时生成），黑边（图幅网格里无图覆盖的空白格）设为 NoData，Pro 里显示为透明
- `<out>/<name>_log.txt`：逐幅日志，含每幅纠偏角和检测误差（**用于挑出异常幅**）
- `<out>/单幅_geo/`：各单幅（`--keep-single` 时）

### 去黑边（黑边透明）

拼出来的是「图幅网格的外接矩形」，而行政县界是不规则形状，所以**矩形的边角（无图覆盖处）是黑色空白格**。用 `--remove-black` 自动把这些黑格设为 NoData：

- 原理：`gdal_translate -a_nodata <阈值>` 把值 ≤ 阈值的像素标为 NoData
- 黑边通常是**纯黑（值=0）**，默认阈值 0 即可；若黑边有深灰残留，用 `--black-threshold 30` 往上调
- 阈值别设太高：地形图内正常内容（如很深的阴影扫成 0）也会被误伤变透明，先 0 试，不够再慢慢加
- 也可在 Pro 里手动做：栅格函数「Set Null」或「复制栅格」工具设 NoData=0

## 五、实战踩坑（务必看，否则会返工）

1. **必须逐幅纠偏**。扫描件普遍倾斜 −0.3°~−0.6°，不纠偏边缘错位约 50 m。方法：方差法（见 `best_angle`），因为图廓线在正确角度下"最水平/最竖直"。
2. **图廓是双线，必须用尺寸约束选「内线」**。直接取"最外侧暗像素"会取到外图廓，比内图廓大一圈（约 130 px）。正确做法：先用经纬度反算内图廓理论像素尺寸（1:1万 ≈ 10132×7268 @400dpi），再在检测到的峰里挑间距最接近该尺寸的一对（`pick_pair`）。
3. **峰值阈值要放低**。内图廓线有时很淡（强度仅 0.4 左右），`find_peaks` 阈值用 `max(0.10, median*1.2)`，否则会漏检、导致高度/宽度偏 100+ px。漏检的特征：`werr/herr` 突然几百，且 `ang=0.00`（说明根本没纠到偏）。
4. **用 EPSG:4490 经纬度，别用 3°带投影**。3°带在带边缘（如 109.3°E 附近）有 0.5° 子午线收敛，逐幅贴入会累积错位；经纬度格网无此问题，且 Pro 会自动实时投影。
5. **接缝色差**：不同批次扫描（如 2003 年 vs 2011 年）底色差可达 16 个灰阶。**不要整幅直方图匹配**（会把横缝拉得更开），正确做法是「接缝两侧 ±160 px 线性补偿台阶」。
6. **arcpy 的 `MosaicToNewRaster` 在这类图上会报 ERROR 000676**（像素类型/波段数不支持），改用 **GDAL 直接按整数像素 `WriteArray` 贴入**最稳。
7. **大图必须流式写入**。整幅 canvas 会占 25 GB 内存直接爆掉；正确做法是逐幅 `transform` 后立刻 `WriteArray` 到磁盘，用完就丢。
8. **mask 波段的坑**：`ds.CreateMaskBand()` 返回的是状态码不是波段对象，要写 mask 必须 `ds.GetRasterBand(1).GetMaskBand()`。
9. **异常幅要复核**：日志里 `werr/herr > 100` 或 `ang≈0` 的幅，多半是检测失败（图太淡、有装订孔、缺图廓），需单独人工看或调 `dark_thr`/`min_frac`。
10. **角度搜索范围必须对称**：`best_angle` 的 `rng` 要覆盖正负（默认 `-1.5~1.5` 已是对称的），别手滑写成只搜负角度，否则正角度倾斜的图（如二值图 +0.54°）会检测失败、`werr` 飙到几百。
11. **二值图（P 模式黑白扫描）**：图廓线粗、暗像素占比高（20%+ vs 正常 4%），但用正确参数能正常检测，无需特殊处理。
12. **大图建金字塔别在 Python 里反复调**：5GB 大图 `BuildOverviews` 易超时被 SIGTERM 中断，产出**全 0 坏金字塔**（主波段正常、overview 全黑）。正确流程：`gdaladdo -clean` 清掉坏金字塔，再用命令行 `gdaladdo -r average <file> 2 4 8 16 32` 后台重建。
13. **损坏源图先探测**：`gdal.Open` 能打开 ≠ 能读全（LZW 损坏会中途报错）。逐块 `ReadAsArray` 探测可读范围；读不出的幅直接留空 + mask 标记，别硬拼（硬拼会卡死/乱码）。
14. **拼完有黑边是正常的**：拼的是图幅网格外接矩形，行政边界外的空白格是黑的。去黑边必须**显式写 mask band**（值≤阈值 → mask=0 无效），不能只靠 `gdal_translate -a_nodata`——后者只写 nodata 元数据，Pro 可能把它误判成 alpha 通道（maskFlags=2 而非 GMF_NODATA=4），导致黑边根本不透明。且要**分块（tile）读写**，整幅 ReadAsArray 会内存爆（8GB 波段 → 25GB 内存）。
15. **`gdal_translate` 重写后金字塔会丢**：去黑边（或任何 gdal_translate 转出的文件）**不会自动带 overview**，必须再用 `gdaladdo -r average <file> 2 4 8 16 32` 重建。否则 Pro 加载大图会显示不全、拖拽空白、加载极慢（症状：局部灰块/空白）。主脚本 `--remove-black` 已自动做「显式 mask + 分块 + 重建金字塔」三步。

## 六、质量基准

- 正常单幅检测误差：**werr/herr ≤ 10 px**（≤ 10 m @1m），对应图上约 0.5 mm
- 扫描分辨率反推：400 dpi 时方里网 1km = **1575.2 px**（`PPM_400DPI`），四幅实测宽度一致到 10132 px
- 输出 1 m 是"图纸本身能表达的细节上限"：1:1万图上最细线 0.1 mm = 地面 1 m，再细只是放大扫描噪声

## 七、目录结构

```
topo-mosaic/
├── SKILL.md                 ← 你在这里
├── scripts/
│   ├── topo_frame.py        ← 图廓检测核心（纯算法，可单幅调试）
│   └── topo_mosaic.py       ← 批量拼接主脚本（命令行，支持 --remove-black 去黑边）
└── references/
    └── 实战案例.md          ← 某县 149 幅实战记录
```
