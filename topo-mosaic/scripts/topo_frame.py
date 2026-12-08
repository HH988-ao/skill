# -*- coding: utf-8 -*-
"""标准分幅地形图 图廓检测核心模块（可复用）

功能：对「文件名即图幅号」的扫描地形图（1:1万 标准分幅，GB/T 13989 老 1:1万 分幅），
自动检测内图廓四边位置与扫描倾斜角，用于后续纠偏 + 裁图廓 + 赋经纬度。

检测思路（踩坑后定型）：
  1. 暗度分数投影：像素 <170 记 1，降采样 4 倍，得到行列暗度剖面
  2. 方差法纠偏：在一系列角度上旋转，取「行暗度方差 + 列暗度方差」最大者，
     即图廓线最接近水平/竖直的角度（扫描普遍倾斜 -0.3°~-0.6°）
  3. find_peaks 找图廓线峰，阈值须放到 min_frac=0.10 / med*1.2，
     否则「内图廓淡线」（强度仅 0.40 左右）会漏检
  4. 按已知尺寸选边：用经纬度反算图廓内理论尺寸（1:1万 = 经差 3.75' x 纬差 2.5'），
     在峰里挑间距最接近该尺寸的一对 —— 这是关键，因为图廓是双线，
     「最外侧暗像素」会取错，必须用尺寸约束挑「内线」

依赖：numpy, PIL(Pillow), scipy
环境：ArcGIS Pro 自带 Python（D:\\Program Files\\ArcGIS\\Pro\\bin\\Python\\envs\\arcgispro-py3\\python.exe）
      或任意带 numpy/PIL/scipy 的 Python 均可（本模块不依赖 arcpy）
"""
import os
import math
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.signal import find_peaks

Image.MAX_IMAGE_PIXELS = None

# CGCS2000 椭球
A = 6378137.0
F = 1 / 298.257222101

# 1:1万 标准分幅常数（GB/T 13989-1992，老分幅）
# 1:100万 图幅：经差 6° x 纬差 4°；F 行 = 纬度 20~24N，经度 108~114E
# 1:1万 分幅：1:100万 纵/横各分 96 幅 → 每幅纬差 2.5'、经差 3.75'
# 行号从北向南编号（1 最北），列号从西向东编号（1 最西）
SCALE_DLAT = 2.5 / 60.0   # 纬差 2'30"
SCALE_DLON = 3.75 / 60.0  # 经差 3'45"

# 400 dpi 扫描的像素/公里（实测，1:1万 图上 1km 方里网 = 1575.2 px）
PPM_400DPI = 1575.2


def geodesic(lon1, lat1, lon2, lat2):
    """Vincenty 反解，返回两点间大地线距离（米）"""
    b = A * (1 - F)
    L = math.radians(lon2 - lon1)
    U1 = math.atan((1 - F) * math.tan(math.radians(lat1)))
    U2 = math.atan((1 - F) * math.tan(math.radians(lat2)))
    sU1, cU1, sU2, cU2 = math.sin(U1), math.cos(U1), math.sin(U2), math.cos(U2)
    lam = L
    for _ in range(200):
        sl, cl = math.sin(lam), math.cos(lam)
        sd = math.sqrt((cU2 * sl) ** 2 + (cU1 * sU2 - sU1 * cU2 * cl) ** 2)
        if sd == 0:
            return 0.0
        cs = sU1 * sU2 + cU1 * cU2 * cl
        sig = math.atan2(sd, cs)
        sa = cU1 * cU2 * sl / sd
        c2a = 1 - sa * sa
        c2sm = cs - 2 * sU1 * sU2 / c2a if c2a != 0 else 0
        C = F / 16 * c2a * (4 + F * (4 - 3 * c2a))
        lp = lam
        lam = L + (1 - C) * F * sa * (sig + C * sd * (c2sm + C * cs * (-1 + 2 * c2sm ** 2)))
        if abs(lam - lp) < 1e-12:
            break
    u2 = c2a * (A * A - b * b) / (b * b)
    Aa = 1 + u2 / 16384 * (4096 + u2 * (-768 + u2 * (320 - 175 * u2)))
    Bb = u2 / 1024 * (256 + u2 * (-128 + u2 * (74 - 47 * u2)))
    ds = Bb * sd * (c2sm + Bb / 4 * (cs * (-1 + 2 * c2sm ** 2)
                                     - Bb / 6 * c2sm * (-3 + 4 * sd ** 2) * (-3 + 4 * c2sm ** 2)))
    return b * Aa * (sig - ds)


def sheet_box(row, col, base_lat=24.0, base_lon=108.0):
    """由 1:1万 图幅行/列号返回 (lonL, latB, lonR, latT)

    row/col：1:100万 图幅内的 1:1万 行列号（1 起）
    base_lat/base_lon：1:100万 图幅的西北角（默认 F 行 = 24N, 108E）
    """
    latT = base_lat - (row - 1) * SCALE_DLAT
    latB = latT - SCALE_DLAT
    lonL = base_lon + (col - 1) * SCALE_DLON
    return lonL, latB, lonL + SCALE_DLON, latT


def parse_sheet_no(fname):
    """从文件名解析图幅号，返回 (百幅代号, 全局行号, 全局列号)，失败返回 None

    支持两种常见命名，行/列号统一换算成「1:100万 图幅内 96x96 网格」的全局行列号：

    1) 新式 10 位图号：`F49G037021`、`（簕竹圩）F49G034021`
       → 第 5~7 位为行号，第 8~10 位为列号（G = 1:1万）

    2) 旧式（GB/T 13989-1992）1:10万 派生号：`F-49-66-20`、`F-49-66-(20)`、`F49-66-20`
       → `F-49` = 1:100万 图幅；`66` = 该百幅内 1:10万 图幅号（1~144，
          自北向南、自西向东，12 行 x 12 列）；`20` = 该 1:10万 图幅内的 1:1万 图号
          （1~64，自北向南、自西向东，8 行 x 8 列）
       → 全局行 = (10万行-1)*8 + 子行，全局列 = (10万列-1)*8 + 子列
    """
    import re
    # 1) 新式 10 位
    m = re.search(r"([A-H])(\d{2})G(\d{3})(\d{3})", fname)
    if m:
        return m.group(1) + m.group(2), int(m.group(3)), int(m.group(4))
    # 2) 旧式 F-49-66-20 / F-49-66-(20)
    m = re.search(r"([A-H])[-_\s]*(\d{2})\s*[-_]\s*(\d{1,3})\s*[-_]\s*\(?\s*(\d{1,2})\s*\)?", fname)
    if not m:
        return None
    band, zone = m.group(1), int(m.group(2))
    s100k, sub = int(m.group(3)), int(m.group(4))
    if not (1 <= s100k <= 144 and 1 <= sub <= 64):
        return None
    r10, c10 = (s100k - 1) // 12 + 1, (s100k - 1) % 12 + 1
    rs, cs = (sub - 1) // 8 + 1, (sub - 1) % 8 + 1
    return "%s%d" % (band, zone), (r10 - 1) * 8 + rs, (c10 - 1) * 8 + cs


def profiles(path, sc=4, dark_thr=170):
    """读图并返回 (PIL图, 宽, 高, 降采样暗度分数阵列 0~1)"""
    im = Image.open(path)
    W, H = im.size
    a = np.array(im.convert("L"))
    mask = (a < dark_thr).astype(np.uint8) * 255
    m = Image.fromarray(mask).resize((W // sc, H // sc), Image.BOX)
    arr = np.array(m, dtype=np.float32) / 255.0
    return im, W, H, arr


def best_angle(arr, rng=(-1.5, 1.5), coarse=0.10, fine=0.02):
    """方差法求最佳纠偏角（度）。返回使图廓线最接近水平/竖直的角度。"""
    best = (-1.0, 0.0)
    for ang in np.arange(rng[0], rng[1] + 1e-9, coarse):
        r = ndimage.rotate(arr, ang, reshape=False, order=1, cval=0)
        v = r.mean(axis=1).var() + r.mean(axis=0).var()
        if v > best[0]:
            best = (v, ang)
    c = best[1]
    for ang in np.arange(c - coarse, c + coarse + 1e-9, fine):
        r = ndimage.rotate(arr, ang, reshape=False, order=1, cval=0)
        v = r.mean(axis=1).var() + r.mean(axis=0).var()
        if v > best[0]:
            best = (v, ang)
    return best[1]


def peaks(prof, sc, min_frac=0.10, mult=1.2):
    """在暗度剖面上找图廓线峰，返回 [(像素坐标, 强度), ...]（已还原到原图坐标）"""
    med = float(np.median(prof))
    h = max(min_frac, med * mult)
    idx, _ = find_peaks(prof, height=h, distance=max(3, int(60 / sc)))
    return [(i * sc, float(prof[i])) for i in idx]


def pick_pair(pks, expect):
    """在峰列表里挑间距最接近 expect(px) 的一对，返回 (误差, 左/上峰, 右/下峰, 间距)"""
    best = None
    for i in range(len(pks)):
        for j in range(i + 1, len(pks)):
            sep = pks[j][0] - pks[i][0]
            err = abs(sep - expect)
            if best is None or err < best[0]:
                best = (err, pks[i], pks[j], sep)
    return best


def best_ppm(pk_c, pk_r, Wm, Hm, ppm=None,
             dpi_list=(150, 200, 250, 300, 350, 400, 500, 600, 800, 1000)):
    """挑「扫描比例 ppm（像素/公里）」：只在整档 dpi 上试，取宽高误差同时最小者

    为什么必须限定整档 dpi：同一批扫描件常混扫 300/600 dpi，若放任 ppm 连续搜索，
    任何一对线都能「凑」到某个 ppm 上使误差≈0（比如挑到方里网线），导致静默错检。
    实测中扫描件都是整档 dpi（300/400/600），限定候选后，只有真正的内图廓
    才能让「宽+高」误差同时收敛，误检概率极低。

    ppm 与 dpi 的换算：1:1万 图上 1 km 地面 = 10 cm 图纸 → ppm = dpi*10/2.54 ≈ dpi*3.937

    返回 (ppm, pw, ph, score)。
    """
    cands = [ppm] if ppm else [d * 10.0 / 2.54 for d in dpi_list]
    best = None
    for p in cands:
        if not pk_c or not pk_r:
            continue
        ew, eh = Wm / 1000.0 * p, Hm / 1000.0 * p
        pw, ph = pick_pair(pk_c, ew), pick_pair(pk_r, eh)
        if pw is None or ph is None:
            continue
        score = pw[0] / ew + ph[0] / eh
        if best is None or score < best[0]:
            best = (score, float(p), pw, ph)
    if best is None:
        raise RuntimeError("图廓线峰不足，无法检测（可试更低的 dark_thr / min_frac）")
    return best[1], best[2], best[3], best[0]


def _strong(pk, rel=0.55, floor=0.28):
    """从峰列表里筛「强峰」（图廓这种贯穿全幅的长实线，剖面强度远高于方里网/等高线）"""
    if not pk:
        return []
    mx = max(s for _, s in pk)
    thr = max(floor, rel * mx)
    return [q for q in pk if q[1] >= thr]


def _next_inward(pk, pos, step):
    """峰列表中从 pos 往画面内侧（step=+1 向右/下，-1 向左/上）最近的峰，返回 (坐标, 间距) 或 None"""
    cand = [q for q in pk if (q[0] - pos) * step > 0]
    if not cand:
        return None
    q = min(cand, key=lambda z: abs(z[0] - pos))
    return q[0], abs(q[0] - pos)


def _detect_structural(pk_c, pk_r, W, H, aspect0, aspect_tol=0.04, kedge=5):
    """结构法：外图廓（粗实线，最外侧长线）+ 四边等距内缩 → 内图廓

    为什么用这个而不是「按理论像素尺寸配间距」：实际扫描件 dpi 不固定（同批混扫
    300/600 dpi），而方里网、格网线都是平行长线，任何「尺寸配间距」都能被某些
    平行线凑出来（实测 300 dpi 图上会稳定选中 150~350 dpi 的假框）。
    但「外图廓 + 等距内缩一圈」这个结构是印刷标准、与 dpi 无关：

      1. 外图廓 = 画面内最外侧的长线（左右上下各取边缘 5 个峰做候选）；
         不按强度硬筛——噪声大的扫描件里外框强度可能低于方里网。
      2. 内图廓 = 外图廓内缩 d，d 由左侧/上侧实测（四边等距，实测 8.1 mm）。
      3. 用「外框宽高比 ≈ 图幅理论宽高比 1.391」+「左缩量 ≈ 上缩量」+「缩量 ≈ 1.3% 幅宽」
         三个与 dpi 无关的约束筛掉装订线、图例框、图名框等假框；
      4. 通过筛选的候选里取**面积最大**者（真外图廓一定比内部假框大）。
    """
    if len(pk_c) < 2 or len(pk_r) < 2:
        return None
    best = None
    for L in pk_c[:kedge]:
        for R in pk_c[-kedge:]:
            if R[0] <= L[0]:
                continue
            wp = R[0] - L[0]
            if wp < 0.55 * W:
                continue
            for T in pk_r[:kedge]:
                for B in pk_r[-kedge:]:
                    if B[0] <= T[0]:
                        continue
                    hp = B[0] - T[0]
                    if hp < 0.55 * H:
                        continue
                    e_asp = abs((wp / hp) / aspect0 - 1.0)
                    if e_asp > aspect_tol:
                        continue
                    nl = _next_inward(pk_c, L[0], +1)
                    nt = _next_inward(pk_r, T[0], +1)
                    if not nl or not nt:
                        continue
                    dl, dt = nl[1], nt[1]
                    # 内缩量先验：约 1.3% 幅宽（8 mm 图廓间注记带），带量测噪声
                    if not (0.004 < dl / wp < 0.030) or not (0.004 < dt / hp < 0.030):
                        continue
                    e_gap = abs(dl - dt) / ((dl + dt) * 0.5)
                    if e_gap > 0.35:
                        continue
                    # 主排序：面积最大；次排序：宽高比更准
                    score = (-wp * hp, e_asp + e_gap)
                    if best is None or score < best[0]:
                        best = (score, e_asp, e_gap, L, R, T, B, dl, dt)
    if best is None:
        return None
    score, e_asp, e_gap, L, R, T, B, dl, dt = best
    d = (dl + dt) / 2.0
    return dict(L=L[0] + d, R=R[0] - d, T=T[0] + d, B=B[0] - d,
                Lo=L[0], Ro=R[0], To=T[0], Bo=B[0],
                inset=d, dl=dl, dt=dt, e_asp=e_asp, e_gap=e_gap,
                score=e_asp + e_gap)


def detect_frame(path, row, col, sc=4, base_lat=24.0, base_lon=108.0, ppm=None,
                 method="auto"):
    """核心：检测一幅图的内图廓四边 + 纠偏角。

    method：auto（默认，结构法优先、失败退回尺寸法）/ structural / size
    ppm：仅尺寸法用。默认 None = 自动在整档 dpi（150~1000）里选。

    返回 dict：im, W, H, ang, L, R, T, B, werr, herr, dpi, method
      ang  扫描倾斜角（度），用于后续反向旋转
      L/R  内图廓左右边（原图 x 像素）
      T/B  内图廓上下边（原图 y 像素）
      werr/herr  结构残差（左/上内缩量之差，像素；尺寸法时为与理论尺寸的像素差）
      dpi  实测扫描 dpi（由内图廓像素宽高反算），dpi 异常可作复核线索
    """
    lonL, latB, lonR, latT = sheet_box(row, col, base_lat, base_lon)
    mlat = (latT + latB) / 2
    Wm = geodesic(lonL, mlat, lonR, mlat)
    Hm = geodesic((lonL + lonR) / 2, latB, (lonL + lonR) / 2, latT)
    aspect0 = Wm / Hm

    im, W, H, arr = profiles(path, sc)
    ang = best_angle(arr)
    r = ndimage.rotate(arr, ang, reshape=False, order=1, cval=0)
    pk_r = peaks(r.mean(axis=1), sc)
    pk_c = peaks(r.mean(axis=0), sc)

    out = None
    if method in ("auto", "structural"):
        out = _detect_structural(pk_c, pk_r, W, H, aspect0)
        if out:
            out["method"] = "structural"
    if out is None:
        if method == "structural":
            raise RuntimeError("结构法检测失败（找不到外图廓/内图廓双重结构）")
        ppm_used, pw, ph, score = best_ppm(pk_c, pk_r, Wm, Hm, ppm=ppm)
        out = dict(L=pw[1][0], R=pw[2][0], T=ph[1][0], B=ph[2][0],
                   Lo=pw[1][0], Ro=pw[2][0], To=ph[1][0], Bo=ph[2][0],
                   inset=0.0, e_asp=0.0, e_gap=0.0, score=score,
                   werr=float(pw[0]), herr=float(ph[0]), method="size")

    wp, hp = out["R"] - out["L"], out["B"] - out["T"]
    out.update(dict(im=im, W=W, H=H, ang=ang, Wm=Wm, Hm=Hm,
                    dpi=(wp / (Wm / 100.0 / 2.54) + hp / (Hm / 100.0 / 2.54)) / 2.0))
    if out["method"] == "structural":
        # 结构法没有「尺寸误差」概念，用左/上内缩量之差作结构残差（≈几像素内算正常）
        out["werr"] = out["herr"] = float(abs(out["dl"] - out["dt"]))
    return out
