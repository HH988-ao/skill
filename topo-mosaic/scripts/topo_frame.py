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
    """从文件名解析图幅号，返回 (百幅代号, 行号, 列号)，失败返回 None

    支持形如 F49G037021 / (簕竹圩)F49G034021 的文件名。
    行号 = 第 5~7 位，列号 = 第 8~10 位。
    """
    import re
    m = re.search(r"([A-H])(\d{2})G(\d{3})(\d{3})", fname)
    if not m:
        return None
    return m.group(1) + m.group(2), int(m.group(3)), int(m.group(4))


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


def detect_frame(path, row, col, sc=4, base_lat=24.0, base_lon=108.0, ppm=PPM_400DPI):
    """核心：检测一幅图的内图廓四边 + 纠偏角。

    返回 dict：im, W, H, ang, L, R, T, B, werr, herr
      ang  扫描倾斜角（度），用于后续反向旋转
      L/R  内图廓左右边（原图 x 像素）
      T/B  内图廓上下边（原图 y 像素）
      werr/herr  检测宽/高与理论值的像素误差（越大越可疑，>100 建议人工复核）
    """
    lonL, latB, lonR, latT = sheet_box(row, col, base_lat, base_lon)
    mlat = (latT + latB) / 2
    Wm = geodesic(lonL, mlat, lonR, mlat)
    Hm = geodesic((lonL + lonR) / 2, latB, (lonL + lonR) / 2, latT)

    im, W, H, arr = profiles(path, sc)
    ang = best_angle(arr)
    r = ndimage.rotate(arr, ang, reshape=False, order=1, cval=0)
    pk_r = peaks(r.mean(axis=1), sc)
    pk_c = peaks(r.mean(axis=0), sc)

    pw = pick_pair(pk_c, Wm / 1000.0 * ppm)
    ph = pick_pair(pk_r, Hm / 1000.0 * ppm)

    return dict(im=im, W=W, H=H, ang=ang,
                L=pw[1][0], R=pw[2][0], T=ph[1][0], B=ph[2][0],
                werr=float(pw[0]), herr=float(ph[0]),
                Wm=Wm, Hm=Hm)
