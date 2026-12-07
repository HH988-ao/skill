# -*- coding: utf-8 -*-
"""标准分幅地形图 批量纠偏+裁图廓+赋经纬度+拼接（可复用主脚本）

用法（在 ArcGIS Pro 自带 Python 下运行）：
    python topo_mosaic.py --in <图幅目录> --out <输出目录> \
        [--res 1.0] [--name 拼接结果] [--base-lat 24.0] [--base-lon 108.0] \
        [--grid 6437,4608] [--sheet-px 6430,4607] [--keep-single] [--skip-frame]

参数说明：
  --in         输入目录，内含文件名即图幅号的 tif（如 F49G037021.tif）
  --out        输出目录
  --res        输出分辨率（米/像素），默认 1.0
  --name       拼接结果文件名（不含扩展名），默认「拼接结果」
  --base-lat    1:100万 图幅西北角纬度，默认 24.0（F 行）
  --base-lon    1:100万 图幅西北角经度，默认 108.0（49 列）
  --grid       单幅输出像素 (宽,高)，留空则按 res 自动算
  --sheet-px   单幅裁图廓后像素 (宽,高)，留空则按 res 自动算
  --keep-single  同时保留各单幅（带坐标的 tif）
  --skip-frame 跳过图廓检测，假设图已裁好（调试用）

输出：
  <out>/<name>.tif         拼接成果（EPSG:4490 CGCS2000 经纬度，LZW 压缩，含金字塔）
  <out>/<name>_log.txt     逐幅处理日志（含检测误差，便于人工复核异常幅）
  <out>/单幅_geo/          各单幅（若 --keep-single）

说明：
  1. 只拼「实际存在的图幅」，网格中缺幅处自动留空（透明 mask）
  2. 空区透明：用 dataset mask band 标记，ArcGIS Pro 中缺幅处显示为无数据
  3. 依赖 scripts/topo_frame.py（同目录），需 numpy/PIL/scipy + GDAL
"""
import os
import sys
import glob
import math
import time
import argparse
import traceback

import numpy as np
from PIL import Image
from osgeo import gdal, osr
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from topo_frame import (sheet_box, parse_sheet_no, profiles, best_angle,
                        peaks, pick_pair, PPM_400DPI)

gdal.UseExceptions()
Image.MAX_IMAGE_PIXELS = None

# CGCS2000 地理坐标 WKT（EPSG:4490）
PRJ_WKT = ('GEOGCS["China Geodetic Coordinate System 2000",DATUM["China_2000",'
           'SPHEROID["CGCS2000",6378137,298.257222101],PRIMEM["Greenwich",0],'
           'UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],'
           'AUTHORITY["EPSG","4490"]]')


def detect(path, row, col, base_lat, base_lon):
    """对一幅图做图廓检测（复用 topo_frame.detect_frame）"""
    from topo_frame import detect_frame
    return detect_frame(path, row, col, base_lat=base_lat, base_lon=base_lon)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="src", required=True)
    ap.add_argument("--out", dest="out", required=True)
    ap.add_argument("--res", type=float, default=1.0)
    ap.add_argument("--name", default="拼接结果")
    ap.add_argument("--base-lat", type=float, default=24.0)
    ap.add_argument("--base-lon", type=float, default=108.0)
    ap.add_argument("--grid", default="")
    ap.add_argument("--sheet-px", default="")
    ap.add_argument("--keep-single", action="store_true")
    ap.add_argument("--skip-frame", action="store_true")
    ap.add_argument("--remove-black", action="store_true",
                    help="拼接完成后自动生成去黑边透明版（把纯黑像素设为 NoData）")
    ap.add_argument("--black-threshold", type=int, default=0,
                    help="去黑边阈值：值 <= 该值的像素设为 NoData（默认 0，纯黑）")
    args = ap.parse_args()

    src = args.src
    out = args.out
    os.makedirs(out, exist_ok=True)
    logf = os.path.join(out, args.name + "_log.txt")

    def log(msg):
        line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
        print(line, flush=True)
        with open(logf, "a", encoding="utf-8") as f:
            f.write(line + "\n")

    # 收集图幅
    files = sorted(set(glob.glob(os.path.join(src, "*.tif")) +
                       glob.glob(os.path.join(src, "*.TIF")) +
                       glob.glob(os.path.join(src, "*.jpg"))))
    sheets = []
    for f in files:
        r = parse_sheet_no(os.path.basename(f))
        if r:
            sheets.append((r[1], r[2], f))
    if not sheets:
        log("!! 未找到任何可解析图幅号的文件，退出")
        return
    sheets.sort()

    rows = [s[0] for s in sheets]
    cols = [s[1] for s in sheets]
    rmin, rmax, cmin, cmax = min(rows), max(rows), min(cols), max(cols)
    nrows, ncols = rmax - rmin + 1, cmax - cmin + 1
    log("共 %d 幅，行列 %d~%d x %d~%d（%d x %d 网格）" %
        (len(sheets), rmin, rmax, cmin, cmax, nrows, ncols))

    # 经纬度网格边界（含最外一行一列）
    lonL_all = 108.0 + (cmin - 1) * 3.75 / 60.0 + args.base_lon - 108.0
    lonR_all = 108.0 + cmax * 3.75 / 60.0 + args.base_lon - 108.0
    latT_all = args.base_lat - (rmin - 1) * 2.5 / 60.0
    latB_all = args.base_lat - rmax * 2.5 / 60.0

    # 单幅像素
    c_lat = (latT_all + latB_all) / 2
    dlat = args.res / 110574.0
    dlon = args.res / (111320.0 * math.cos(math.radians(c_lat)))
    if args.sheet_px:
        SX, SY = [int(x) for x in args.sheet_px.split(",")]
    else:
        SX = int(round(3.75 / 60.0 / dlon))
        SY = int(round(2.5 / 60.0 / dlat))
    # 输出网格像素（每幅一个格）
    KX, KY = SX, SY
    TW, TH = KX * ncols, KY * nrows
    DLON = (lonR_all - lonL_all) / TW
    DLAT = (latT_all - latB_all) / TH
    log("单幅 %d x %d px，输出 %d x %d px = %.2f Gpx，像素 %.3f m" %
        (KX, KY, TW, TH, TW * TH / 1e9, dlon * 111320 * math.cos(math.radians(c_lat))))

    # 创建输出
    out_path = os.path.join(out, args.name + ".tif")
    drv = gdal.GetDriverByName("GTiff")
    ds = drv.Create(out_path, TW, TH, 3, gdal.GDT_Byte,
                    options=["COMPRESS=LZW", "PREDICTOR=2", "TILED=YES",
                             "BLOCKXSIZE=512", "BLOCKYSIZE=512",
                             "BIGTIFF=YES", "PHOTOMETRIC=RGB", "NUM_THREADS=ALL_CPUS"])
    ds.SetGeoTransform([lonL_all, DLON, 0, latT_all, 0, -DLAT])
    ds.SetProjection(PRJ_WKT)
    ds.CreateMaskBand(gdal.GMF_PER_DATASET)
    mb = ds.GetRasterBand(1).GetMaskBand()

    single_dir = os.path.join(out, "单幅_geo")
    if args.keep_single:
        os.makedirs(single_dir, exist_ok=True)

    ok = fail = 0
    t0 = time.time()
    for i, (row, col, path) in enumerate(sheets, 1):
        try:
            if args.skip_frame:
                # 假设图已裁到内图廓，直接用整图
                im = Image.open(path).convert("RGB")
                W, H = im.size
                ang = 0.0
                L, R, T, B = 0, W, 0, H
                werr = herr = 0.0
            else:
                d = detect(path, row, col, args.base_lat, args.base_lon)
                im, W, H, ang = d["im"], d["W"], d["H"], d["ang"]
                L, R, T, B = d["L"], d["R"], d["T"], d["B"]
                werr, herr = d["werr"], d["herr"]

            lonL, latB, lonR, latT = sheet_box(row, col, args.base_lat, args.base_lon)
            cx, cy = W / 2.0, H / 2.0
            th = math.radians(-ang)
            ca, sa = math.cos(th), math.sin(th)

            def orig(px, py):
                dx, dy = px - cx, py - cy
                return (cx + dx * ca - dy * sa, cy + dx * sa + dy * ca)

            quad = orig(L, T) + orig(L, B) + orig(R, B) + orig(R, T)
            out = im.convert("RGB").transform((KX, KY), Image.QUAD, quad, resample=Image.BICUBIC)
            a = np.array(out)

            xo = int(round((lonL - lonL_all) / DLON))
            yo = int(round((latT_all - latT) / DLAT))
            for b in range(3):
                ds.GetRasterBand(b + 1).WriteArray(a[:, :, b], xo, yo)
            mb.WriteArray(np.full((KY, KX), 255, np.uint8), xo, yo)

            if args.keep_single:
                nm = "%s%03d_%d%03d.tif" % ("F49G" if False else "F49G", row, col)
                sp = os.path.join(single_dir, nm)
                sds = drv.Create(sp, KX, KY, 3, gdal.GDT_Byte,
                                 options=["COMPRESS=LZW", "TILED=YES", "PHOTOMETRIC=RGB"])
                sds.SetGeoTransform([lonL, dlon, 0, latT, 0, -dlat])
                sds.SetProjection(PRJ_WKT)
                for b in range(3):
                    sds.GetRasterBand(b + 1).WriteArray(a[:, :, b])
                sds.FlushCache(); sds = None

            ok += 1
            log("%3d/%d  R%03dC%03d  ang%+.2f  werr%4.0f herr%4.0f  off(%d,%d)" %
                (i, len(sheets), row, col, ang, werr, herr, xo, yo))
        except Exception as e:
            fail += 1
            log("!! %3d/%d R%03dC%03d 失败: %s" % (i, len(sheets), row, col, e))
        if i % 10 == 0:
            el = time.time() - t0
            log("   ...已用 %.0f 分，预计还需 %.0f 分" %
                (el / 60, el / i * (len(sheets) - i) / 60))

    ds.FlushCache()
    log("写入完成 ok=%d fail=%d，建金字塔…" % (ok, fail))
    try:
        ds.BuildOverviews("AVERAGE", [2, 4, 8, 16, 32], options=gdal.TermProgress_nocb)
    except Exception as e:
        log("   !! BuildOverviews 失败（大图常见），改用 gdaladdo 命令行重建：%s" % e)
    ds = None
    log("完成 %.1f MB，用时 %.1f 分" % (os.path.getsize(out_path) / 1048576.0, (time.time() - t0) / 60))

    # 可选：去黑边出透明版（把 <= black_threshold 的像素设为 NoData + 显式 mask band）
    if args.remove_black:
        thr = args.black_threshold
        out_nodata = os.path.join(out, args.name + "_去黑边.tif")
        log("去黑边：阈值<=%d 设为 NoData，输出 %s" % (thr, os.path.basename(out_nodata)))
        try:
            # 关键：-a_nodata 只写元数据，Pro 可能误判为 alpha 通道导致黑边不透明。
            # 必须显式写 mask band（值<=阈值 -> mask=0 无效），分块处理避免内存爆。
            sds = gdal.Open(out_path)
            W, H = sds.RasterXSize, sds.RasterYSize
            dds = drv.Create(out_nodata, W, H, 3, gdal.GDT_Byte,
                             options=["COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES",
                                      "PHOTOMETRIC=RGB", "NUM_THREADS=ALL_CPUS"])
            dds.SetGeoTransform(sds.GetGeoTransform())
            dds.SetProjection(sds.GetProjection())
            for b in range(1, 4):
                dds.GetRasterBand(b).SetNoDataValue(0)
            dds.CreateMaskBand(gdal.GMF_PER_DATASET)
            mask = dds.GetRasterBand(1).GetMaskBand()
            BS = 4096
            for y in range(0, H, BS):
                for x in range(0, W, BS):
                    w = min(BS, W - x); h = min(BS, H - y)
                    r0 = sds.GetRasterBand(1).ReadAsArray(x, y, w, h)
                    m = np.where(r0 <= thr, 0, 255).astype(np.uint8)
                    mask.WriteArray(m, x, y)
                    for b in range(1, 4):
                        a = sds.GetRasterBand(b).ReadAsArray(x, y, w, h)
                        dds.GetRasterBand(b).WriteArray(a, x, y)
                    del r0, m, a
            dds.FlushCache(); dds = None; sds = None
            log("去黑边完成 %.1f MB，重建金字塔…" % (os.path.getsize(out_nodata) / 1048576.0))
            import subprocess, shutil
            addo = shutil.which("gdaladdo") or \
                   r"D:\Program Files\ArcGIS\Pro\bin\Python\envs\arcgispro-py3\Library\bin\gdaladdo.exe"
            r2 = subprocess.run([addo, "-r", "average",
                                 "--config", "COMPRESS_OVERVIEW", "LZW",
                                 "--config", "BIGTIFF_OVERVIEW", "YES",
                                 "--config", "GDAL_NUM_THREADS", "ALL_CPUS",
                                 out_nodata, "2", "4", "8", "16", "32"],
                                capture_output=True, text=True)
            if r2.returncode == 0:
                log("去黑边文件金字塔完成")
            else:
                log("   !! 金字塔重建失败: %s" % (r2.stderr[-300:] if r2.stderr else "unknown"))
        except Exception as e:
            log("   !! 去黑边失败: %s" % e)


if __name__ == "__main__":
    main()
