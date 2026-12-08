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
# 说明：不要手写 WKT——手写极易漏括号/放错层级（GEOGCS/DATUM/PRIMEM/UNIT 嵌套），
# gdal 会报 "missing ]"。优先用 osr 生成，取不到再用字面量兜底。
try:
    _srs = osr.SpatialReference()
    _srs.ImportFromEPSG(4490)
    PRJ_WKT = _srs.ExportToWkt()
except Exception:
    PRJ_WKT = ('GEOGCS["China Geodetic Coordinate System 2000",'
               'DATUM["China_2000",'
               'SPHEROID["CGCS2000",6378137,298.257222101,AUTHORITY["EPSG","1024"]],'
               'AUTHORITY["EPSG","1043"]],'
               'PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],'
               'UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],'
               'AUTHORITY["EPSG","4490"]]')


def detect(path, row, col, base_lat, base_lon):
    """对一幅图做图廓检测（复用 topo_frame.detect_frame）"""
    from topo_frame import detect_frame
    return detect_frame(path, row, col, base_lat=base_lat, base_lon=base_lon)


def build_overviews_internal(path, log):
    """给成果 tif 建「内部」金字塔（单文件交付，不产生外挂 .ovr）

    踩坑记录：
      1. 直接调 ds.BuildOverviews(...) 时 GDAL 只写外挂 .ovr（tif 单独拷走金字塔就丢，
         ArcGIS 里拖拽变慢/显示空白）。
      2. BuildOverviews 的进度回调是 callback 关键字，写成 options= 会报
         "Argument must be dictionary or sequence of strings"。
      3. 本机 gdaladdo.exe 命令行不可用（exit 127）。
    可靠做法：先 BuildOverviews 生成外挂 .ovr，再用 gdal.Translate +
    COPY_SRC_OVERVIEWS=YES 重写一份——这样金字塔被内嵌进 tif 的 IFD。
    """
    try:
        gdal.SetConfigOption("COMPRESS_OVERVIEW", "LZW")
        gdal.SetConfigOption("GDAL_NUM_THREADS", "ALL_CPUS")
        ds = gdal.Open(path, gdal.GA_Update)
        ds.BuildOverviews("AVERAGE", [2, 4, 8, 16, 32], callback=gdal.TermProgress_nocb)
        ds = None

        tmp = path + ".ovrtmp.tif"
        if os.path.exists(tmp):
            os.remove(tmp)
        co = ["COMPRESS=LZW", "PREDICTOR=2", "TILED=YES", "BLOCKXSIZE=512",
              "BLOCKYSIZE=512", "BIGTIFF=YES", "COPY_SRC_OVERVIEWS=YES",
              "NUM_THREADS=ALL_CPUS"]
        src_n = gdal.Open(path).RasterCount
        if src_n >= 4:
            co += ["PHOTOMETRIC=RGB", "ALPHA=YES"]
        gdal.Translate(tmp, path, options=gdal.TranslateOptions(format="GTiff",
                                                               creationOptions=co))
        chk = gdal.Open(tmp)
        n = chk.GetRasterBand(1).GetOverviewCount()
        chk = None
        if n > 0:
            os.replace(tmp, path)
            ovr = path + ".ovr"
            if os.path.exists(ovr):
                os.remove(ovr)
            log("   内部金字塔 %d 级（已内嵌，无外挂 .ovr）" % n)
        else:
            os.remove(tmp)
            log("   !! 内部金字塔为空，保留外挂 .ovr")
    except Exception as e:
        log("   !! 建金字塔失败：%s（成果本身可用，Pro 打开时会自建金字塔）" % e)


def _find_gdaladdo():
    """找 gdaladdo.exe：PATH → 当前 Python 环境的 Library/bin → ArcGIS Pro 默认路径"""
    import shutil
    p = shutil.which("gdaladdo")
    if p:
        return p
    for c in (os.path.join(sys.prefix, "Library", "bin", "gdaladdo.exe"),
              r"D:\Program Files\ArcGIS\Pro\bin\Python\envs\arcgispro-py3\Library\bin\gdaladdo.exe",
              r"C:\Program Files\ArcGIS\Pro\bin\Python\envs\arcgispro-py3\Library\bin\gdaladdo.exe"):
        if os.path.exists(c):
            return c
    return None


def rebuild_overviews(path, log):
    """用 gdaladdo 命令行重建金字塔（Python 里 BuildOverviews 在大图上易超时/被中断）"""
    import subprocess
    addo = _find_gdaladdo()
    if not addo:
        log("   !! 找不到 gdaladdo，跳过金字塔重建（Pro 里可能加载缓慢）")
        return False
    r = subprocess.run([addo, "-r", "average",
                        "--config", "COMPRESS_OVERVIEW", "LZW",
                        "--config", "BIGTIFF_OVERVIEW", "YES",
                        "--config", "GDAL_NUM_THREADS", "ALL_CPUS",
                        path, "2", "4", "8", "16", "32"],
                       capture_output=True, text=True)
    if r.returncode == 0:
        log("金字塔重建完成（gdaladdo）")
        return True
    log("   !! 金字塔重建失败: %s" % (r.stderr[-300:] if r.stderr else "unknown"))
    return False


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
            sheets.append((r[1], r[2], f, r[0]))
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
    # 用「RGB + Alpha 第4波段」而不是 per-dataset mask：
    #   带内部 mask 的 GTiff 无法建内部金字塔（GDAL 只能退化成外挂 .ovr，且 mask 无金字塔），
    #   而 alpha 是普通波段，金字塔可以内部建，Pro/QGIS 都直接认透明。
    out_path = os.path.join(out, args.name + ".tif")
    drv = gdal.GetDriverByName("GTiff")
    ds = drv.Create(out_path, TW, TH, 4, gdal.GDT_Byte,
                    options=["COMPRESS=LZW", "PREDICTOR=2", "TILED=YES",
                             "BLOCKXSIZE=512", "BLOCKYSIZE=512",
                             "BIGTIFF=YES", "PHOTOMETRIC=RGB", "ALPHA=YES",
                             "NUM_THREADS=ALL_CPUS"])
    ds.SetGeoTransform([lonL_all, DLON, 0, latT_all, 0, -DLAT])
    ds.SetProjection(PRJ_WKT)
    ds.GetRasterBand(4).SetColorInterpretation(gdal.GCI_AlphaBand)
    ab = ds.GetRasterBand(4)

    single_dir = os.path.join(out, "单幅_geo")
    if args.keep_single:
        os.makedirs(single_dir, exist_ok=True)

    ok = fail = 0
    t0 = time.time()
    for i, (row, col, path, sid) in enumerate(sheets, 1):
        try:
            if args.skip_frame:
                # 假设图已裁到内图廓，直接用整图
                im = Image.open(path).convert("RGB")
                W, H = im.size
                ang = 0.0
                L, R, T, B = 0, W, 0, H
                werr = herr = 0.0
                dpi = inset = 0.0
                mth = "skip"
            else:
                d = detect(path, row, col, args.base_lat, args.base_lon)
                im, W, H, ang = d["im"], d["W"], d["H"], d["ang"]
                L, R, T, B = d["L"], d["R"], d["T"], d["B"]
                werr, herr = d["werr"], d["herr"]
                dpi, inset, mth = d["dpi"], d["inset"], d["method"]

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
            ab.WriteArray(np.full((KY, KX), 255, np.uint8), xo, yo)

            if args.keep_single:
                nm = os.path.splitext(os.path.basename(path))[0] + ".tif"
                sp = os.path.join(single_dir, nm)
                sds = drv.Create(sp, KX, KY, 3, gdal.GDT_Byte,
                                 options=["COMPRESS=LZW", "TILED=YES", "PHOTOMETRIC=RGB"])
                sds.SetGeoTransform([lonL, dlon, 0, latT, 0, -dlat])
                sds.SetProjection(PRJ_WKT)
                for b in range(3):
                    sds.GetRasterBand(b + 1).WriteArray(a[:, :, b])
                sds.FlushCache(); sds = None

            ok += 1
            log("%3d/%d  R%03dC%03d  ang%+.2f  werr%4.0f herr%4.0f  off(%d,%d)  "
                "dpi%.0f inset%.0f %s" %
                (i, len(sheets), row, col, ang, werr, herr, xo, yo, dpi, inset, mth))
        except Exception as e:
            fail += 1
            log("!! %3d/%d R%03dC%03d 失败: %s" % (i, len(sheets), row, col, e))
        if i % 10 == 0:
            el = time.time() - t0
            log("   ...已用 %.0f 分，预计还需 %.0f 分" %
                (el / 60, el / i * (len(sheets) - i) / 60))

    ds.FlushCache()
    ds = None
    log("写入完成 ok=%d fail=%d，建金字塔…" % (ok, fail))
    build_overviews_internal(out_path, log)
    log("完成 %.1f MB，用时 %.1f 分" % (os.path.getsize(out_path) / 1048576.0, (time.time() - t0) / 60))

    # 可选：去黑边出透明版（把 <= black_threshold 的像素设为透明）
    if args.remove_black:
        thr = args.black_threshold
        out_nodata = os.path.join(out, args.name + "_去黑边.tif")
        log("去黑边：值<=%d 设为透明，输出 %s" % (thr, os.path.basename(out_nodata)))
        try:
            # 关键：只写 nodata 元数据不够（Pro 可能当成 alpha 通道忽略），
            # 也要避免 4 波段 alpha 的坑——这里直接复制成 4 波段 RGBA，alpha 由黑色判定。
            # 分块处理，避免整幅 ReadAsArray 内存爆。
            sds = gdal.Open(out_path)
            W, H = sds.RasterXSize, sds.RasterYSize
            dds = drv.Create(out_nodata, W, H, 4, gdal.GDT_Byte,
                             options=["COMPRESS=LZW", "TILED=YES", "BIGTIFF=YES",
                                      "PHOTOMETRIC=RGB", "ALPHA=YES", "NUM_THREADS=ALL_CPUS"])
            dds.SetGeoTransform(sds.GetGeoTransform())
            dds.SetProjection(sds.GetProjection())
            dds.GetRasterBand(4).SetColorInterpretation(gdal.GCI_AlphaBand)
            for b in range(1, 4):
                dds.GetRasterBand(b).SetNoDataValue(0)
            BS = 4096
            for y in range(0, H, BS):
                for x in range(0, W, BS):
                    w = min(BS, W - x); h = min(BS, H - y)
                    r0 = sds.GetRasterBand(1).ReadAsArray(x, y, w, h)
                    a0 = sds.GetRasterBand(4).ReadAsArray(x, y, w, h) \
                        if sds.RasterCount >= 4 else np.full((h, w), 255, np.uint8)
                    m = np.where((r0 <= thr) | (a0 == 0), 0, 255).astype(np.uint8)
                    dds.GetRasterBand(4).WriteArray(m, x, y)
                    for b in range(1, 4):
                        a = sds.GetRasterBand(b).ReadAsArray(x, y, w, h)
                        dds.GetRasterBand(b).WriteArray(a, x, y)
                    del r0, a0, m, a
            dds.FlushCache(); dds = None; sds = None
            log("去黑边完成 %.1f MB，重建金字塔…" % (os.path.getsize(out_nodata) / 1048576.0))
            rebuild_overviews(out_nodata, log)
        except Exception as e:
            log("   !! 去黑边失败: %s" % e)


if __name__ == "__main__":
    main()
