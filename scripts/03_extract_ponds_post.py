"""
后处理：GEE 水体分类 tif → 养殖塘矢量 GeoJSON
==============================================
纯 Python 依赖：numpy, scipy, tifffile, scikit-image
输出 GeoJSON 可直接拖入 GeoScene Pro
"""

import numpy as np
import scipy.ndimage as ndi
import tifffile
import json
import os
import sys
import math

# ============================================================
# 配置
# ============================================================
MIN_AREA_HA     = 0.05
MAX_AREA_HA     = 10.0
MIN_COMPACTNESS = 0.6

REGIONS = [
    {"name": "digang",    "tif": "data/raw/pond_mask_digang.tif",    "out": "data/processed/ponds_digang.geojson"},
    {"name": "linghu",    "tif": "data/raw/pond_mask_linghu.tif",    "out": "data/processed/ponds_linghu.geojson"},
    {"name": "shanxiahu", "tif": "data/raw/pond_mask_shanxiahu.tif", "out": "data/processed/ponds_shanxiahu.geojson"},
]


def process_region(tif_path, out_path, name):
    """处理单个研究区：tif → 过滤后 GeoJSON"""

    out_dir = os.path.dirname(out_path)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    if not os.path.exists(tif_path):
        print(f"  ⚠ 跳过：文件不存在 {tif_path}")
        return None

    # ── 1. 读取 tif ──
    print(f"  [1/5] 读取: {tif_path}")
    img = tifffile.imread(tif_path)
    print(f"    形状: {img.shape}, 唯一值: {np.unique(img)[:10]}")

    if img.max() > 1:
        img = (img > 0).astype(np.uint8)

    # ── geotransform ──
    try:
        with tifffile.TiffFile(tif_path) as tf:
            page = tf.pages[0]
            tiepoint = page.tags.get('ModelTiepointTag')
            scale    = page.tags.get('ModelPixelScaleTag')
            if tiepoint and scale:
                x0 = tiepoint.value[3]
                y0 = tiepoint.value[4]
                dx = scale.value[0]
                dy = -abs(scale.value[1])
                pixel_area_ha = abs(dx * dy) * 111320 * 111320 * math.cos(math.radians(y0)) / 10000
            else:
                raise ValueError("缺少 geotag")
    except Exception:
        x0, y0 = 0, 0
        dx, dy = 0.0001, -0.0001
        pixel_area_ha = 0.01

    water_pixels = int((img == 1).sum())
    total_pixels = img.size
    print(f"    养殖塘像元: {water_pixels:,} / {total_pixels:,} ({100*water_pixels/total_pixels:.1f}%)")

    if water_pixels == 0:
        print(f"  ⚠ 无养殖塘像元，跳过")
        return None

    # ── 2. 连通分量 ──
    print(f"  [2/5] 连通分量标记...")
    labels, n_labels = ndi.label(img == 1, structure=np.ones((3, 3), dtype=bool))
    print(f"    连通分量数: {n_labels:,}")

    # ── 3. 逐分量计算属性 ──
    print(f"  [3/5] 计算面积/紧密度/轮廓...")
    from skimage.measure import perimeter as sk_perimeter
    from skimage.measure import find_contours, approximate_polygon

    features_list = []

    for i in range(1, n_labels + 1):
        mask = (labels == i)
        area_px = np.sum(mask)
        area_ha = area_px * pixel_area_ha
        if area_ha < MIN_AREA_HA or area_ha > MAX_AREA_HA:
            continue

        p = sk_perimeter(mask)
        if p < 4:
            continue
        compactness = (4 * math.pi * area_px) / (p * p)
        if compactness < MIN_COMPACTNESS:
            continue

        contours = find_contours(mask.astype(float), 0.5)
        if not contours:
            continue

        longest = max(contours, key=len)
        simplified = approximate_polygon(longest, tolerance=1.0)

        coords_geo = []
        for pt in simplified:
            lon = x0 + pt[1] * dx
            lat = y0 + pt[0] * dy
            coords_geo.append([round(lon, 8), round(lat, 8)])

        if len(coords_geo) < 4:
            continue

        features_list.append({
            'id': f"{name}_{len(features_list)+1:04d}",
            'area_ha': round(area_ha, 4),
            'compactness': round(compactness, 4),
            'coords': coords_geo
        })

        if (len(features_list) % 200) == 0:
            print(f"    已处理 {i}/{n_labels}，保留 {len(features_list)}")

    print(f"    过滤后保留: {len(features_list)} 个多边形")

    if len(features_list) == 0:
        print(f"  ⚠ 无多边形通过过滤")
        return None

    # ── 4. 构建 GeoJSON ──
    print(f"  [4/5] 构建 GeoJSON...")
    features_geojson = []
    for f in features_list:
        ring = f['coords'][:]
        if ring[0] != ring[-1]:
            ring.append(ring[0])
        features_geojson.append({
            "type": "Feature",
            "properties": {"id": f['id'], "area_ha": f['area_ha'], "compactness": f['compactness']},
            "geometry": {"type": "Polygon", "coordinates": [ring]}
        })

    geojson = {
        "type": "FeatureCollection",
        "crs": {"type": "name", "properties": {"name": "urn:ogc:def:crs:OGC:1.3:CRS84"}},
        "features": features_geojson
    }

    # ── 5. 写出 ──
    print(f"  [5/5] 写出: {out_path}")
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(geojson, f, ensure_ascii=False)

    file_size = os.path.getsize(out_path) / 1024
    areas = [f['area_ha'] for f in features_list]
    compacts = [f['compactness'] for f in features_list]

    print(f"    文件: {file_size:.1f} KB")
    print(f"    养殖塘数: {len(features_list):,}  总面积: {sum(areas):.1f} ha")
    print(f"    平均面积: {np.mean(areas):.1f} ha  平均紧密度: {np.mean(compacts):.3f}")

    return out_path


# ============================================================
# 批处理
# ============================================================
if __name__ == "__main__":
    print("=" * 60)
    print("养殖塘提取后处理 —— 三个研究区")
    print("=" * 60)

    for region in REGIONS:
        print(f"\n── {region['name']} ──")
        process_region(region["tif"], region["out"], region["name"])

    print(f"\n{'='*60}")
    print("全部完成。GeoJSON 文件可直接拖入 GeoScene Pro。")
    print(f"{'='*60}")
