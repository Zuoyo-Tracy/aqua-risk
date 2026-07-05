/**
 * GEE 脚本：杭嘉湖平原养殖塘自动提取
 * =====================================
 * 从 Sentinel-2 L2A 影像提取荻港、菱湖、山下湖三个研究区的养殖塘
 * 输出：Google Drive 中的分类 GeoTIFF（1=养殖塘, 0=非养殖塘）
 *
 * 使用方法：
 *   1. 打开 https://code.earthengine.google.com/
 *   2. 粘贴本脚本 → Run
 *   3. 在左侧 Tasks 面板逐个点 Run 导出
 *   4. 从 Google Drive 下载导出的 tif 文件
 */

// ============================================================
// 一、定义三个研究区
// ============================================================

// 荻港（湖州，桑基鱼塘核心区）
var digang = ee.Geometry.Rectangle([120.20, 30.72, 120.30, 30.78]);
// 菱湖（湖州，高密度养殖区）
var linghu = ee.Geometry.Rectangle([120.15, 30.67, 120.25, 30.73]);
// 山下湖（诸暨，珍珠养殖区）
var shanxiahu = ee.Geometry.Rectangle([120.30, 29.77, 120.40, 29.83]);

// 研究区列表
var regions = [
  {name: 'digang',     geom: digang,     label: '荻港'},
  {name: 'linghu',     geom: linghu,     label: '菱湖'},
  {name: 'shanxiahu',  geom: shanxiahu,  label: '山下湖'}
];

// 在研究区概览图上标注三个位置
var regionLabels = ee.FeatureCollection([
  ee.Feature(digang.centroid(),     {name: '荻港'}),
  ee.Feature(linghu.centroid(),     {name: '菱湖'}),
  ee.Feature(shanxiahu.centroid(),  {name: '山下湖'})
]);

// 可视化：在地图上显示三个研究区范围
Map.centerObject(regionLabels, 9);
Map.addLayer(regionLabels, {color: 'red'}, '研究区位置');
regions.forEach(function(r) {
  Map.addLayer(r.geom, {color: '00FF00'}, r.label + ' 边界', false);
});


// ============================================================
// 二、加载 Sentinel-2 L2A 影像并预处理
// ============================================================

/**
 * 云掩膜函数：利用 SCL 波段剔除云和云影
 * SCL 分类：3=云影, 8=中低云, 9=高云, 10=卷云
 */
function maskClouds(image) {
  var scl = image.select('SCL');
  var cloudMask = scl.neq(3).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10));
  return image.updateMask(cloudMask);
}

// 加载影像集合
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterDate('2024-07-01', '2024-08-31')   // 7-8月，养殖塘水体面积最大
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))  // 云量 < 20%
  .map(maskClouds);                           // 逐景做云掩膜

print('影像数量:', s2.size());


// ============================================================
// 三、为每个研究区分别处理
// ============================================================

regions.forEach(function(region) {

  print('');
  print('========== 处理 ' + region.label + ' ==========');

  // --------------------------------------------------------
  // 3.1 裁剪并合成影像（取中值以消除残余云影和异常值）
  // --------------------------------------------------------
  var composite = s2.filterBounds(region.geom).median().clip(region.geom);

  // 可视化：真彩色预览
  Map.addLayer(composite, {bands: ['B4', 'B3', 'B2'], min: 0, max: 2000},
               region.label + ' 真彩色', false);

  // --------------------------------------------------------
  // 3.2 计算 NDWI
  //     Sentinel-2: B3=Green(560nm), B8=NIR(835nm)
  //     NDWI = (Green - NIR) / (Green + NIR)
  //     水体 NDWI > 0，陆地 NDWI < 0
  // --------------------------------------------------------
  var ndwi = composite.normalizedDifference(['B3', 'B8']).rename('NDWI');

  Map.addLayer(ndwi, {min: -0.5, max: 0.5, palette: ['brown', 'white', 'blue']},
               region.label + ' NDWI', false);

  // --------------------------------------------------------
  // 3.3 Otsu 自动阈值——从 NDWI 直方图计算最佳分割点
  // --------------------------------------------------------
  var histogram = ndwi.reduceRegion({
    reducer: ee.Reducer.histogram(256),  // 256 个 bin
    geometry: region.geom,
    scale: 10,                            // Sentinel-2 10m 分辨率
    maxPixels: 1e7,
    bestEffort: true
  });

  // 在客户端用 JavaScript 计算 Otsu 阈值
  var otsuThreshold = computeOtsu(histogram.get('NDWI'));
  print('Otsu 自动阈值:', otsuThreshold);

  // --------------------------------------------------------
  // 3.4 生成初始水体掩膜
  // --------------------------------------------------------
  var waterMask = ndwi.gt(otsuThreshold).rename('waterMask');
  Map.addLayer(waterMask, {palette: ['black', 'blue']},
               region.label + ' 初始水体', false);

  // --------------------------------------------------------
  // 3.5 形态学清理——去噪点 + 填小空洞
  // --------------------------------------------------------
  // 圆形核，半径 20m（2 像素），用于开运算（先腐蚀后膨胀）
  var kernel = ee.Kernel.circle(2, 'meters', false);

  // 开运算：去除孤立的小噪点（先腐蚀去掉散点，再膨胀恢复）
  var opened = waterMask
    .focalMin({kernel: kernel, iterations: 1})   // 腐蚀
    .focalMax({kernel: kernel, iterations: 1});  // 膨胀

  // 闭运算：填补水体内部的小空洞（先膨胀再腐蚀）
  var cleaned = opened
    .focalMax({kernel: kernel, iterations: 1})
    .focalMin({kernel: kernel, iterations: 1});

  Map.addLayer(cleaned, {palette: ['black', 'blue']},
               region.label + ' 清理后水体', false);

  // --------------------------------------------------------
  // 3.6 连通分量分析——给每个独立水体标号
  // --------------------------------------------------------
  // 只保留水体像元，波段名 'waterMask' 供 reduceConnectedComponents 用
  var connectedWater = cleaned.rename('waterMask').selfMask();
  var labels = connectedWater.connectedComponents({
    connectedness: ee.Kernel.plus(1),
    maxSize: 1024
  });

  // 计算每个连通分量的面积（m²），.select(0) 避免多波段
  var componentAreas = ee.Image.pixelArea()
    .addBands(labels)
    .reduceConnectedComponents({
      reducer: ee.Reducer.sum(),
      labelBand: 'waterMask',
      maxSize: 1024
    })
    .select(0);

  // --------------------------------------------------------
  // 3.7 区分养殖塘 vs 自然水体
  //     策略：用面积 + 与大水体的空间关系做区分
  // --------------------------------------------------------

  // ── 构建养殖塘掩膜 ──
  // 用 .multiply() 而非 .and()：两个 0/1 单波段相乘始终是单波段，
  // 不关心波段名是否一致。1×1×1=1 才保留，其余为 0
  var minArea = 200;    // 0.02 ha
  var maxArea = 100000; // 10 ha
  var areaOk = componentAreas.gte(minArea).and(componentAreas.lte(maxArea));
  var nearLarge = componentAreas.gt(150000)
    .focalMax({kernel: ee.Kernel.circle(10, 'meters'), iterations: 1});
  var farFromLarge = nearLarge.not();

  var pondMask = cleaned
    .multiply(areaOk)
    .multiply(farFromLarge)
    .rename('pond');

  Map.addLayer(pondMask, {palette: ['black', '#00FF88']},
               region.label + ' 养殖塘', false);

  // --------------------------------------------------------
  // 3.8 叠加到地图上，方便目视检查
  // --------------------------------------------------------
  // 养殖塘染色 + 真彩色底图（半透明叠加）
  var pondVis = pondMask.selfMask();
  Map.addLayer(pondVis, {palette: '#FFD700'}, region.label + ' 识别养殖塘', true);


  // ============================================================
  // 四、导出 GeoTIFF 到 Google Drive
  // ============================================================

  Export.image.toDrive({
    image: pondMask.unmask(0).byte(),         // 0=非养殖塘, 1=养殖塘
    description: 'PondMask_' + region.name,
    folder: 'GEE_Pond_Extraction',            // Google Drive 文件夹
    fileNamePrefix: 'pond_mask_' + region.name,
    region: region.geom,
    scale: 10,                                // 10m 分辨率
    crs: 'EPSG:4326',                         // WGS84 经纬度
    maxPixels: 1e8,
    fileFormat: 'GeoTIFF'
  });

  print(region.label + ' 导出任务已创建，请在 Tasks 面板点 Run');
});


// ============================================================
// 五、Otsu 阈值计算函数（在客户端运行）
// ============================================================

/**
 * 从 GEE 直方图对象计算 Otsu 自动阈值
 *
 * Otsu 原理：遍历所有可能的阈值 t，找到使类间方差最大的 t
 *   σ²_between = w_water × w_nonwater × (μ_water - μ_nonwater)²
 *
 * @param {ee.Dictionary} histDict - GEE histogram 输出的字典
 *    格式：{bucketMeans: [bin中心值], histogram: [各bin频数]}
 * @return {number} 最佳分割阈值
 */
function computeOtsu(histDict) {
  // 从 GEE Dictionary 提取数组（客户端）
  var bucketMeans = ee.List(ee.Dictionary(histDict).get('bucketMeans'));
  var counts = ee.List(ee.Dictionary(histDict).get('histogram'));

  // 转为 JavaScript 原生数组
  var meansArr = bucketMeans.getInfo();
  var countsArr = counts.getInfo();

  // Otsu 算法：遍历所有可能的阈值
  var totalPixels = countsArr.reduce(function(a, b) { return a + b; }, 0);  // 总像元数
  var sumAll = 0;
  for (var i = 0; i < meansArr.length; i++) {
    sumAll += meansArr[i] * countsArr[i];
  }

  var bestThreshold = 0;
  var bestVariance = 0;
  var sumBg = 0;       // 低于阈值的累计像元数
  var sumBgWeighted = 0; // 低于阈值的累计 NDWI 加权和

  for (var t = 0; t < meansArr.length; t++) {
    sumBg += countsArr[t];
    sumBgWeighted += meansArr[t] * countsArr[t];

    if (sumBg === 0 || sumBg >= totalPixels) continue;

    var wBg = sumBg / totalPixels;              // 陆地（低于阈值）比例
    var wWater = 1 - wBg;                       // 水体（高于阈值）比例
    var meanBg = sumBgWeighted / sumBg;          // 陆地平均 NDWI
    var meanWater = (sumAll - sumBgWeighted) / (totalPixels - sumBg); // 水体平均 NDWI

    // 类间方差
    var variance = wBg * wWater * Math.pow(meanBg - meanWater, 2);

    if (variance > bestVariance) {
      bestVariance = variance;
      bestThreshold = meansArr[t];
    }
  }

  return bestThreshold;
}


// ============================================================
// 六、补充：输出统计信息（帮助判断提取质量）
// ============================================================

regions.forEach(function(region) {
  // 重新计算该区域的养殖塘像素数
  var composite = s2.filterBounds(region.geom).median().clip(region.geom);
  var ndwi = composite.normalizedDifference(['B3', 'B8']).rename('NDWI');
  var histogram = ndwi.reduceRegion({
    reducer: ee.Reducer.histogram(256),
    geometry: region.geom,
    scale: 10,
    maxPixels: 1e7,
    bestEffort: true
  });
  var otsuThreshold = computeOtsu(histogram.get('NDWI'));
  var waterMask = ndwi.gt(otsuThreshold);
  var cleaned = waterMask
    .focalMin({kernel: ee.Kernel.circle(2, 'meters'), iterations: 1})
    .focalMax({kernel: ee.Kernel.circle(2, 'meters'), iterations: 1})
    .focalMax({kernel: ee.Kernel.circle(2, 'meters'), iterations: 1})
    .focalMin({kernel: ee.Kernel.circle(2, 'meters'), iterations: 1});
  var labels = cleaned.rename('waterMask').selfMask().connectedComponents({
    connectedness: ee.Kernel.plus(1), maxSize: 1024
  });
  var componentAreas = ee.Image.pixelArea().addBands(labels)
    .reduceConnectedComponents({reducer: ee.Reducer.sum(), labelBand: 'waterMask', maxSize: 1024})
    .select(0);
  var areaOk = componentAreas.gte(200).and(componentAreas.lte(100000));
  var nearLarge = componentAreas.gt(150000)
    .focalMax({kernel: ee.Kernel.circle(10, 'meters'), iterations: 1});
  var farFromLarge = nearLarge.not();
  var pondMask = cleaned.multiply(areaOk).multiply(farFromLarge);

  // 统计养殖塘像素数和总面积
  var stats = pondMask.selfMask().reduceRegion({
    reducer: ee.Reducer.count().combine({
      reducer2: ee.Reducer.sum(),
      sharedInputs: false
    }),
    geometry: region.geom,
    scale: 10,
    maxPixels: 1e7,
    bestEffort: true
  });

  // 客户端打印统计结果
  print(region.label + ' 统计:', stats);
});


// ============================================================
// 使用说明
// ============================================================
print('');
print('========================================');
print('📋 使用步骤：');
print('1. 检查左侧地图预览，确认三个研究区的养殖塘被正确标出（金色）');
print('2. 如有需要，调整参数：');
print('   - minArea/maxArea：养殖塘面积范围（当前 0.02-10 ha）');
print('   - 形态学核大小 kernel：噪点过滤强度（当前半径 20m）');
print('   - largeWater 阈值：区分河流/湖泊的面积线（当前 15 ha）');
print('   - largeWater 缓冲距离：隔离带宽度（当前 100m）');
print('3. 打开右侧 Tasks 面板');
print('4. 逐个点击 PondMask_digang、PondMask_linghu、PondMask_shanxiahu → Run');
print('5. 任务完成后，到 Google Drive 的 GEE_Pond_Extraction 文件夹下载 tif');
print('6. 下载后运行 Python 后处理脚本 03_extract_ponds_post.py 转矢量');
print('========================================');
