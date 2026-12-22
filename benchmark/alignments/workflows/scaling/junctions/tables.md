# Junction scan measurements

[Method and interpretation](README.md) · [Trial data](runs.csv) · [Caller perf passes](profile.csv)

## 8 physical cores

Median milliseconds. Rows 0–4 are cumulative. Row 5 repeats the application without the intermediate checksums. Scan time excludes output. Total time covers the process lifetime.

| Pass | Wall | Caller CPU | Process CPU | Output | Total | Caller range |
|---|---:|---:|---:|---:|---:|---:|
| blaze 0 Filtered scan | 1215.3 | 1179.2 | 7859.4 | 0.0 | 1224.1 | 1178.1–1210.3 |
| blaze 1 Coordinates | 1361.7 | 1348.0 | 8160.4 | 0.0 | 1369.8 | 1346.8–1349.1 |
| blaze 2 CIGAR walk | 1788.5 | 1776.2 | 8628.9 | 0.0 | 1796.7 | 1772.9–1781.8 |
| blaze 3 Junction keys | 1780.0 | 1764.2 | 8617.4 | 0.0 | 1788.7 | 1762.8–1790.6 |
| blaze 4 Map updates | 1880.8 | 1870.2 | 8728.0 | 57.6 | 1946.5 | 1860.6–1896.9 |
| blaze 5 Direct workflow | 1855.4 | 1841.8 | 8696.5 | 57.6 | 1921.7 | 1839.5–1845.0 |
| hts 0 Filtered scan | 1351.7 | 1188.1 | 8717.2 | 0.0 | 1353.6 | 1185.3–1199.0 |
| hts 1 Coordinates | 1355.1 | 1201.5 | 8745.3 | 0.0 | 1357.0 | 1200.1–1202.6 |
| hts 2 CIGAR walk | 1370.6 | 1231.1 | 8774.4 | 0.0 | 1372.5 | 1229.2–1234.9 |
| hts 3 Junction keys | 1376.4 | 1242.6 | 8788.0 | 0.0 | 1378.4 | 1240.4–1244.0 |
| hts 4 Map updates | 1404.1 | 1313.3 | 8905.0 | 20.8 | 1431.3 | 1304.0–1313.9 |
| hts 5 Direct workflow | 1400.2 | 1289.4 | 8864.3 | 20.8 | 1427.8 | 1287.1–1308.3 |
| noodles 0 Filtered scan | 1045.0 | 926.6 | 6997.0 | 0.0 | 1048.3 | 924.0–934.3 |
| noodles 1 Coordinates | 1045.9 | 973.8 | 7028.0 | 0.0 | 1049.4 | 966.6–986.1 |
| noodles 2 CIGAR walk | 1143.8 | 1122.7 | 7257.7 | 0.0 | 1147.6 | 1118.5–1129.5 |
| noodles 3 Junction keys | 1141.8 | 1121.6 | 7253.7 | 0.0 | 1145.2 | 1116.5–1129.9 |
| noodles 4 Map updates | 1221.1 | 1198.8 | 7353.2 | 12.3 | 1237.3 | 1193.0–1210.6 |
| noodles 5 Direct workflow | 1209.0 | 1188.8 | 7332.2 | 12.2 | 1224.9 | 1184.9–1200.3 |

### Marginal caller CPU in milliseconds

Differences of medians. The filtered scan is the baseline. Negative values can arise from noise and changes to generated code.

| Step | blaze | hts | noodles |
|---|---:|---:|---:|
| Filtered scan | 1179.2 | 1188.1 | 926.6 |
| Coordinates | 168.8 | 13.4 | 47.1 |
| CIGAR walk | 428.2 | 29.6 | 149.0 |
| Junction keys | -12.1 | 11.4 | -1.2 |
| Map updates | 106.0 | 70.7 | 77.3 |

## 4 physical cores

Median milliseconds. Rows 0–4 are cumulative. Row 5 repeats the application without the intermediate checksums. Scan time excludes output. Total time covers the process lifetime.

| Pass | Wall | Caller CPU | Process CPU | Output | Total | Caller range |
|---|---:|---:|---:|---:|---:|---:|
| blaze 0 Filtered scan | 2952.4 | 1329.1 | 7840.9 | 0.0 | 2961.1 | 1328.7–1329.9 |
| blaze 1 Coordinates | 2946.1 | 1477.5 | 7984.7 | 0.0 | 2953.8 | 1475.6–1483.8 |
| blaze 2 CIGAR walk | 2944.6 | 1875.5 | 8375.6 | 0.0 | 2952.5 | 1872.6–1885.4 |
| blaze 3 Junction keys | 2969.8 | 1866.9 | 8359.5 | 0.0 | 2977.4 | 1866.2–1882.3 |
| blaze 4 Map updates | 2941.7 | 1974.4 | 8453.9 | 56.2 | 3007.1 | 1953.0–1979.3 |
| blaze 5 Direct workflow | 2964.1 | 1938.8 | 8443.7 | 55.8 | 3029.4 | 1932.0–1955.1 |
| hts 0 Filtered scan | 2626.0 | 1208.9 | 8566.9 | 0.0 | 2627.9 | 1208.9–1211.6 |
| hts 1 Coordinates | 2634.2 | 1219.3 | 8585.4 | 0.0 | 2635.9 | 1213.5–1237.8 |
| hts 2 CIGAR walk | 2626.4 | 1251.4 | 8601.6 | 0.0 | 2628.2 | 1247.3–1258.5 |
| hts 3 Junction keys | 2651.7 | 1266.3 | 8640.1 | 0.0 | 2653.3 | 1261.6–1272.0 |
| hts 4 Map updates | 2742.8 | 1344.9 | 8716.5 | 21.6 | 2770.3 | 1321.1–1346.1 |
| hts 5 Direct workflow | 2656.9 | 1304.2 | 8656.0 | 21.1 | 2684.5 | 1302.1–1307.1 |
| noodles 0 Filtered scan | 2145.2 | 950.6 | 6974.2 | 0.0 | 2147.6 | 947.6–954.7 |
| noodles 1 Coordinates | 2092.9 | 993.1 | 7002.8 | 0.0 | 2095.4 | 990.8–998.0 |
| noodles 2 CIGAR walk | 2188.3 | 1181.4 | 7263.2 | 0.0 | 2190.9 | 1148.4–1204.6 |
| noodles 3 Junction keys | 2141.5 | 1146.7 | 7173.4 | 0.0 | 2144.5 | 1143.2–1153.0 |
| noodles 4 Map updates | 2167.4 | 1219.9 | 7256.1 | 12.2 | 2182.9 | 1219.2–1232.2 |
| noodles 5 Direct workflow | 2133.0 | 1212.0 | 7227.9 | 12.2 | 2147.8 | 1208.7–1213.2 |

### Marginal caller CPU in milliseconds

Differences of medians. The filtered scan is the baseline. Negative values can arise from noise and changes to generated code.

| Step | blaze | hts | noodles |
|---|---:|---:|---:|
| Filtered scan | 1329.1 | 1208.9 | 950.6 |
| Coordinates | 148.4 | 10.4 | 42.4 |
| CIGAR walk | 398.1 | 32.1 | 188.3 |
| Junction keys | -8.6 | 14.9 | -34.7 |
| Map updates | 107.5 | 78.6 | 73.2 |

## Caller-only hardware counters at eight cores

Medians in millions of user-mode events for the entire main thread, including output. Cursor uses the same Mojo source with the CIGAR loop replaced. The final column measures only scan CPU in these separate runs.

| Pass | Instructions | Cycles | Branches | Branch misses | Caller ms |
|---|---:|---:|---:|---:|---:|
| blaze 0 Filtered scan | 15989.54 | 5952.94 | 3861.57 | 3.11 | 1179.6 |
| blaze 1 Coordinates | 20275.68 | 6776.42 | 5300.15 | 3.11 | 1349.5 |
| blaze 2 CIGAR walk | 30396.61 | 9030.38 | 7156.15 | 10.15 | 1782.6 |
| blaze 3 Junction keys | 30363.21 | 8978.82 | 7096.34 | 10.28 | 1766.1 |
| blaze 4 Map updates | 31811.08 | 9599.65 | 7279.77 | 11.05 | 1868.1 |
| blaze 5 Direct workflow | 31052.12 | 9486.79 | 7190.13 | 11.02 | 1846.7 |
| cursor 2 CIGAR walk | 26066.98 | 7959.79 | 6183.07 | 10.08 | 1580.1 |
| cursor 5 Direct workflow | 27372.95 | 8455.06 | 6249.18 | 10.89 | 1651.9 |
| hts 0 Filtered scan | 25592.93 | 5775.90 | 4263.29 | 25.72 | 1205.3 |
| hts 1 Coordinates | 25591.84 | 5833.99 | 4327.68 | 27.27 | 1215.2 |
| hts 2 CIGAR walk | 26611.06 | 5998.38 | 4441.83 | 27.18 | 1244.4 |
| hts 3 Junction keys | 26692.30 | 6025.76 | 4524.14 | 27.73 | 1250.2 |
| hts 4 Map updates | 27640.02 | 6517.41 | 4639.12 | 28.36 | 1322.9 |
| hts 5 Direct workflow | 27202.43 | 6409.06 | 4613.01 | 28.48 | 1305.1 |
| noodles 0 Filtered scan | 19269.02 | 4876.10 | 3810.81 | 7.48 | 930.9 |
| noodles 1 Coordinates | 20834.72 | 5122.37 | 4258.18 | 7.63 | 975.3 |
| noodles 2 CIGAR walk | 23432.17 | 5898.93 | 4893.91 | 13.57 | 1120.2 |
| noodles 3 Junction keys | 23654.10 | 5900.44 | 4866.09 | 13.73 | 1121.8 |
| noodles 4 Map updates | 25259.94 | 6322.86 | 5108.31 | 14.70 | 1194.7 |
| noodles 5 Direct workflow | 24950.55 | 6264.94 | 5108.32 | 14.58 | 1182.6 |
