#!/usr/bin/env python3
"""ISS 中国上空过境日报：用经纬度采样网格计算国际空间站过境中国上空的时段与肉眼可见性。

口径说明：以覆盖中国国土的经纬度采样点计算过境（任一采样点仰角 > 0° 视为进入中国上空可见范围），
同一过境在各采样点的时段合并为全国时段，最高仰角取全国最大值；肉眼可见 = 最高仰角 ≥ 20°
且对应时刻太阳高度角 < -6°（民用昏影结束）。太阳位置用低精度算法，时刻误差约 ±1 分钟；
未考虑云层与地影细节，实际观测以晴空为准。
"""
import json, math, os, urllib.request
from datetime import datetime, timedelta, timezone

CST = timezone(timedelta(hours=8))
# 覆盖中国国土的采样网格（经纬度点，不对应具体城市）
GRID = [(lat, lon) for lat in (20.0, 26.0, 32.0, 38.0, 44.0, 50.0) for lon in (78.0, 86.0, 94.0, 102.0, 110.0, 118.0, 126.0, 134.0)]

def fetch_tle():
    url = "https://celestrak.org/NORAD/elements/gp.php?CATNR=25544&FORMAT=TLE"
    req = urllib.request.Request(url, headers={"User-Agent": "iss-over-china/2.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        lines = r.read().decode().strip().splitlines()
    return lines[-2].strip(), lines[-1].strip()

def gmst(dt):
    jd = dt.timestamp() / 86400.0 + 2440587.5
    t = (jd - 2451545.0) / 36525.0
    g = 280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t * t
    return math.radians(g % 360.0)

def sun_elev(dt, lat_deg, lon_deg):
    n = dt.timetuple().tm_yday
    decl = math.radians(-23.44) * math.cos(math.radians(360.0 / 365.0 * (n + 10)))
    frac = (dt.hour + dt.minute / 60.0 + dt.second / 3600.0) / 24.0
    hra = math.radians(360.0 * frac - 180.0) + math.radians(lon_deg)
    lat = math.radians(lat_deg)
    s = math.sin(lat) * math.sin(decl) + math.cos(lat) * math.cos(decl) * math.cos(hra)
    return math.degrees(math.asin(max(-1.0, min(1.0, s))))

def observer_ecef(lat_deg, lon_deg):
    a, f = 6378.137, 1 / 298.257223563
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n = a / math.sqrt(1 - f * (2 - f) * math.sin(lat) ** 2)
    return (n * math.cos(lat) * math.cos(lon), n * math.cos(lat) * math.sin(lon),
            n * (1 - f) ** 2 * math.sin(lat)), lat, lon

def elevation(sat, obs):
    (ox, oy, oz), lat, lon = obs
    dx, dy, dz = sat[0] - ox, sat[1] - oy, sat[2] - oz
    sl, cl, so, co = math.sin(lat), math.cos(lat), math.sin(lon), math.cos(lon)
    up = cl * co * dx + cl * so * dy + sl * dz
    rng = math.sqrt(dx * dx + dy * dy + dz * dz)
    return math.degrees(math.asin(up / rng))

def main():
    from sgp4.api import Satrec, jday
    l1, l2 = fetch_tle()
    sat = Satrec.twoline2rv(l1, l2)
    now_cst = datetime.now(CST)
    day = now_cst.date()
    start = datetime(day.year, day.month, day.day, tzinfo=CST)
    observers = [observer_ecef(lat, lon) for lat, lon in GRID]

    # 逐时刻计算全国最大仰角
    samples = []  # (dt_cst, max_elev, visible)
    step = timedelta(seconds=20)
    t = start
    while t < start + timedelta(days=1):
        tu = t.astimezone(timezone.utc)
        jd, fr = jday(tu.year, tu.month, tu.day, tu.hour, tu.minute, tu.second + tu.microsecond / 1e6)
        e, r, v = sat.sgp4(jd, fr)
        if e == 0:
            g = gmst(tu)
            cg, sg = math.cos(g), math.sin(g)
            ecef = (cg * r[0] + sg * r[1], -sg * r[0] + cg * r[1], r[2])
            best_elev, best_vis = -90.0, False
            for (obs, (lat, lon)) in zip(observers, GRID):
                el = elevation(ecef, obs)
                if el > best_elev:
                    best_elev = el
                if el >= 20.0 and sun_elev(tu, lat, lon) < -6.0:
                    best_vis = True
            samples.append((t, best_elev, best_vis))
        t += step

    # 合并过境时段（全国最大仰角 > 0 的连续段）
    passes = []
    cur = None
    for t, el, vis in samples:
        if el > 0:
            if cur is None:
                cur = {"start": t, "end": t, "max_el": el, "max_t": t, "vis": vis}
            else:
                cur["end"] = t
                if el > cur["max_el"]:
                    cur["max_el"], cur["max_t"] = el, t
                cur["vis"] = cur["vis"] or vis
        elif cur is not None:
            passes.append(cur); cur = None
    if cur is not None:
        passes.append(cur)
    # 过滤太短的擦边过境（最高仰角 < 5°）
    passes = [p for p in passes if p["max_el"] >= 5.0]
    visible = [p for p in passes if p["vis"]]

    lines = [
        f"# ISS 中国上空过境 · {day.isoformat()}",
        "",
        f"今日国际空间站过境中国上空 **{len(passes)} 次**，其中肉眼可见 **{len(visible)} 次**（✅ 标记）。",
        "",
        "| 过境时段（北京时间） | 最高点 | 最高仰角 | 肉眼可见 |",
        "| --- | --- | --- | --- |",
    ]
    for p in passes:
        lines.append(
            f"| {p['start']:%H:%M} – {p['end']:%H:%M} | {p['max_t']:%H:%M} | {p['max_el']:.0f}° | {'✅' if p['vis'] else '—'} |"
        )
    lines += [
        "",
        "口径：以覆盖中国国土的经纬度采样网格计算，时段为全国合并值，最高仰角为全国最大值；"
        "肉眼可见指全国任一采样点满足最高仰角 ≥ 20° 且当地处于民用昏影之后（不同地区可见时段有差异，表中为全国合并口径）。时刻误差约 ±1 分钟，未考虑云层，实际观测以晴空为准。",
        "",
        "数据来源：CelesTrak 公开轨道根数（TLE），SGP4 模型推算。",
    ]
    out_dir = f"passes/{day:%Y}/{day:%m}"
    os.makedirs(out_dir, exist_ok=True)
    open(f"{out_dir}/{day.isoformat()}.md", "w", encoding="utf-8").write("\n".join(lines) + "\n")

    readme = open("README.md", encoding="utf-8").read()
    today_block = "\n".join(lines[2:])
    import re
    block = f"<!-- TODAY:START -->\n{today_block}\n<!-- TODAY:END -->"
    if "<!-- TODAY:START -->" in readme:
        readme = re.sub(r"<!-- TODAY:START -->.*?<!-- TODAY:END -->", block, readme, flags=re.S)
    # 归档索引
    arch = []
    for root, _, files in os.walk("passes"):
        for fn in sorted(files, reverse=True):
            if fn.endswith(".md"):
                arch.append(os.path.join(root, fn).replace(os.sep, "/"))
    arch_lines = "\n".join(f"- [{p.split('/')[-1][:-3]}]({p})" for p in sorted(arch, reverse=True))
    if "<!-- ARCHIVE:START -->" in readme:
        readme = re.sub(r"<!-- ARCHIVE:START -->.*?<!-- ARCHIVE:END -->",
                        f"<!-- ARCHIVE:START -->\n{arch_lines}\n<!-- ARCHIVE:END -->", readme, flags=re.S)
    open("README.md", "w", encoding="utf-8").write(readme)
    print(f"{day}: {len(passes)} passes over China, {len(visible)} visible")

if __name__ == "__main__":
    main()
