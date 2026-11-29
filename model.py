import io, os, math
from pathlib import Path
import numpy as np
import pandas as pd


BULAN = ["Jan", "Feb", "Mar", "Apr", "Mei", "Jun", "Jul", "Agu", "Sep", "Okt", "Nov", "Des"]

def fmt_tgl(ts):
    ts = pd.Timestamp(ts)
    return f"{ts.day} {BULAN[ts.month - 1]} {ts.year}"

EFISIENSI = {"Irigasi tetes (drip)": 0.90,
             "Sprinkler": 0.75,
             "Siram manual (selang/gembor)": 0.70, #asumsi
             "Alur / genangan": 0.60}

TEKSTUR_TANAH = {"Pasir": 90,
                 "Lempung berpasir": 120,
                 "Lempung": 150,
                 "Lempung berdebu": 180,
                 "Liat": 140}

KOLOM = {"ALLSKY_SFC_SW_DWN": "rs",      # radiasi matahari, MJ/m2/hari
         "T2M": "t_rata", "T2M_MAX": "t_maks", "T2M_MIN": "t_min",   # suhu, derajat C
         "RH2M": "rh",                   # kelembapan relatif rata-rata, %
         "WS2M": "angin",                # kecepatan angin pada 2 m, m/s
         "PRECTOTCORR": "hujan"}         # curah hujan, mm/hari

def baca_power_csv(path):
    """Baca satu file CSV NASA POWER: metadata dari header + tabel harian."""
    with open(path, encoding="utf-8-sig") as f:
        baris = f.read().splitlines()
    idx = next(i for i, l in enumerate(baris) if l.strip() == "-END HEADER-")
    meta = {}
    for l in baris[:idx]:
        if l.startswith("Location"):
            p = l.replace("Location:", "").split()
            meta["lintang"] = float(p[p.index("latitude") + 1])
            meta["bujur"] = float(p[p.index("longitude") + 1])
        elif l.startswith("elevation"):
            meta["elevasi"] = float(l.split("=")[-1].replace("meters", "").strip())
    df = pd.read_csv(io.StringIO("\n".join(baris[idx + 1:])))
    return df, meta

def bangun_cuaca(paths):
    bagian, metas, dilewati = [], [], []
    for p in paths:
        try:
            df, meta = baca_power_csv(p)
        except Exception as e:
            dilewati.append(f"{os.path.basename(p)}: {type(e).__name__}: {e}")
            continue
        bagian.append(df)
        metas.append(meta)
    if not bagian:
        raise RuntimeError("Tidak ada file NASA POWER yang terbaca. Pastikan file CSV masih memiliki header asli NASA POWER. Detail: " + str(dilewati))
    raw = pd.concat(bagian, ignore_index=True).replace(-999, np.nan)
    raw["tanggal"] = (pd.to_datetime(raw["YEAR"].astype(int).astype(str), format="%Y")
                      + pd.to_timedelta(raw["DOY"].astype(int) - 1, unit="D"))
    raw = raw.drop_duplicates("tanggal").sort_values("tanggal").set_index("tanggal")
    c = raw.rename(columns=KOLOM)[list(KOLOM.values())].astype(float)

    penuh = pd.date_range(c.index.min(), c.index.max(), freq="D")
    hari_hilang = len(penuh) - len(c)
    c = c.reindex(penuh)
    c.index.name = "tanggal"
    hari_kosong = int(c.isna().any(axis=1).sum())
    c = c.interpolate(limit=3, limit_area="inside")      # tambal celah pendek (maks. 3 hari)
    sisa_kosong = int(c.isna().any(axis=1).sum())

    meta = dict(metas[0])
    for m in metas[1:]:
        if (m.get("lintang"), m.get("bujur")) != (meta.get("lintang"), meta.get("bujur")):
            print("PERINGATAN: ada file dengan koordinat berbeda. Pakai file dari satu lokasi saja.")
            break
    print(f"File terbaca : {len(bagian)}" + (f" | dilewati: {dilewati}" if dilewati else ""))
    print(f"Rentang data : {fmt_tgl(c.index.min())} s.d. {fmt_tgl(c.index.max())} ({len(c)} hari)")
    print(f"Lokasi       : lintang {meta.get('lintang')}, bujur {meta.get('bujur')}, elevasi grid {meta.get('elevasi')} m")
    print(f"Hari hilang  : {hari_hilang} | hari dengan nilai kosong: {hari_kosong} | tersisa setelah ditambal: {sisa_kosong}")
    return c, meta

def hitung_et0(c, lintang_deg, elevasi_m):
    """ET0 harian (mm/hari), FAO-56 Penman-Monteith. Fluks panas tanah G = 0 untuk langkah harian."""
    lat = math.radians(lintang_deg)
    J = c.index.dayofyear.values.astype(float)
    tm, tx, tn = c["t_rata"].values, c["t_maks"].values, c["t_min"].values
    rh, u2, rs = c["rh"].values, c["angin"].values, c["rs"].values

    es_f = lambda T: 0.6108 * np.exp(17.27 * T / (T + 237.3))        # tekanan uap jenuh (kPa)
    es = (es_f(tx) + es_f(tn)) / 2
    ea = np.minimum(rh / 100.0 * es, es)                              # FAO-56 Pers. 19 (RH rata-rata)

    dr = 1 + 0.033 * np.cos(2 * np.pi * J / 365)
    dek = 0.409 * np.sin(2 * np.pi * J / 365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(lat) * np.tan(dek), -1, 1))
    ra = (24 * 60 / np.pi) * 0.0820 * dr * (ws * np.sin(lat) * np.sin(dek) + np.cos(lat) * np.cos(dek) * np.sin(ws))
    rso = (0.75 + 2e-5 * elevasi_m) * ra
    rns = 0.77 * rs
    rnl = (4.903e-9 * ((tx + 273.16) ** 4 + (tn + 273.16) ** 4) / 2
           * (0.34 - 0.14 * np.sqrt(ea)) * (1.35 * np.minimum(rs / rso, 1.0) - 0.35))
    rn = rns - rnl

    p = 101.3 * ((293 - 0.0065 * elevasi_m) / 293) ** 5.26
    gamma = 0.000665 * p
    delta = 4098 * es_f(tm) / (tm + 237.3) ** 2
    et0 = (0.408 * delta * rn + gamma * 900 / (tm + 273) * u2 * (es - ea)) / (delta + gamma * (1 + 0.34 * u2))
    return pd.Series(np.maximum(et0, 0.0), index=c.index)

def _run_maks_melingkar(mask):
    """Panjang deretan bulan berurutan terpanjang (tahun dianggap melingkar)."""
    m, terbaik, cur = list(mask) * 2, 0, 0
    for v in m:
        cur = cur + 1 if v else 0
        terbaik = max(terbaik, cur)
    return min(terbaik, 12)

def tipe_oldeman(hujan_bulanan):
    """Klasifikasi Oldeman (indikatif): bulan basah > 200 mm, bulan kering < 100 mm."""
    h = np.asarray(hujan_bulanan, dtype=float)
    n_basah, n_kering = _run_maks_melingkar(h > 200), _run_maks_melingkar(h < 100)
    huruf = "A" if n_basah > 9 else "B" if n_basah >= 7 else "C" if n_basah >= 5 else "D" if n_basah >= 3 else "E"
    sub = 1 if n_kering < 2 else 2 if n_kering <= 3 else 3 if n_kering <= 6 else 4 if n_kering <= 9 else 5
    return f"{huruf}{sub}", n_basah, n_kering

TANAMAN = {
    "Cabai": {"fase": (25, 35, 50, 20), "kc": (0.60, 1.05, 0.90), "baris_cm": 60, "tanam_cm": 60,
              "dasar_kc": "Proksi sweet pepper FAO-56", "status_durasi": "Asumsi",
              "zr_m": 0.6, "p": 0.30},
    "Tomat": {"fase": (30, 40, 40, 25), "kc": (0.60, 1.15, 0.80), "baris_cm": 50, "tanam_cm": 60,
              "dasar_kc": "FAO-56", "status_durasi": "Adaptasi (contoh FAO-56 iklim kering)",
              "zr_m": 0.7, "p": 0.40},
    "Kedelai": {"fase": (15, 15, 40, 15), "kc": (0.40, 1.15, 0.50), "baris_cm": 40, "tanam_cm": 15,
                "dasar_kc": "FAO-56", "status_durasi": "FAO-56 tropis",
                "zr_m": 0.6, "p": 0.50},
    "Jagung pipilan": {"fase": (20, 35, 40, 30), "kc": (0.30, 1.20, 0.60), "baris_cm": 75, "tanam_cm": 20,
                       "dasar_kc": "FAO-56; panen biji masih berkadar air relatif tinggi",
                       "status_durasi": "Adaptasi (contoh FAO-56 iklim lembap, Nigeria)",
                       "zr_m": 0.8, "p": 0.55},
    "Pakcoy": {"fase": (10, 12, 18, 5), "kc": (0.70, 1.05, 0.95), "baris_cm": 30, "tanam_cm": 25,
               "dasar_kc": "Proksi sayuran daun/kelompok sayuran kecil FAO-56",
               "status_durasi": "Asumsi (pembagian fase rancangan prototipe)",
               "zr_m": 0.3, "p": 0.30},
}

NAMA_FASE = ["Initial", "Development", "Mid-season", "Late-season"]

def lama_siklus(nama):
    return int(sum(TANAMAN[nama]["fase"]))

def luas_per_tanaman_m2(nama):
    t = TANAMAN[nama]
    return t["baris_cm"] * t["tanam_cm"] / 1e4

def populasi_per_ha(nama):
    return 1e4 / luas_per_tanaman_m2(nama)

def fase_hst(nama, hst):
    batas = np.cumsum(TANAMAN[nama]["fase"])
    idx = np.minimum(np.searchsorted(batas, np.asarray(hst), side="left"), 3)
    return np.array(NAMA_FASE)[idx]

def kc_harian(nama, hst):
    """Kc per HST: konstan, naik linear (development), konstan, turun linear (late-season)."""
    ini, dev, mid, akh = TANAMAN[nama]["fase"]
    kci, kcm, kce = TANAMAN[nama]["kc"]
    h = np.asarray(hst, dtype=float)
    return np.where(h <= ini, kci,
           np.where(h <= ini + dev, kci + (h - ini) / dev * (kcm - kci),
           np.where(h <= ini + dev + mid, kcm,
                    kcm + (h - (ini + dev + mid)) / akh * (kce - kcm))))

def buat_lahan(nama, luas_m2, efisiensi="Irigasi tetes (drip)", tekstur="Lempung", fraksi_efektif=1.0):
    """Parameter lahan. Jumlah tanaman = luas lahan efektif / luas per tanaman (dari jarak tanam)."""
    n = int(luas_m2 * fraksi_efektif / luas_per_tanaman_m2(nama))
    return {"luas_m2": float(luas_m2), "fraksi": float(fraksi_efektif), "n_tan": n,
            "efisiensi": efisiensi, "ea": EFISIENSI[efisiensi],
            "tekstur": tekstur, "aw": TEKSTUR_TANAH[tekstur]}

def klimatologi_harian():
    """Rata-rata ET0 dan hujan untuk tiap tanggal (bulan-hari) dari seluruh tahun data, dihaluskan 7 hari."""
    k = cuaca.groupby([cuaca.index.month, cuaca.index.day])[["et0", "hujan"]].mean()
    arr = k.values
    pad = np.vstack([arr[-3:], arr, arr[:3]])
    halus = np.vstack([np.convolve(pad[:, j], np.ones(7) / 7, mode="valid") for j in range(arr.shape[1])]).T
    return pd.DataFrame(halus, index=k.index, columns=["et0", "hujan"])

def ganti_tahun(tgl, tahun):
    tgl = pd.Timestamp(tgl)
    try:
        return pd.Timestamp(year=int(tahun), month=tgl.month, day=tgl.day)
    except ValueError:                       # 29 Februari pada tahun non-kabisat
        return pd.Timestamp(year=int(tahun), month=2, day=28)

def simulasi_siklus(nama, tgl_tanam, tahun_cuaca=None, faktor_hujan=0.8):
    """
    ET0, Kc, ETc, dan hujan efektif harian selama satu siklus.
    tahun_cuaca=None  -> cuaca rata-rata klimatologi (semua tahun data) untuk tanggal yang sama (disarankan untuk perencanaan).
    tahun_cuaca=2023  -> memakai cuaca asli tahun tersebut.
    """
    L = lama_siklus(nama)
    if tahun_cuaca is None:
        idx = pd.date_range(pd.Timestamp(tgl_tanam), periods=L, freq="D")
        kl = KLIM.loc[list(zip(idx.month, idx.day))]
        w = pd.DataFrame({"et0": kl["et0"].values, "hujan": kl["hujan"].values}, index=idx)
    else:
        idx = pd.date_range(ganti_tahun(tgl_tanam, tahun_cuaca), periods=L, freq="D")
        if idx[0] < cuaca.index[0] or idx[-1] > cuaca.index[-1]:
            return None
        w = cuaca.loc[idx, ["et0", "hujan"]].copy()
        if w.isna().any().any():
            return None
    w.index.name = "tanggal"
    w["hst"] = np.arange(1, L + 1)
    w["minggu"] = (w["hst"] - 1) // 7 + 1
    w["fase"] = fase_hst(nama, w["hst"].values)
    w["kc"] = kc_harian(nama, w["hst"].values)
    w["etc"] = w["et0"] * w["kc"]
    w["hujan_efektif"] = w["hujan"] * faktor_hujan
    # Penyangga air tanah: hujan efektif dalam satu minggu dianggap tersimpan di zona akar dan mengurangi kebutuhan siram minggu itu.
    gm = w.groupby("minggu")
    w["net_mm"] = (gm["etc"].transform("sum") - gm["hujan_efektif"].transform("sum")).clip(lower=0) / gm["etc"].transform("count")
    return w

def tabel_periode(w, nama, lahan, kunci="fase"):
    """
    Kebutuhan air per periode (fase atau minggu). Satuan: 1 mm = 1 L/m2.
      Hari kering  : ETc / Ea (tanpa hujan) -> takaran siram pada hari tanpa hujan.
      Net hujan    : per minggu, (jumlah ETc - jumlah hujan efektif, minimal 0) / Ea, lalu dirata-ratakan per periode
                     -> rata-rata kebutuhan siram; hujan dalam satu minggu dianggap tersimpan di tanah.
    """
    lt, ea, n = luas_per_tanaman_m2(nama), lahan["ea"], lahan["n_tan"]
    t = TANAMAN[nama]
    raw = t["p"] * lahan["aw"] * t["zr_m"]                       # air mudah tersedia di zona akar (mm)
    urutan = list(dict.fromkeys(w[kunci]))                         # urutan kemunculan
    baris = []
    for k in urutan:
        g = w[w[kunci] == k]
        hari = len(g)
        etc_r = g["etc"].mean()
        net_mm = g["net_mm"].mean()                                             # mm/hari (sudah net hujan mingguan)
        kering_L = etc_r / ea * lt                                              # L/tanaman/hari
        net_L = net_mm / ea * lt
        interval = max(1, int(raw / etc_r)) if etc_r > 0 else 1
        baris.append({
            "periode": k, "hst_awal": int(g["hst"].min()), "hst_akhir": int(g["hst"].max()), "hari": hari,
            "tgl_awal": g.index[0], "tgl_akhir": g.index[-1],
            "fase": g["fase"].iloc[0], "kc": g["kc"].mean(), "et0": g["et0"].mean(), "etc": etc_r,
            "hujan_ef": g["hujan_efektif"].mean(), "net_mm": net_mm,
            "minggu_siram": int((g.groupby("minggu")["net_mm"].mean() > 0.05).sum()), "minggu_total": int(g["minggu"].nunique()),
            "L_tan_kering": kering_L, "L_tan_net": net_L,
            "L_lahan_kering": kering_L * n, "L_lahan_net": net_L * n,
            "tot_L_tan": net_L * hari, "tot_m3_lahan": net_L * hari * n / 1000,
            "tot_m3_lahan_kering": kering_L * hari * n / 1000,
            "interval": interval, "vol_siram_L_tan": interval * kering_L})
    return pd.DataFrame(baris).set_index("periode")

def total_siklus(w, nama, lahan):
    d = tabel_periode(w, nama, lahan, "fase")
    return {"minggu_siram": int((w.groupby("minggu")["net_mm"].mean() > 0.05).sum()), "minggu_total": int(w["minggu"].nunique()),
            "L_tan": d["tot_L_tan"].sum(), "m3_lahan": d["tot_m3_lahan"].sum(),
            "m3_lahan_kering": d["tot_m3_lahan_kering"].sum(),
            "etc_mm": w["etc"].sum(), "hujan_mm": w["hujan"].sum()}

def skenario_semua_tahun(nama, tgl_tanam, faktor_hujan, lahan):
    """Tanggal tanam yang sama, dibandingkan pada tiap tahun cuaca (gambaran variasi tahun basah/kering)."""
    baris = {}
    for th in sorted(set(cuaca.index.year)):
        w = simulasi_siklus(nama, tgl_tanam, th, faktor_hujan)
        if w is None:
            continue
        tt = total_siklus(w, nama, lahan)
        baris[th] = {"ETc (mm)": tt["etc_mm"], "Hujan (mm)": tt["hujan_mm"],
                     "Air siram (L/tanaman)": tt["L_tan"], "Air siram (m³/lahan)": tt["m3_lahan"]}
    sk = pd.DataFrame(baris).T.round(1)
    sk.index.name = "Tahun cuaca"
    return sk

def _tgl_singkat(ts):
    return f"{ts.day} {BULAN[ts.month - 1]}"

def tampil_per_tanaman(d, tot=None):
    t = pd.DataFrame({
        "HST": [f"{a}–{b}" for a, b in zip(d["hst_awal"], d["hst_akhir"])],
        "Tanggal": [f"{_tgl_singkat(a)} – {_tgl_singkat(b)}" for a, b in zip(d["tgl_awal"], d["tgl_akhir"])],
        "Hari": d["hari"],
        "Kc rata2": d["kc"].round(2),
        "ETc (mm/hr)": d["etc"].round(2),
        "Hujan efektif (mm/hr)": d["hujan_ef"].round(2),
        "Siram HARI KERING (L/tanaman/hr)": d["L_tan_kering"].round(2),
        "Siram rata-rata net hujan (L/tanaman/hr)": d["L_tan_net"].round(2),
        "Total periode (L/tanaman)": d["tot_L_tan"].round(1)}, index=d.index)
    if tot is not None:
        t.loc["TOTAL SIKLUS"] = ["", "", int(d["hari"].sum()), "", round(tot["etc_mm"] / d["hari"].sum(), 2),
                                 round(d["hujan_ef"].mul(d["hari"]).sum() / d["hari"].sum(), 2), "", "",
                                 round(tot["L_tan"], 1)]
    t.index.name = d.index.name
    return t

def tampil_per_lahan(d, tot=None):
    t = pd.DataFrame({
        "HST": [f"{a}–{b}" for a, b in zip(d["hst_awal"], d["hst_akhir"])],
        "Hari": d["hari"],
        "Siram HARI KERING (L/hari)": d["L_lahan_kering"].round(0),
        "Siram rata-rata net hujan (L/hari)": d["L_lahan_net"].round(0),
        "Siram rata-rata net hujan (m³/hari)": (d["L_lahan_net"] / 1000).round(2),
        "Total periode (m³)": d["tot_m3_lahan"].round(2),
        "Interval siram maks. (hari)": d["interval"],
        "Volume per siram (L/tanaman)": d["vol_siram_L_tan"].round(1)}, index=d.index)
    if tot is not None:
        t.loc["TOTAL SIKLUS"] = [ "", int(d["hari"].sum()), "", "", "", round(tot["m3_lahan"], 2), "", ""]
    t.index.name = d.index.name
    return t

def inisialisasi():
    global cuaca, META, KLIM
    paths = sorted(Path(__file__).resolve().parent.rglob('POWER_Point_Daily_*.csv'))
    if not paths:
        raise RuntimeError('File CSV NASA POWER tidak ditemukan di repository.')
    cuaca, META = bangun_cuaca(paths)
    cuaca['et0'] = hitung_et0(cuaca, META['lintang'], META['elevasi'])
    KLIM = klimatologi_harian()
    return cuaca, META
