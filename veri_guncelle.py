"""
Yahoo Finance'ten günlük kapanışları çekip TL'ye çevirir ve fiyatlar.json'a yazar.
GitHub Actions her iş günü akşamı otomatik çalıştırır; elle de çalıştırılabilir:
    pip install yfinance pandas
    python veri_guncelle.py
"""
import datetime as dt
import json
import pathlib
import sys

import numpy as np
import pandas as pd

ONS_GRAM = 31.1034768
YIL = 7

# ad -> (yahoo kodu, dönüşüm, grup)
VARLIKLAR = {
    "Gram Altın":   ("GC=F", "GRAM", "Emtia"),
    "Gram Gümüş":   ("SI=F", "GRAM", "Emtia"),
    "Brent Petrol": ("BZ=F", "USD", "Emtia"),
    "Bakır":        ("HG=F", "USD", "Emtia"),
    "USD/TRY":      ("USDTRY=X", "TRY", "Döviz"),
    "EUR/TRY":      ("EURTRY=X", "TRY", "Döviz"),
    "BIST 100":     ("XU100.IS", "TRY", "Borsa İstanbul"),
    "THYAO":        ("THYAO.IS", "TRY", "Borsa İstanbul"),
    "ASELS":        ("ASELS.IS", "TRY", "Borsa İstanbul"),
    "GARAN":        ("GARAN.IS", "TRY", "Borsa İstanbul"),
    "AKBNK":        ("AKBNK.IS", "TRY", "Borsa İstanbul"),
    "BIMAS":        ("BIMAS.IS", "TRY", "Borsa İstanbul"),
    "KCHOL":        ("KCHOL.IS", "TRY", "Borsa İstanbul"),
    "SISE":         ("SISE.IS", "TRY", "Borsa İstanbul"),
    "EREGL":        ("EREGL.IS", "TRY", "Borsa İstanbul"),
    "TUPRS":        ("TUPRS.IS", "TRY", "Borsa İstanbul"),
    "FROTO":        ("FROTO.IS", "TRY", "Borsa İstanbul"),
    "Bitcoin":      ("BTC-USD", "USD", "Kripto"),
    "Ethereum":     ("ETH-USD", "USD", "Kripto"),
}

KOK = pathlib.Path(__file__).resolve().parent
CIKTI = KOK / "fiyatlar.json"


def cek() -> pd.DataFrame:
    import yfinance as yf
    kodlar = sorted({v[0] for v in VARLIKLAR.values()} | {"USDTRY=X"})
    bas = dt.date.today() - dt.timedelta(days=365 * YIL)
    df = yf.download(kodlar, start=bas.isoformat(), auto_adjust=True, progress=False, threads=True)
    if df is None or df.empty:
        raise RuntimeError("Yahoo Finance boş veri döndürdü")
    c = df["Close"]
    c.index = pd.to_datetime(c.index).tz_localize(None).normalize()
    c = c[~c.index.duplicated()].sort_index()
    c = c[c.index.dayofweek < 5].ffill(limit=5)
    kur = c["USDTRY=X"]
    out = {}
    for ad, (kod, tip, _) in VARLIKLAR.items():
        if kod not in c or c[kod].notna().sum() < 100:
            print(f"UYARI: {ad} ({kod}) için yeterli veri yok, atlandı", file=sys.stderr)
            continue
        s = c[kod]
        if tip == "USD":
            s = s * kur
        elif tip == "GRAM":
            s = s * kur / ONS_GRAM
        out[ad] = s
    return pd.DataFrame(out).dropna(how="all")


def demo() -> pd.DataFrame:
    """Gerçek veri gelene kadar sayfanın boş kalmaması için SENTETİK veri."""
    rng = np.random.default_rng(42)
    adlar = list(VARLIKLAR)
    T, n = 252 * 5, len(adlar)
    g = [VARLIKLAR[a][2] for a in adlar]
    mu = np.array([{"Borsa İstanbul": .45, "Emtia": .38, "Döviz": .30, "Kripto": .55}[x] for x in g])
    sd = np.array([{"Borsa İstanbul": .38, "Emtia": .24, "Döviz": .12, "Kripto": .65}[x] for x in g])
    f1 = np.array([.3 if x == "Borsa İstanbul" else .6 for x in g])
    f2 = np.array([.6 if x == "Borsa İstanbul" else 0 for x in g])
    L = np.column_stack([f1, f2]); corr = L @ L.T; np.fill_diagonal(corr, 1)
    cov = corr * np.outer(sd, sd) / 252
    Z = rng.multivariate_normal(mu / 252 - np.diag(cov) / 2, cov, T)
    idx = pd.bdate_range(end=pd.Timestamp.today().normalize(), periods=T)
    return pd.DataFrame(100 * np.exp(np.cumsum(Z, 0)), idx, adlar)


def yaz(fiyat: pd.DataFrame, demo_mu: bool):
    seri = {a: [None if pd.isna(v) else float(f"{v:.6g}") for v in fiyat[a]] for a in fiyat}
    veri = {
        "guncelleme": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "demo": demo_mu,
        "kaynak": "SENTETİK DEMO VERİSİ" if demo_mu else "Yahoo Finance (günlük kapanış, TL)",
        "tarihler": [d.strftime("%Y-%m-%d") for d in fiyat.index],
        "gruplar": {a: VARLIKLAR[a][2] for a in fiyat},
        "seriler": seri,
    }
    CIKTI.parent.mkdir(exist_ok=True)
    CIKTI.write_text(json.dumps(veri, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    print(f"{CIKTI} yazıldı: {len(fiyat)} gün × {fiyat.shape[1]} varlık ({veri['kaynak']})")


if __name__ == "__main__":
    if "--demo" in sys.argv:
        yaz(demo(), True)
    else:
        yaz(cek(), False)
